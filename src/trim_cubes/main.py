"""
Trim PyroStack output cubes to each fire's active spread window.

For every cube, the active spread window (fst_st to fst_ed) is computed from the fire's FEDS GeoPackage with the
algorithm in inputData/fst_algorithm.py (as inputData/compute_fst_all.py does for the fire list; see
inputData/readme_fst.md): sporadic pre-ignition detections are dropped at the start and the tail of negligible growth
at the end. The window is converted to UTC with the pipeline's LST -> UTC shift, and the cube is cut to it by time:
  - fire_spread TIFs keep the FEDS observations from fst_st to fst_ed;
  - hourly TIFs and fire_times.csv keep the hourly range the pipeline builds around that window (from midnight one
    day before fst_st to 23:00 one day after fst_ed); FEDS rows outside fst_st..fst_ed are set to feds=False;
  - static TIFs and other files are copied; vis/ movies are not copied for trimmed cubes.
Cubes the trim leaves unchanged are copied as is. Each trimmed cube is written to a staging folder
(<output dir>.partial) and moved into place once complete, so an interrupted run never leaves half-written cubes.
Fires already in the output directory are kept (after checking they match the trim) unless --overwrite is given,
so an interrupted run can be resumed.

Outputs:
  --output-dir (default: output/cubes_trimmed)             one trimmed cube per fire, same layout as output/cubes
  --summary-csv (default: output/cubes_trimmed_summary.csv) one row per fire with timesteps before vs. after
                                                             trimming, and a last row (Event_ID 'ALL') for the
                                                             whole dataset

Usage (from the repository root):
    python src/trim_cubes/main.py
    python src/trim_cubes/main.py --cubes-dir=/path/to/cubes --output-dir=/path/to/cubes_trimmed --n-workers=8
Filtering the trimmed cubes:
    python src/filter_v2/main.py --cubes-dir=output/cubes_trimmed --results-dir=output/filter_v2_trimmed
"""
import argparse
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

# Allow running as a script (python src/trim_cubes/main.py) as well as a module (python -m trim_cubes.main)
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from tqdm import tqdm

from trim_cubes.config import TrimConfig
from trim_cubes.fire_data import (
    index_gpkgs, list_cube_fids, load_firelist, load_fst_csv, lst_to_utc_delta, read_fire_times,
)
from trim_cubes.fst import fire_spread_window, load_fst_modules
from trim_cubes.summary import TOTAL_ID, build_summary, save_summary, timestep_summary
from trim_cubes.trim import check_cube, check_existing, is_unchanged, plan_trim, write_trimmed_cube

STAGING_SUFFIX = '.partial'


def _describe(problems, limit=3):
    # First few problems of a cube check, for error messages
    more = f' (+{len(problems) - limit} more)' if len(problems) > limit else ''
    return '; '.join(problems[:limit]) + more


def parse_args(args=None):
    """
    Parse command-line arguments into a TrimConfig. Unspecified arguments keep the TrimConfig defaults.

    Args:
        args (list, optional): Arguments to parse. Defaults to None (sys.argv).

    Returns:
        TrimConfig: Trimming configuration.
    """
    d = TrimConfig()
    parser = argparse.ArgumentParser(
        description='Trim output cubes to each fire\'s active spread window (fst_st to fst_ed), computed from its '
                    'FEDS GeoPackage with inputData/fst_algorithm.py.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    paths = parser.add_argument_group('paths')
    paths.add_argument('--cubes-dir', default=d.cubes_dir, help='Directory with one output cube folder per fire')
    paths.add_argument('--output-dir', default=d.output_dir, help='Directory where the trimmed cubes are written')
    paths.add_argument('--summary-csv', dest='summary_path', default=d.summary_path,
                       help='CSV with timesteps before vs. after trimming, per fire and for the whole dataset')
    paths.add_argument('--feds-dir', default=d.feds_dir, help='Directory with FEDS GeoPackages (per-year folders)')
    paths.add_argument('--firelists', dest='firelist_paths', nargs='+', default=d.firelist_paths,
                       help='Fire list CSVs (lon0/lon1 give the LST -> UTC shift); earlier files take precedence for '
                            'fires in more than one')
    paths.add_argument('--fst-code-dir', default=d.fst_code_dir,
                       help='Directory with the trimming algorithm (fst_algorithm.py) and compute_fst_all.py')
    paths.add_argument('--fst-csv', dest='fst_csv_path', default=d.fst_csv_path,
                       help='Fire list with precomputed fst_st/fst_ed, used only to cross-check the computed windows '
                            '(skipped when the file does not exist)')

    run_group = parser.add_argument_group('execution')
    run_group.add_argument('--n-workers', type=int, default=d.n_workers, help='Number of threads used to process fires')
    run_group.add_argument('--overwrite', action='store_true', default=d.overwrite,
                           help='Rewrite fires that already exist in --output-dir (by default they are kept)')

    config = TrimConfig(**vars(parser.parse_args(args)))
    if os.path.normcase(os.path.abspath(config.output_dir)) == os.path.normcase(os.path.abspath(config.cubes_dir)):
        parser.error('--output-dir must differ from --cubes-dir')
    return config


def process_fire(fid, config, firelist, gpkg_index, fst_csv, fst_modules):
    """
    Trim one fire's cube, recording errors instead of raising them.

    Args:
        fid (str): Fire event ID.
        config (TrimConfig): Trimming configuration.
        firelist (DataFrame): Fire metadata indexed by Event_ID.
        gpkg_index (dict): Dictionary mapping fire event IDs to FEDS GeoPackage paths.
        fst_csv (DataFrame): Precomputed fst_st/fst_ed indexed by Event_ID, or None.
        fst_modules (tuple): (fst_algorithm, compute_fst_all) modules.

    Returns:
        dict: Summary of the fire (see summary.SUMMARY_COLUMNS).
    """
    rec = {'Event_ID': fid, 'status': 'error', 'error': '', 'n_fires_before': 1, 'n_fires_after': 0}
    src_dir = os.path.join(config.cubes_dir, fid)
    dst_dir = os.path.join(config.output_dir, fid)
    staging_dir = os.path.join(config.output_dir + STAGING_SUFFIX, fid)
    try:
        fire_times = read_fire_times(src_dir)
        rec.update(timestep_summary(fire_times, 'before'))
        if fid not in firelist.index:
            raise KeyError('fire not in fire lists')
        if fid not in gpkg_index:
            raise FileNotFoundError('no FEDS GeoPackage')

        window, gpkg_times = fire_spread_window(gpkg_index[fid], *fst_modules)
        rec.update(window)
        delta = lst_to_utc_delta(firelist.loc[fid])
        rec['fst_st_utc'], rec['fst_ed_utc'] = window['fst_st'] + delta, window['fst_ed'] + delta
        if fst_csv is not None and fid in fst_csv.index:
            rec['fst_matches_csv'] = bool(window['fst_st'] == fst_csv.at[fid, 'fst_st']
                                          and window['fst_ed'] == fst_csv.at[fid, 'fst_ed'])

        # The cube's FEDS times must be GeoPackage perimeter times shifted to UTC, or the window would be misplaced
        feds_times = pd.to_datetime(fire_times.loc[fire_times['feds'], 'time']).astype('datetime64[ns]')
        unmatched = int((~(feds_times - delta).isin(gpkg_times.astype('datetime64[ns]'))).sum())
        if unmatched:
            raise ValueError(f'{unmatched} FEDS rows of fire_times.csv match no GeoPackage perimeter time')

        plan = plan_trim(fire_times, rec['fst_st_utc'], rec['fst_ed_utc'])
        kept = np.flatnonzero(plan['keep_bands'])
        if len(kept) == 0:
            raise ValueError('no FEDS observation of the cube is in the active spread window')
        removed_start, removed_end = int(kept[0]), int(len(plan['keep_bands']) - 1 - kept[-1])
        rec.update({
            'trimmed': int(not is_unchanged(plan)),
            'trimmed_start': int(removed_start > 0),
            'trimmed_end': int(removed_end > 0),
            'feds_timesteps_removed_start': removed_start,
            'feds_timesteps_removed_end': removed_end,
        })
        rec.update(timestep_summary(plan['fire_times'], 'after'))

        if os.path.exists(dst_dir) and not config.overwrite:
            problems = check_existing(dst_dir, plan)
            if problems:
                raise ValueError('existing trimmed cube does not match the trim (use --overwrite): '
                                 + _describe(problems))
            rec['status'] = 'existing'
        else:
            if os.path.exists(staging_dir):
                shutil.rmtree(staging_dir)
            os.makedirs(os.path.dirname(staging_dir), exist_ok=True)
            write_trimmed_cube(src_dir, staging_dir, plan)
            problems = check_cube(staging_dir)
            if problems:
                raise ValueError('trimmed cube is inconsistent: ' + _describe(problems))
            if os.path.exists(dst_dir):
                shutil.rmtree(dst_dir)
            os.replace(staging_dir, dst_dir)
            rec['status'] = 'written'
        rec['n_fires_after'] = 1
    except Exception as e:
        rec['error'] = f'{type(e).__name__}: {e}'
        shutil.rmtree(staging_dir, ignore_errors=True)
        # An error leaves no 'after' values or trim counts, so the fire counts as removed in the totals
        for key in [k for k in rec if k.endswith('_after') or k.startswith(('trimmed', 'feds_timesteps_removed'))]:
            rec[key] = np.nan
        rec['n_fires_after'] = 0
    return rec


def run(config):
    """
    Trim every cube in config.cubes_dir into config.output_dir and save the summary of timesteps before vs. after
    trimming.

    Args:
        config (TrimConfig): Trimming configuration.

    Returns:
        DataFrame: Summary table (one row per fire and a last row for the whole dataset).
    """
    print('Configuration:')
    for key, value in vars(config).items():
        print(f'  {key}: {value}')

    fst_modules = load_fst_modules(config.fst_code_dir)
    firelist = load_firelist(config.firelist_paths)
    gpkg_index = index_gpkgs(config.feds_dir)
    fst_csv = load_fst_csv(config.fst_csv_path)
    cube_fids = list_cube_fids(config.cubes_dir)
    print(f'\n{len(cube_fids)} cubes found in {config.cubes_dir}; {len(gpkg_index)} FEDS GeoPackages; '
          f'{len(firelist)} fires in fire lists; trimming algorithm from '
          f'{os.path.abspath(fst_modules[0].__file__)}', flush=True)
    if fst_csv is None:
        print(f'{config.fst_csv_path} not found: computed windows are not cross-checked', flush=True)

    os.makedirs(config.output_dir, exist_ok=True)
    worker = partial(process_fire, config=config, firelist=firelist, gpkg_index=gpkg_index, fst_csv=fst_csv,
                     fst_modules=fst_modules)
    with ThreadPoolExecutor(max_workers=config.n_workers) as executor:
        records = list(tqdm(executor.map(worker, cube_fids), total=len(cube_fids), desc='Fires'))
    staging_root = config.output_dir + STAGING_SUFFIX
    if os.path.isdir(staging_root) and not os.listdir(staging_root):
        os.rmdir(staging_root)

    summary = build_summary(records)
    path = save_summary(summary, config.summary_path)
    fires = summary[summary['Event_ID'] != TOTAL_ID]
    total = summary[summary['Event_ID'] == TOTAL_ID].iloc[0]

    print('\nStatus')
    print(fires['status'].value_counts().rename('fires').to_string())
    errors = fires[fires['status'] == 'error']
    if len(errors):
        print(f'\nFires with errors ({len(errors)}):')
        print(errors[['Event_ID', 'error']].head(50).to_string(index=False))
    if fst_csv is not None:
        checked = fires['fst_matches_csv'].notna().sum()
        print(f'\nfst_st/fst_ed match {os.path.basename(config.fst_csv_path)} for {total["fst_matches_csv"]} of '
              f'{checked} fires')
    print(f'\nFires: {total["n_fires_before"]} before, {total["n_fires_after"]} after; '
          f'{total["trimmed"]} trimmed ({total["trimmed_start"]} at the start, {total["trimmed_end"]} at the end)')
    print(f'FEDS timesteps: {total["feds_timesteps_before"]} before, {total["feds_timesteps_after"]} after '
          f'({total["pct_feds_timesteps_kept"]}% kept; {total["feds_timesteps_removed_start"]} removed at the start, '
          f'{total["feds_timesteps_removed_end"]} at the end)')
    print(f'Hourly timesteps: {total["hourly_timesteps_before"]} before, {total["hourly_timesteps_after"]} after '
          f'({total["pct_hourly_timesteps_kept"]}% kept)')
    print(f'\nSaved {path}; trimmed cubes in {config.output_dir}')
    return summary


def main():
    run(parse_args())


if __name__ == '__main__':
    main()
