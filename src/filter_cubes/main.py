"""
Write the PyroStack cubes that pass the MTBS filters to a new cubes directory.

A cube is kept when it passes all three filters of filter_v2 (see src/filter_v2/main.py):
  1. IoU: the IoU between the cube's final fire area and the MTBS final perimeter is at least --mtbs-iou.
  2. Minimum timesteps: the cube has at least --min-feds-steps FEDS timesteps.
  3. Start window: the cube's first FEDS timestep is within [ignition + --window-start, ignition + --window-end]
     hours of the MTBS ignition (Ig_Date, refined with the FEDS spread start).
Fires whose values could not be computed are not kept. Nothing is trimmed or changed: each kept cube is placed in the
output directory as it is (a copy by default, or hard links / a symbolic link with --link-mode).

The per-fire statistics (IoU, FEDS timesteps, first observation) are the ones filter_v2 caches in its results
directory (--stats-dir). They are reused when they were computed from the same cubes and inputs (cache_info.json);
otherwise they are computed with filter_v2's code and saved there.

Outputs:
  --out-dir (default: output/<cubes dir name>_<filter tag>,     one folder per kept cube, same layout as --cubes-dir
    e.g. output/cubes_trimmed_yang_iou0.50_minsteps4_start-96h+96h)
  --decisions-csv (default: <out dir>_decisions.csv)            every fire's filter values, results and decision
Cubes already in the output directory are kept unless --overwrite is given, so an interrupted run can be resumed.

Usage (from the repository root):
    python src/filter_cubes/main.py
    python src/filter_cubes/main.py --mtbs-iou=0.6 --min-feds-steps=6 --window-start=-48 --window-end=48
    python src/filter_cubes/main.py --cubes-dir=output/cubes --stats-dir=output/filter_v2 --link-mode=hardlink
"""
import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

# Allow running as a script (python src/filter_cubes/main.py) as well as a module (python -m filter_cubes.main)
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
from tqdm import tqdm

from filter_cubes.config import LINK_MODES, FilterCubesConfig, default_out_dir
from filter_cubes.place import is_complete, list_out_cubes, place_cube, remove_cube, remove_staging_root
from filter_v2.compute import (
    FIRE_STATS_CSV, check_cache_inputs, compute_fire_stats_all, list_cube_fids,
)
from filter_v2.config import FilterConfig, RunSettings
from filter_v2.fire_data import index_gpkgs, load_fire_spread_times, load_firelist, load_mtbs
from filter_v2.filters import DECISION_COLUMNS, apply_filters, filter_summary, make_run_tag, prepare_fire_table


def run_settings(config):
    """
    Get the filter_v2 settings of the filters (all three enabled).

    Args:
        config (FilterCubesConfig): Configuration.

    Returns:
        RunSettings: Filter settings.
    """
    return RunSettings(
        apply_iou_filter=True, iou_threshold=config.mtbs_iou,
        apply_min_timesteps_filter=True, min_timesteps=config.min_feds_steps,
        apply_start_window_filter=True, start_window_hours=(config.window_start, config.window_end),
    )


def stats_config(config):
    """
    Get the filter_v2 configuration used to load or compute the per-fire statistics.

    Args:
        config (FilterCubesConfig): Configuration.

    Returns:
        FilterConfig: filter_v2 configuration with its results directory set to config.stats_dir.
    """
    return FilterConfig(
        cubes_dir=config.cubes_dir, feds_dir=config.feds_dir, firelist_paths=config.firelist_paths,
        mtbs_path=config.mtbs_path, fst_path=config.fst_path, results_dir=config.stats_dir,
        n_workers=config.n_workers, recompute=config.recompute,
    )


def parse_args(args=None):
    """
    Parse command-line arguments into a FilterCubesConfig. Unspecified arguments keep the FilterCubesConfig defaults.

    Args:
        args (list, optional): Arguments to parse. Defaults to None (sys.argv).

    Returns:
        FilterCubesConfig: Configuration, with out_dir and decisions_path filled in.
    """
    d = FilterCubesConfig()
    parser = argparse.ArgumentParser(
        description='Write the cubes that pass the MTBS filters (IoU with the MTBS final perimeter, minimum FEDS '
                    'timesteps, start within a window around the MTBS ignition) to a new cubes directory.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    paths = parser.add_argument_group('paths')
    paths.add_argument('--cubes-dir', default=d.cubes_dir, help='Directory with one cube folder per fire to filter')
    # Derived from other arguments when not given (SUPPRESS keeps the FilterCubesConfig default, None)
    paths.add_argument('--out-dir', default=argparse.SUPPRESS,
                       help='Directory where the kept cubes are written (default: output/<cubes dir name>_<filter '
                            'tag>, e.g. output/cubes_trimmed_yang_iou0.50_minsteps4_start-96h+96h)')
    paths.add_argument('--decisions-csv', dest='decisions_path', default=argparse.SUPPRESS,
                       help='CSV with every fire\'s filter values and decision (default: <out dir>_decisions.csv)')
    paths.add_argument('--stats-dir', default=d.stats_dir,
                       help='filter_v2 results directory with the per-fire statistics of --cubes-dir; they are '
                            'computed and saved there when missing')
    paths.add_argument('--feds-dir', default=d.feds_dir, help='Directory with FEDS GeoPackages (per-year folders)')
    paths.add_argument('--firelists', dest='firelist_paths', nargs='+', default=d.firelist_paths,
                       help='Fire list CSVs; earlier files take precedence for fires in more than one')
    paths.add_argument('--mtbs-perimeters', dest='mtbs_path', default=d.mtbs_path,
                       help='MTBS burned area boundaries (final perimeters and Ig_Date) of the fires')
    paths.add_argument('--fire-spread-times', dest='fst_path', default=d.fst_path,
                       help='CSV with each fire\'s FEDS spread start/end (fst_st, fst_ed)')

    filters = parser.add_argument_group('filters')
    filters.add_argument('--mtbs-iou', type=float, default=d.mtbs_iou,
                         help='Minimum IoU between the cube\'s final fire area and the MTBS final perimeter')
    filters.add_argument('--min-feds-steps', type=int, default=d.min_feds_steps,
                         help='Minimum number of FEDS timesteps in the cube')
    filters.add_argument('--window-start', type=float, default=d.window_start,
                         help='Earliest first FEDS timestep, in hours from the MTBS ignition')
    filters.add_argument('--window-end', type=float, default=d.window_end,
                         help='Latest first FEDS timestep, in hours from the MTBS ignition')

    run_group = parser.add_argument_group('execution')
    run_group.add_argument('--link-mode', choices=LINK_MODES, default=d.link_mode,
                           help='How kept cubes are placed: copy, hard links to the source files (no extra disk '
                                'space; same file system only) or one symbolic link per cube folder')
    run_group.add_argument('--n-workers', type=int, default=d.n_workers,
                           help='Number of threads used to compute missing statistics and to place cubes')
    run_group.add_argument('--overwrite', action='store_true', default=d.overwrite,
                           help='Rewrite cubes already in --out-dir and remove cubes there that the filters do not keep')
    run_group.add_argument('--recompute', action='store_true', default=d.recompute,
                           help='Recompute the per-fire statistics in --stats-dir instead of reusing them')

    config = FilterCubesConfig(**vars(parser.parse_args(args)))
    if not 0 <= config.mtbs_iou <= 1:
        parser.error('--mtbs-iou must be between 0 and 1')
    if config.window_start > config.window_end:
        parser.error('--window-start must not be after --window-end')
    if config.out_dir is None:
        config.out_dir = default_out_dir(config.cubes_dir, make_run_tag(run_settings(config)))
    if config.decisions_path is None:
        config.decisions_path = os.path.normpath(config.out_dir) + '_decisions.csv'
    if os.path.normcase(os.path.abspath(config.out_dir)) == os.path.normcase(os.path.abspath(config.cubes_dir)):
        parser.error('--out-dir must differ from --cubes-dir')
    return config


def load_fire_stats(fconfig, firelist, gpkg_index, mtbs, cube_fids):
    """
    Get the per-fire statistics of every cube: read from fconfig.results_dir when they cover every cube (nothing is
    written then), otherwise completed with filter_v2's compute_fire_stats_all (which saves them there).

    Args:
        fconfig (FilterConfig): filter_v2 configuration (see stats_config).
        firelist (DataFrame): Fire metadata indexed by Event_ID.
        gpkg_index (dict): Dictionary mapping fire event IDs to FEDS GeoPackage paths.
        mtbs (GeoDataFrame): MTBS perimeters indexed by Event_ID.
        cube_fids (list): Fire event IDs of the cubes.

    Raises:
        SystemExit: Occurs when the statistics in fconfig.results_dir were computed from other inputs.

    Returns:
        DataFrame: Per-fire statistics.
    """
    try:
        check_cache_inputs(fconfig)
    except ValueError as e:
        # filter_v2's message ends with its own options; name this script's instead
        raise SystemExit(f'{str(e).rsplit(chr(10), 1)[0]}\nPass --stats-dir with a directory for the statistics of '
                         f'{fconfig.cubes_dir} (computed there when it holds none), or --recompute to replace them.')
    stats_csv = os.path.join(fconfig.results_dir, FIRE_STATS_CSV)
    if not fconfig.recompute and os.path.exists(stats_csv):
        # round_trip parsing as in filter_v2, so the values are bit-identical to its runs
        cached = pd.read_csv(stats_csv, float_precision='round_trip')
        cached = cached[cached['Event_ID'].isin(cube_fids)]
        if set(cached.loc[cached['status'] != 'error', 'Event_ID']) == set(cube_fids):
            print(f'Per-fire statistics of all {len(cube_fids)} cubes read from {stats_csv}', flush=True)
            return cached.reset_index(drop=True)
    os.makedirs(fconfig.results_dir, exist_ok=True)
    fire_stats, _ = compute_fire_stats_all(fconfig, firelist, gpkg_index, mtbs, cube_fids)
    return fire_stats


def place_fire(fid, config):
    """
    Place one kept cube in the output directory, recording errors instead of raising them.

    Args:
        fid (str): Fire event ID.
        config (FilterCubesConfig): Configuration.

    Returns:
        dict: Event_ID, status ('written', 'existing' or 'error') and error message.
    """
    src_dir, dst_dir = os.path.join(config.cubes_dir, fid), os.path.join(config.out_dir, fid)
    try:
        if os.path.lexists(dst_dir):
            if not config.overwrite:
                if not is_complete(dst_dir):
                    raise ValueError(f'{dst_dir} exists but has no fire_times.csv (use --overwrite)')
                return {'Event_ID': fid, 'status': 'existing', 'error': ''}
            remove_cube(dst_dir)
        place_cube(src_dir, dst_dir, config.link_mode)
        return {'Event_ID': fid, 'status': 'written', 'error': ''}
    except Exception as e:
        return {'Event_ID': fid, 'status': 'error', 'error': f'{type(e).__name__}: {e}'}


def run(config):
    """
    Filter the cubes in config.cubes_dir and place the kept ones in config.out_dir, saving every fire's decision to
    config.decisions_path.

    Args:
        config (FilterCubesConfig): Configuration.

    Returns:
        DataFrame: Per-fire filter values, results and decisions.
    """
    pd.set_option('display.width', 200)
    settings = run_settings(config)
    print('Configuration:')
    for key, value in vars(config).items():
        print(f'  {key}: {value}')

    # Per-fire statistics and filters (filter_v2)
    fconfig = stats_config(config)
    firelist = load_firelist(config.firelist_paths)
    mtbs = load_mtbs(config.mtbs_path)
    fire_spread = load_fire_spread_times(config.fst_path)
    gpkg_index = index_gpkgs(config.feds_dir)
    cube_fids = list_cube_fids(config.cubes_dir)
    print(f'\n{len(cube_fids)} cubes found in {config.cubes_dir}', flush=True)
    fire_stats = load_fire_stats(fconfig, firelist, gpkg_index, mtbs, cube_fids)
    fires = prepare_fire_table(fire_stats, firelist, mtbs, fire_spread, fconfig)
    result = apply_filters(fires, settings)
    decisions = result.fires.reindex(
        columns=DECISION_COLUMNS + [f'pass_{n}' for n in result.rules] + ['exclusion_reasons', 'decision']
    )
    print(f'\nFilters ({result.run_tag})')
    print(filter_summary(result).to_string())
    print('\nDecision')
    print(decisions['decision'].value_counts().rename('fires').to_string())

    # Cubes already in the output directory that the filters do not keep would make it more than the filtered set
    kept = decisions.loc[decisions['decision'] == 'include', 'Event_ID'].tolist()
    stale = sorted(set(list_out_cubes(config.out_dir)) - set(kept))
    if stale:
        if not config.overwrite:
            raise SystemExit(f'{config.out_dir} has {len(stale)} cube(s) these filters do not keep (e.g. '
                             f'{", ".join(stale[:3])}); use --overwrite to remove them, or another --out-dir.')
        for fid in stale:
            remove_cube(os.path.join(config.out_dir, fid))
        print(f'\nRemoved {len(stale)} cube(s) from {config.out_dir} that these filters do not keep', flush=True)

    os.makedirs(config.out_dir, exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(config.decisions_path)), exist_ok=True)
    decisions.to_csv(config.decisions_path, index=False)
    print(f'\nPlacing {len(kept)} cubes in {config.out_dir} ({config.link_mode})', flush=True)
    with ThreadPoolExecutor(max_workers=config.n_workers) as executor:
        placed = pd.DataFrame(list(tqdm(executor.map(partial(place_fire, config=config), kept), total=len(kept),
                                        desc='Cubes')), columns=['Event_ID', 'status', 'error'])
    remove_staging_root(config.out_dir)

    print('\nCubes')
    print(placed['status'].value_counts().rename('cubes').to_string())
    errors = placed[placed['status'] == 'error']
    if len(errors):
        print(f'\nCubes that could not be placed ({len(errors)}):')
        print(errors[['Event_ID', 'error']].head(50).to_string(index=False))
    n_in_dir = len(list_out_cubes(config.out_dir))
    print(f'\n{len(kept)} of {len(decisions)} cubes kept; {n_in_dir} in {config.out_dir}')
    print(f'Saved {config.decisions_path}')
    return decisions


def main():
    run(parse_args())


if __name__ == '__main__':
    main()
