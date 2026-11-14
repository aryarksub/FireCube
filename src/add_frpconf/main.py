"""
Add the fire pixel detection confidence layer (fire_spread/frpconf.tif) to existing cubes, in place.

frpconf.tif has one band per FEDS step of the cube (each feds=True row of fire_times.csv, like the other fire_spread
layers) on the cube's fire_spread grid. A cell holds the VIIRS detection confidence of the fire pixels detected in it
at that step (inputData/firepix 'Confidence'): 1 = low, 2 = nominal, 3 = high, the most frequent level when there
are several fire pixels (the highest on ties), and 0 when there is none. The fire pixels are matched to the FEDS
steps with the pipeline's LST -> UTC shift, so the layer also fits trimmed cubes; fire pixels of steps a cube does
not have (e.g. trimmed ones) are left out. The rasterization is the pipeline's (util/frpconf_util.py), which also
builds the layer for new cubes (util/feds_util.driver_frpconf).

Only frpconf.tif is written; nothing else in a cube changes. It is written next to the cube's other layers and moved
into place once complete. Cubes that already have it are kept (after checking its band count) unless --overwrite is
given, so an interrupted run can be resumed.

Usage (from the repository root):
    python src/add_frpconf/main.py
    python src/add_frpconf/main.py --cubes-dir=output/cubes_trimmed_yang_iou0.50_minsteps4_start-96h+96h --n-workers=8
"""
import argparse
import glob
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

# Allow running as a script (python src/add_frpconf/main.py) as well as a module (python -m add_frpconf.main)
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import rasterio
from tqdm import tqdm

from add_frpconf.config import AddFrpconfConfig
from trim_cubes.fire_data import list_cube_fids, load_firelist, lst_to_utc_delta, read_fire_times
from util.frpconf_util import FRPCONF_VALUES, FRPCONF_VAR, frpconf_raster, save_frpconf_tif

FIRE_SPREAD_DIR = 'fire_spread'
# Reference layer for the fire_spread grid and the number of FEDS bands
GRID_TIF = 'farea.tif'
PARTIAL_SUFFIX = '.partial'
FIREPIX_COLUMNS = ['Lat', 'Lon', 'Confidence', 't', 'Event_ID']


def parse_args(args=None):
    """
    Parse command-line arguments into an AddFrpconfConfig. Unspecified arguments keep the AddFrpconfConfig defaults.

    Args:
        args (list, optional): Arguments to parse. Defaults to None (sys.argv).

    Returns:
        AddFrpconfConfig: Configuration.
    """
    d = AddFrpconfConfig()
    parser = argparse.ArgumentParser(
        description='Add the fire pixel detection confidence layer (fire_spread/frpconf.tif) to existing cubes, in place.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    paths = parser.add_argument_group('paths')
    paths.add_argument('--cubes-dir', default=d.cubes_dir, help='Directory with one cube folder per fire')
    paths.add_argument('--firepix-dir', default=d.firepix_dir,
                       help='Directory with the fire pixels per year (Firepix_<year>.csv)')
    paths.add_argument('--firelists', dest='firelist_paths', nargs='+', default=d.firelist_paths,
                       help='Fire list CSVs (lon0/lon1 give the LST -> UTC shift); earlier files take precedence for '
                            'fires in more than one')

    run_group = parser.add_argument_group('execution')
    run_group.add_argument('--n-workers', type=int, default=d.n_workers, help='Number of threads used to process cubes')
    run_group.add_argument('--overwrite', action='store_true', default=d.overwrite,
                           help='Rewrite frpconf.tif in cubes that already have it (by default they are kept)')
    return AddFrpconfConfig(**vars(parser.parse_args(args)))


def load_firepix(firepix_dir, fids):
    """
    Read the fire pixels of the given fires from every yearly file.

    Args:
        firepix_dir (str): Directory with Firepix_<year>.csv files.
        fids (list): Fire event IDs.

    Raises:
        FileNotFoundError: Occurs when the directory has no Firepix_<year>.csv file.

    Returns:
        dict: Dictionary mapping fire event IDs to DataFrames of their fire pixels (t in local solar time).
    """
    paths = sorted(glob.glob(os.path.join(firepix_dir, 'Firepix_*.csv')))
    if not paths:
        raise FileNotFoundError(f'No Firepix_<year>.csv file in {firepix_dir}')
    wanted = set(fids)
    frames = []
    for path in paths:
        df = pd.read_csv(path, usecols=FIREPIX_COLUMNS, parse_dates=['t'])
        frames.append(df[df['Event_ID'].isin(wanted)])
    firepix = pd.concat(frames, ignore_index=True)
    return {fid: df for fid, df in firepix.groupby('Event_ID')}


def process_fire(fid, config, firelist, firepix):
    """
    Write one cube's frpconf.tif, recording errors instead of raising them.

    Args:
        fid (str): Fire event ID.
        config (AddFrpconfConfig): Configuration.
        firelist (DataFrame): Fire metadata indexed by Event_ID.
        firepix (dict): Dictionary mapping fire event IDs to DataFrames of their fire pixels (see load_firepix).

    Returns:
        dict: Event_ID, status ('written', 'existing' or 'error'), error message, number of FEDS steps, fire pixels of
         the fire and on its FEDS steps, and cells (over all bands) of each confidence level.
    """
    rec = {'Event_ID': fid, 'status': 'error', 'error': ''}
    spread_dir = os.path.join(config.cubes_dir, fid, FIRE_SPREAD_DIR)
    out_tif = os.path.join(spread_dir, f'{FRPCONF_VAR}.tif')
    partial_tif = out_tif + PARTIAL_SUFFIX
    try:
        ft = read_fire_times(os.path.join(config.cubes_dir, fid))
        feds_times = pd.to_datetime(ft.loc[ft['feds'], 'time']).tolist()
        with rasterio.open(os.path.join(spread_dir, GRID_TIF)) as src:
            crs, transform, width, height, n_bands = src.crs, src.transform, src.width, src.height, src.count
        if n_bands != len(feds_times):
            raise ValueError(f'{GRID_TIF} has {n_bands} bands but fire_times.csv has {len(feds_times)} FEDS rows')
        rec['feds_steps'] = len(feds_times)

        if os.path.exists(out_tif) and not config.overwrite:
            with rasterio.open(out_tif) as src:
                if src.count != len(feds_times):
                    raise ValueError(f'existing {FRPCONF_VAR}.tif has {src.count} bands, not {len(feds_times)} (use '
                                     f'--overwrite)')
            rec['status'] = 'existing'
            return rec

        if fid not in firelist.index:
            raise KeyError('fire not in fire lists')
        df_fp = firepix.get(fid, pd.DataFrame(columns=FIREPIX_COLUMNS))
        t_utc = df_fp['t'] + lst_to_utc_delta(firelist.loc[fid])
        bands = np.stack([frpconf_raster(df_fp[t_utc == t], crs, transform, width, height) for t in feds_times])

        save_frpconf_tif(bands, partial_tif, crs, transform)
        os.replace(partial_tif, out_tif)
        rec.update({'status': 'written', 'firepix': len(df_fp), 'firepix_on_steps': int(t_utc.isin(feds_times).sum())})
        rec.update({f'cells_{level}': int((bands == value).sum()) for level, value in FRPCONF_VALUES.items()})
    except Exception as e:
        rec['error'] = f'{type(e).__name__}: {e}'
        if os.path.exists(partial_tif):
            os.remove(partial_tif)
    return rec


def run(config):
    """
    Add frpconf.tif to every cube in config.cubes_dir.

    Args:
        config (AddFrpconfConfig): Configuration.

    Returns:
        DataFrame: One row per cube (see process_fire).
    """
    pd.set_option('display.width', 200)
    print('Configuration:')
    for key, value in vars(config).items():
        print(f'  {key}: {value}')

    firelist = load_firelist(config.firelist_paths)
    cube_fids = list_cube_fids(config.cubes_dir)
    if not cube_fids:
        raise SystemExit(f'No cubes (folders with fire_times.csv) in {config.cubes_dir}')
    firepix = load_firepix(config.firepix_dir, cube_fids)
    print(f'\n{len(cube_fids)} cubes found in {config.cubes_dir}; fire pixels for {len(firepix)} of them', flush=True)

    worker = partial(process_fire, config=config, firelist=firelist, firepix=firepix)
    with ThreadPoolExecutor(max_workers=config.n_workers) as executor:
        records = pd.DataFrame(list(tqdm(executor.map(worker, cube_fids), total=len(cube_fids), desc='Cubes')))

    print('\nStatus')
    print(records['status'].value_counts().rename('cubes').to_string())
    errors = records[records['status'] == 'error']
    if len(errors):
        print(f'\nCubes with errors ({len(errors)}):')
        print(errors[['Event_ID', 'error']].head(50).to_string(index=False))
    written = records[records['status'] == 'written']
    if len(written):
        print(f'\nWritten: {len(written)} cubes, {int(written["feds_steps"].sum())} bands; '
              f'{int(written["firepix_on_steps"].sum())} of {int(written["firepix"].sum())} fire pixels on a FEDS step')
        print('Cells with a fire pixel, by confidence: '
              + ', '.join(f'{level} {int(written[f"cells_{level}"].sum())}' for level in FRPCONF_VALUES))
    print(f'\n{FRPCONF_VAR}.tif in {int(records["status"].isin(["written", "existing"]).sum())} of {len(records)} cubes')
    return records


def main():
    run(parse_args())


if __name__ == '__main__':
    main()
