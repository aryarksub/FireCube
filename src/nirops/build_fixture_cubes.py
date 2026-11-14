"""
Test fixtures for the NIROPS validation: cubes of the 10 fires in FIRES, holding only the files main.py reads
(fire_times.csv, fire_spread/farea.tif and fire_spread/fline.tif). They are built from the fires' FEDS GeoPackages with
the pipeline's own time logic (main.process_single_fire) and rasterizer (util.feds_util), on a grid of the FEDS bounds
padded to a multiple of 9 km (real cubes take their grid from the cropped climate/fuel rasters, so the grid may be
shifted by whole pixels).

Usage (from the repository root):
    python src/nirops/build_fixture_cubes.py
    python src/nirops/main.py --cubes-dir output/nirops_fixture_cubes
"""
import argparse
import os
import sys
from pathlib import Path

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import geopandas as gpd
import pandas as pd

import util.feds_util as feds_util
import util.processing_util as proc_util
from nirops.config import REPO_ROOT
from util.validation_util import GLOBAL_NULL_VALUE

# Fires covering the validation's cases
FIRES = {
    'CA3858612053820210815': 'Caldor 2021: NIROPS, IRWIN ID match; a real cube is in output/cubes',
    'AZ3662811235020200608': 'Magnum 2020: NIROPS flights near many FEDS steps',
    'ID4663811466720210707': 'BM Hill 2021: NIROPS flights near many FEDS steps',
    'CA3867312307820200817': 'Walbridge 2020: NIROPS, location match (part of the LNU Lightning Complex)',
    'MT4611811234220210801': 'Haystack 2021: NIROPS flights only after the FEDS steps (no compared step)',
    'CA4156412340420210801': 'McCash 2021: its IRWIN ID also names NIROPS Little Marble, rejected (no overlap)',
    'MT4864311391620180811': 'Howe Ridge 2018: heat flights near FEDS steps',
    'CA4195612355120180715': 'Natchez 2018: heat flights near FEDS steps',
    'ID4467611644820180726': 'Mesa 2018: heat flights near FEDS steps',
    'UT4096610909120180902': 'Bender Mountain 2018: heat flights near FEDS steps',
}
FEDS_DIR = os.path.join(REPO_ROOT, 'inputData', 'Full_FEDS')
FIRELIST = os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024.csv')
RES = 300.0
LAYERS = {'farea': 'perimeter', 'fline': 'fireline'}


def lst_to_utc_delta(fire_row):
    """Time delta added to FEDS local solar times to get UTC; identical to conversion_delta in src/main.py."""
    center_lon = round((fire_row['lon0'] + fire_row['lon1']) / 2, 2)
    return pd.to_timedelta(1, unit='hours') - pd.to_timedelta(round(center_lon / 15), unit='hours')


def read_layer(gpkg_path, layer):
    """A GeoPackage layer with the column types of feds_util.read_gdf_fire."""
    gdf = gpd.read_file(gpkg_path, layer=layer)
    for k, tp in feds_util.set_dd(layer=layer).items():
        gdf[k] = gdf[k].astype(tp)
    return gdf


def build_fixture(fid, gpkg_path, fire_row, out_dir):
    """
    Build one fixture cube the way main.process_single_fire and feds_util.driver_feds build the fire_spread layers.

    Args:
        fid (str): Fire event ID.
        gpkg_path (str): The fire's GeoPackage.
        fire_row (pandas.Series): Fire list row (lon0/lon1 for the LST -> UTC shift).
        out_dir (str): Directory of the fixture cubes.
    """
    gdfs = {var: read_layer(gpkg_path, layer) for var, layer in LAYERS.items()}
    farea = gdfs['farea']
    conv = lst_to_utc_delta(fire_row)
    # Time range as in main.process_single_fire: one-day buffers, shifted to UTC, whole days
    buffered = proc_util.add_time_buffers(pd.to_datetime(farea.t)) + conv
    fire_start = pd.Timestamp(buffered.min().normalize())
    fire_end = pd.Timestamp(buffered.max().normalize()) + pd.Timedelta(hours=23)
    fire_hours = int((fire_end - fire_start).total_seconds() / 3600)
    bounds = proc_util.pad_bounds_to_resolution_multiple(farea.to_crs('EPSG:5070').total_bounds, 9000)

    cube_dir = os.path.join(out_dir, fid)
    os.makedirs(os.path.join(cube_dir, 'fire_spread'), exist_ok=True)
    times, trange = feds_util.get_gdf_times_and_time_range(
        farea, conv_delta=conv, start_time=fire_start, num_hours=fire_hours,
        save_csv=os.path.join(cube_dir, 'fire_times.csv'))
    transform, width, height = feds_util.get_canonical_grid_from_bounds(bounds, RES)
    for var, gdf in gdfs.items():
        if gdf.empty:
            continue    # as driver_feds: fires without a fire line get no fline.tif
        out_tif = os.path.join(cube_dir, 'fire_spread', f'{var}.tif')
        feds_util.rasterize_gdf_and_save_as_tif(gdf, out_tif, gdf_times=times, time_range=trange, use_prev=False,
                                                conv_delta=conv, out_transform=transform, out_width=width,
                                                out_height=height)
        # As main.process_single_fire: -9999 and -1 become NaN
        proc_util.convert_null_values_to_nan(in_tif=out_tif, out_tif=out_tif, null_values=[GLOBAL_NULL_VALUE, -1])


def main():
    parser = argparse.ArgumentParser(description='Build the NIROPS validation test cubes from FEDS GeoPackages.')
    parser.add_argument('--out-dir', default=os.path.join(REPO_ROOT, 'output', 'nirops_fixture_cubes'))
    args = parser.parse_args()
    firelist = pd.read_csv(FIRELIST, index_col=0).drop_duplicates('Event_ID').set_index('Event_ID')
    for fid, case in FIRES.items():
        build_fixture(fid, os.path.join(FEDS_DIR, fid[-8:-4], f'{fid}.gpkg'), firelist.loc[fid], args.out_dir)
        print(f'{fid}  {case}')
    print(f'Fixture cubes in {args.out_dir}')


if __name__ == '__main__':
    main()
