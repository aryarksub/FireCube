import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

from trim_cubes.fire_data import FIRE_TIMES_CSV, read_fire_times

FIRE_SPREAD_DIR = 'fire_spread'
VIS_DIR = 'vis'
TIF_SUFFIXES = ('.tif', '.tiff')


def plan_trim(fire_times, fst_st_utc, fst_ed_utc):
    """
    Decide which rows of fire_times.csv and which fire_spread bands a cube keeps. FEDS observations are kept from
    fst_st to fst_ed (inclusive). The hourly range is rebuilt as in main.process_single_fire for a FEDS record
    running from fst_st to fst_ed: from midnight of the day one day before fst_st to 23:00 of the day one day after
    fst_ed (UTC), kept within the cube's original range. FEDS observations that fall in the new hourly range but
    outside fst_st..fst_ed are no longer flagged feds, since their fire_spread bands are dropped.

    Args:
        fire_times (DataFrame): The cube's fire_times.csv (see fire_data.read_fire_times).
        fst_st_utc (pandas.Timestamp): Start of the active spread window (UTC).
        fst_ed_utc (pandas.Timestamp): End of the active spread window (UTC).

    Returns:
        dict: keep_rows (bool per fire_times.csv row), keep_bands (bool per fire_spread band) and fire_times (the
         trimmed fire_times.csv).
    """
    times = pd.to_datetime(fire_times['time'])
    feds = fire_times['feds'].to_numpy()
    in_window = ((times >= fst_st_utc) & (times <= fst_ed_utc)).to_numpy()
    start = max((fst_st_utc - pd.Timedelta(days=1)).normalize(), times.iloc[0])
    end = min((fst_ed_utc + pd.Timedelta(days=1)).normalize() + pd.Timedelta(hours=23), times.iloc[-1])
    keep_rows = ((times >= start) & (times <= end)).to_numpy()

    trimmed = fire_times[keep_rows].copy()
    trimmed['feds'] = feds[keep_rows] & in_window[keep_rows]
    return {'keep_rows': keep_rows, 'keep_bands': in_window[feds], 'fire_times': trimmed}


def is_unchanged(plan):
    return bool(plan['keep_rows'].all() and plan['keep_bands'].all())


def _write_bands(src_path, dst_path, keep):
    # Copy the kept bands of a TIF (same georeferencing, data type, nodata and layout)
    with rasterio.open(src_path) as src:
        data = src.read([int(i) + 1 for i in np.flatnonzero(keep)])
        profile = src.profile.copy()
        tags = src.tags()
    profile.update(count=data.shape[0])
    with rasterio.open(dst_path, 'w', **profile) as dst:
        dst.write(data)
        dst.update_tags(**tags)


def write_trimmed_cube(src_dir, dst_dir, plan):
    """
    Write a trimmed copy of a cube. Hourly TIFs (one band per fire_times.csv row) keep the bands of the kept rows,
    fire_spread TIFs (one band per FEDS observation) keep the kept FEDS bands, and single-band (static) TIFs and other
    files are copied. Movies in vis/ are not copied, since they show the untrimmed time range. A cube that the trim
    leaves unchanged is copied as is.

    Args:
        src_dir (str): Path to the fire's cube.
        dst_dir (str): Path of the trimmed cube (must not exist).
        plan (dict): Trim plan (see plan_trim).

    Raises:
        ValueError: Occurs when a TIF's band count matches neither the FEDS observations nor the hourly rows.
    """
    if is_unchanged(plan):
        shutil.copytree(src_dir, dst_dir)
        return

    n_rows, n_feds = len(plan['keep_rows']), len(plan['keep_bands'])
    for root, _, files in os.walk(src_dir):
        parts = Path(os.path.relpath(root, src_dir)).parts
        out_root = os.path.join(dst_dir, *parts)
        os.makedirs(out_root, exist_ok=True)
        if parts[:1] == (VIS_DIR,):
            continue
        for name in files:
            src_path, dst_path = os.path.join(root, name), os.path.join(out_root, name)
            if not parts and name == FIRE_TIMES_CSV:
                plan['fire_times'].to_csv(dst_path, index=False)
            elif name.lower().endswith(TIF_SUFFIXES):
                with rasterio.open(src_path) as src:
                    count = src.count
                if parts[:1] == (FIRE_SPREAD_DIR,):
                    if count != n_feds:
                        raise ValueError(f'{os.path.join(*parts, name)} has {count} bands but fire_times.csv has '
                                         f'{n_feds} FEDS rows')
                    _write_bands(src_path, dst_path, plan['keep_bands'])
                elif count == n_rows:
                    _write_bands(src_path, dst_path, plan['keep_rows'])
                elif count == 1:
                    shutil.copy2(src_path, dst_path)
                else:
                    raise ValueError(f'{os.path.join(*parts, name)} has {count} bands, matching neither the '
                                     f'{n_rows} rows of fire_times.csv nor a single static band')
            else:
                shutil.copy2(src_path, dst_path)


def check_cube(cube_dir):
    """
    Check a cube's band counts against its fire_times.csv: fire_spread TIFs need one band per feds=True row, other
    multi-band TIFs one band per row.

    Args:
        cube_dir (str): Path to a fire's cube.

    Returns:
        list: Problems found (empty when the cube is consistent).
    """
    if not os.path.isfile(os.path.join(cube_dir, FIRE_TIMES_CSV)):
        return [f'{FIRE_TIMES_CSV} not found']
    ft = read_fire_times(cube_dir)
    n_rows, n_feds = len(ft), int(ft['feds'].sum())
    problems = []
    for tif in sorted(Path(cube_dir).rglob('*')):
        if tif.suffix.lower() not in TIF_SUFFIXES:
            continue
        rel = tif.relative_to(cube_dir)
        with rasterio.open(tif) as src:
            count = src.count
        if rel.parts[0] == FIRE_SPREAD_DIR:
            if count != n_feds:
                problems.append(f'{rel}: {count} bands, {n_feds} FEDS rows')
        elif count not in (1, n_rows):
            problems.append(f'{rel}: {count} bands, {n_rows} rows')
    return problems


def check_existing(cube_dir, plan):
    """
    Check that an existing trimmed cube is consistent and matches the trim plan (same rows and FEDS observations).

    Args:
        cube_dir (str): Path to the existing trimmed cube.
        plan (dict): Trim plan (see plan_trim).

    Returns:
        list: Problems found (empty when the cube matches the plan).
    """
    problems = check_cube(cube_dir)
    if problems:
        return problems
    ft = read_fire_times(cube_dir)
    expected = plan['fire_times']
    if not (ft['time'].tolist() == expected['time'].tolist() and ft['feds'].tolist() == expected['feds'].tolist()):
        problems.append(f'{FIRE_TIMES_CSV} differs from the trim ({len(ft)} rows / {int(ft["feds"].sum())} FEDS '
                        f'rows found, {len(expected)} / {int(expected["feds"].sum())} expected)')
    return problems
