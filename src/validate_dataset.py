"""
Validate a PyroStack dataset release: one folder per fire (named by its MTBS Event_ID) containing fire_times.csv and
the five layer folders (fire_spread, fuel_structure, high_res_climate, low_res_climate, veg_fm_topo).

The script only reads the dataset. It is standalone (numpy, pandas, rasterio, scipy; tqdm optional), so it can be
copied to the machine that holds the dataset and run there.

Checks for each fire (severity on failure in brackets):
  Structure
    layer_present        each of the 27 layers exists exactly once [error; warning for Alaska fires, except
                         fire_spread layers]. Expected gaps are reported as layer_missing_expected [info, not an
                         issue]: roads in Alaska (not downloaded there) and high_res_climate in Alaska fires of 2012.
    unexpected_file      TIFs that are not one of the 27 layers [warning]. Live fuel moisture is the GSI1 version,
                         stored as lh.tif / lw.tif (or lh_gsi1.tif / lw_gsi1.tif); dead fuel moisture is m1, m10 and
                         m100. Any other version (e.g. m1_simard.tif) is unexpected, and two files for one layer
                         (lh.tif and lh_gsi1.tif) fail layer_present.
    readable             every TIF can be opened and read [error]
    fire_times           fire_times.csv is readable, hourly, consecutive and without duplicates, from 00:00 to 23:00,
                         with at least 4 FEDS steps, 12-hourly FEDS steps, and the hourly range one day (or 1.5 days,
                         when the window starts on an empty perimeter) before the first FEDS step to 23:00 one day
                         after the last one [error]
    band_count           fire_spread layers have one band per FEDS step, climate layers one band per hour, static
                         layers one band [error]
    grid_crs             EPSG:5070 (EPSG:3338 for Alaska fires) [error]
    grid_orientation     north-up [error]
    grid_resolution      the resolution of the layer's category [error]
    grid_bounds          the same bounds as farea; the detail says which edges are short of or beyond farea [error]
    grid_extent          the farea extent is a multiple of 9 km [error]
  Values (every layer, every band)
    missing              NaN or nodata values [error for fire_spread layers and for climate layers (cells missing in
                         only part of an hour); warning for static layers, whose gaps lie where the source has no
                         data (LANDFIRE and roads cover the US only: sea, Canada, Mexico) and cannot be filled; the
                         issue is split by whether the gap reaches the final burned area; info for aspect, where flat
                         cells have no aspect]. A fire_spread band that is entirely NaN means no data at that step
                         (e.g. no fireline) and is allowed: it is counted in empty_bands [info]; partly NaN bands are
                         errors. low_res_climate cells with no data at any hour are ERA5-Land's land-sea mask
                         (ERA5-Land has no data over the sea) and are kept as NaN: era5_sea_no_data [info, an
                         expected gap].
    missing_hours        climate hours with no data at all: the source has none for that hour (e.g. RTMA missing
                         from both AWS and GEE, with no back-up) [warning]
    fill_value           values <= -9000 that are not the declared nodata, i.e. a fill value such as -9999 that was
                         kept or blended into neighbouring cells by resampling [error]
    range                values outside the layer's valid range (LAYERS below) [error]
    categorical          categorical layers hold integers from their set of valid codes [error]
    Failed value checks report how many bad cells lie on the raster border and inside the final burned area.
  Fire spread consistency
    farea_nonempty       every FEDS step has a burned cell [error]
    farea_monotonic      a burned cell stays burned, so the burned area never decreases [error]
    fline_in_farea       fireline cells are burned cells [error]
    fline_on_edge        fireline cells are edge cells of farea (burned cells with an unburned 4-neighbour), as the
                         shrink + 70% rasterization rule defines them [error]
    fline_first_step     the first FEDS step has a fireline (the rule labels the whole edge until FEDS has one)
                         [error]
    fline_share, nfp_outside_farea, frp_frpconf_match   descriptive statistics [info]; frp_frpconf_match counts the
                         cells where only one of frp and frpconf is > 0, which is allowed
  Climate
    precip_accumulation  tp is hourly precipitation, not an accumulation: in rainy pixel-days, tp must not rise all
                         day and reset once a day as ERA5-Land's accumulated precipitation does [error]
    dewpoint_le_temp     d2m <= t2m + 0.5 K [warning]
    repeated_bands       consecutive identical hourly bands (stale or forward-filled hours) in t2m, d2m, sp, m1, ws
                         and wd, ignoring entirely missing bands [warning when more than 10% of hours repeat; info
                         for m1, which stays at its ceiling during rain or snow, so repeated hours are allowed]
  Trimming and filtering (only with --decisions)
    trim_window          number of FEDS steps and first FEDS time match the filter decisions file [error]
    Dataset-level: every fire with decision == include is in the dataset and no other fire is [error]

Outputs (in --results-dir):
  checks.csv        one row per fire, check and layer (passed or not), with severity, count, details, and the
                    affected bands (1-based band indices, e.g. 889-912; 1 for static layers; all for a whole-grid
                    problem) and their times (UTC, from fire_times.csv)
  issues.csv        the failed errors and warnings of checks.csv
  issue_fire_details.csv  per issue and fire: the failing layers with their bands and times
  fires.csv         per fire: number of errors and warnings
  layer_stats.csv   per fire and layer: bands, dtype, nodata, resolution, min, max, mean, missing cells
  issue_fires.csv   per issue (check, severity and the layers failing in the same fires): the list of fires
  summary.txt       the report: per check, fires tested and fires failing; then the list of fires for every issue
                    and every expected gap (the per-check table is also printed)
The exit code is 1 if any error-level check failed, otherwise 0.

Usage (from the repository root):
    python src/validate_dataset.py --dataset-dir=/path/to/pyrostack --results-dir=/path/to/validation
    python src/validate_dataset.py --dataset-dir=/path/to/pyrostack \
        --decisions=output/cubes_trimmed_filter0.5_4_96_decisions.csv --n-workers=16
    python src/validate_dataset.py --dataset-dir=/path/to/pyrostack --max-fires=10      # quick test
Fire folders may sit directly in --dataset-dir or one or two levels below it (e.g. unzipped year folders).
"""
import argparse
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from scipy import ndimage

try:
    from tqdm import tqdm
except ImportError:  # progress bar is optional
    def tqdm(iterable, **kwargs):
        return iterable

ERROR, WARN, INFO = 'error', 'warning', 'info'

CRS_EPSG = 5070
CRS_EPSG_ALASKA = 3338          # Alaska Albers, used for Alaska fires (processing_util.get_crs)
RES = {'fire_spread': 300, 'fuel_structure': 30, 'high_res_climate': 600, 'low_res_climate': 9000,
       'veg_fm_topo': 30}
CATEGORIES = tuple(RES)
COARSEST_RES = 9000
FILL_VALUE_MAX = -9000          # values at or below this are fill values (e.g. -9999), unless declared nodata
MIN_FEDS_STEPS = 4              # filtering criterion of the paper
ACCUMULATION_SHARE = 0.8        # tp is flagged as an accumulation when this share of rainy pixel-days never drops
MIN_RAINY_DAYS = 3              # ... and rain fell on at least this many different days (neighbouring pixels in one
                                # storm are not independent, so pixel-days alone are not enough)
EDGE_TOL_M = 1e-3               # tolerance on grid bounds (m)

FBFM13 = tuple(range(1, 14)) + (91, 92, 93, 98, 99)
FBFM40 = ((91, 92, 93, 98, 99) + tuple(range(101, 110)) + tuple(range(121, 125)) + tuple(range(141, 150))
          + tuple(range(161, 166)) + tuple(range(181, 190)) + tuple(range(201, 205)))


@dataclass(frozen=True)
class Layer:
    name: str
    category: str
    pattern: str            # regex matched against the lower-case file name without .tif
    temporal: str           # 'feds' (one band per FEDS step), 'hourly' or 'static'
    kind: str               # 'binary', 'continuous' or 'categorical'
    vmin: float
    vmax: float
    values: tuple = None    # valid codes of a categorical layer (None: any integer within vmin..vmax)
    missing_ok: bool = False


def _exact(name):
    return rf'^{name}$'


def _token(name):
    # The name within a longer LANDFIRE file name, e.g. lf2020_asp_conus, asp2020, 230evt, fbfm13 or f13
    return rf'(?<![a-z]){name}(?![a-z])'


# The 27 layers of the paper (Table of layers) and their valid values. Ranges follow inputData/layer_ranges.csv,
# except where the paper's units or the source data call for other bounds (frp, ws, temperatures, tp, elevation).
LAYERS = (
    Layer('farea', 'fire_spread', _exact('farea'), 'feds', 'binary', 0, 1, (0, 1)),
    Layer('fline', 'fire_spread', _exact('fline'), 'feds', 'binary', 0, 1, (0, 1)),
    Layer('nfp', 'fire_spread', _exact('nfp'), 'feds', 'binary', 0, 1, (0, 1)),
    # FRP density (W/m2) of VIIRS fire pixels reaches ~9,300 in 2020-2021
    Layer('frp', 'fire_spread', _exact('frp'), 'feds', 'continuous', 0, 20000),
    Layer('frpconf', 'fire_spread', _exact('frpconf'), 'feds', 'categorical', 0, 3, (0, 1, 2, 3)),
    Layer('cbd', 'fuel_structure', _exact('cbd'), 'static', 'continuous', 0, 45),
    Layer('cbh', 'fuel_structure', _exact('cbh'), 'static', 'continuous', 0, 510),
    Layer('cc', 'fuel_structure', _exact('cc'), 'static', 'continuous', 0, 100),
    Layer('ch', 'fuel_structure', _exact('ch'), 'static', 'continuous', 0, 510),
    Layer('lh', 'high_res_climate', r'^lh(_gsi1)?$', 'hourly', 'continuous', 0, 300),
    Layer('lw', 'high_res_climate', r'^lw(_gsi1)?$', 'hourly', 'continuous', 0, 300),
    Layer('m1', 'high_res_climate', _exact('m1'), 'hourly', 'continuous', 0, 100),
    Layer('m10', 'high_res_climate', _exact('m10'), 'hourly', 'continuous', 0, 100),
    Layer('m100', 'high_res_climate', _exact('m100'), 'hourly', 'continuous', 0, 100),
    Layer('wd', 'high_res_climate', _exact('wd'), 'hourly', 'continuous', 0, 360),
    Layer('ws', 'high_res_climate', _exact('ws'), 'hourly', 'continuous', 0, 200),            # mph
    Layer('d2m', 'low_res_climate', _exact('d2m'), 'hourly', 'continuous', 180, 340),         # K
    Layer('sp', 'low_res_climate', _exact('sp'), 'hourly', 'continuous', 50000, 110000),      # Pa
    Layer('t2m', 'low_res_climate', _exact('t2m'), 'hourly', 'continuous', 180, 340),         # K
    Layer('tp', 'low_res_climate', _exact('tp'), 'hourly', 'continuous', 0, 0.2),             # m/hr
    Layer('evt', 'veg_fm_topo', _token('evt'), 'static', 'categorical', 1, 9999),
    Layer('fbfm13', 'veg_fm_topo', _token('f(?:bfm)?13'), 'static', 'categorical', 1, 99, FBFM13),
    Layer('fbfm40', 'veg_fm_topo', _token('f(?:bfm)?40'), 'static', 'categorical', 91, 204, FBFM40),
    Layer('roads', 'veg_fm_topo', _token('roads'), 'static', 'categorical', 0, 23, (0, 20, 21, 22, 23)),
    # LANDFIRE aspect is -1 (or missing) on flat cells
    Layer('asp', 'veg_fm_topo', _token('asp'), 'static', 'continuous', -1, 360, missing_ok=True),
    Layer('elev', 'veg_fm_topo', _token('elev'), 'static', 'continuous', -100, 6200),          # m
    Layer('slpd', 'veg_fm_topo', _token('slpd'), 'static', 'continuous', 0, 90),               # degrees
)
LAYER_BY_NAME = {layer.name: layer for layer in LAYERS}
FIRE_SPREAD = [layer.name for layer in LAYERS if layer.category == 'fire_spread']
REPEAT_CHECK_LAYERS = ('t2m', 'd2m', 'sp', 'm1', 'ws', 'wd')
REPEAT_SHARE_MAX = 0.1          # repeated_bands warns when more than this share of hours repeat the previous hour
# Layers whose repeated hours are allowed (reported as info), and why
REPEAT_ALLOWED = {'m1': 'allowed: 1-h fuel moisture stays at its ceiling during rain or snow'}
# Kinds of static-layer gaps (missing check), the start of the detail
STATIC_GAP_KINDS = ('reaches the burned area', 'outside the burned area', 'burned area unknown')
# Info-level checks listed as expected gaps in the report (not counted as issues)
EXPECTED_GAP_CHECKS = ('layer_missing_expected', 'era5_sea_no_data')


def expected_missing(fid, layer, alaska_prefix):
    """Why a missing layer is expected for this fire, or None. The fire ID ends with the ignition date (YYYYMMDD)."""
    if not fid.upper().startswith(alaska_prefix):
        return None
    if layer.name == 'roads':
        return 'roads are not downloaded for Alaska'
    year = fid[-8:-4]
    if layer.category == 'high_res_climate' and year == '2012':
        return 'no high-resolution climate data for Alaska fires of 2012'
    return None


class Report:
    """Collects the check results of one fire."""

    def __init__(self, fid):
        self.fid = fid
        self.rows = []

    def add(self, check, passed, severity=ERROR, layer='', n_bad=0, detail='', bands=''):
        self.rows.append({'fire_id': self.fid, 'check': check, 'layer': layer, 'passed': bool(passed),
                          'severity': severity, 'n_bad': int(n_bad), 'detail': detail,
                          'bands': bands if not passed else '', 'times': ''})


# ----------------------------------------------------------------------------------------------------------------
# Finding fires and layers
# ----------------------------------------------------------------------------------------------------------------

def find_fires(dataset_dir, max_depth=3):
    """
    Find the fire folders (folders with a fire_times.csv or a fire_spread folder) up to max_depth levels below the
    dataset folder.

    Returns:
        dict: Fire ID (folder name) -> list of folder paths (more than one path means a duplicated fire).
    """
    fires = {}
    root = Path(dataset_dir)
    for depth in range(1, max_depth + 1):
        for d in root.glob('/'.join(['*'] * depth)):
            if d.is_dir() and ((d / 'fire_times.csv').is_file() or (d / 'fire_spread').is_dir()):
                fires.setdefault(d.name, []).append(str(d))
    # A fire folder's own subfolders (e.g. fire_spread) are never fires themselves
    return {fid: paths for fid, paths in fires.items() if fid not in CATEGORIES}


def match_layers(fire_dir):
    """
    Match the TIFs of a fire folder to the 27 layers.

    Returns:
        tuple: (dict layer name -> path, dict layer name -> list of paths matching more than once, list of TIFs that
         match no layer)
    """
    found, duplicates, unexpected = {}, {}, []
    for category in CATEGORIES:
        cat_dir = os.path.join(fire_dir, category)
        if not os.path.isdir(cat_dir):
            continue
        layers = [layer for layer in LAYERS if layer.category == category]
        files = [f for f in sorted(os.listdir(cat_dir)) if f.lower().endswith(('.tif', '.tiff'))]
        for file in files:
            stem = os.path.splitext(file)[0].lower()
            matches = [layer.name for layer in layers if re.search(layer.pattern, stem)]
            path = os.path.join(cat_dir, file)
            if not matches:
                unexpected.append(os.path.join(category, file))
            for name in matches:
                if name in found:
                    duplicates.setdefault(name, [found[name]]).append(path)
                else:
                    found[name] = path
    # TIFs outside the five category folders are unexpected too
    for path in Path(fire_dir).rglob('*.tif'):
        if path.parent.name not in CATEGORIES:
            unexpected.append(str(path.relative_to(fire_dir)))
    return found, duplicates, unexpected


# ----------------------------------------------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------------------------------------------

def border_mask(shape, width):
    """2D mask of the cells within `width` cells of the raster border."""
    mask = np.zeros(shape, bool)
    if width > 0:
        mask[:width, :] = mask[-width:, :] = True
        mask[:, :width] = mask[:, -width:] = True
    return mask


def to_grid(mask, mask_res, shape, res):
    """
    Map a 2D mask (e.g. the final burned area at 300 m) onto another grid with the same extent: a cell of the target
    grid is True if any cell of the mask within it is True. Returns None when the grids do not nest.
    """
    if mask is None:
        return None
    h, w = shape
    if res == mask_res:
        return mask if mask.shape == shape else None
    if res < mask_res and mask_res % res == 0:
        f = int(mask_res // res)
        out = np.repeat(np.repeat(mask, f, axis=0), f, axis=1)
        return out if out.shape == shape else None
    if res > mask_res and res % mask_res == 0:
        f = int(res // mask_res)
        if mask.shape != (h * f, w * f):
            return None
        return mask.reshape(h, f, w, f).any(axis=(1, 3))
    return None


def edge(farea):
    """Burned cells with an unburned 4-neighbour (as in the shrink + 70% rasterization rule)."""
    return farea & ~ndimage.binary_erosion(farea, border_value=1)


def describe_bad(bad, values, border2d, burned2d):
    """Short description of bad cells: count, value range, bands, and how many lie on the border / burned area."""
    bad2d = bad.any(axis=0) if bad.ndim == 3 else bad
    parts = [f'{int(bad.sum())} cells']
    vals = values[bad]
    vals = vals[np.isfinite(vals)] if vals.dtype.kind == 'f' else vals
    if vals.size:
        parts.append(f'values {vals.min():.6g}..{vals.max():.6g}')
    if bad.ndim == 3:
        flat = bad.reshape(bad.shape[0], -1)
        bands = np.flatnonzero(flat.any(axis=1)) + 1
        n_whole = int(flat.all(axis=1).sum())
        parts.append(f'{bands.size} bands ({bands[0]}..{bands[-1]}), {n_whole} of them entirely')
    parts.append(f'{int((bad2d & border2d).sum())} of {int(bad2d.sum())} locations on the border')
    if burned2d is not None:
        parts.append(f'{int((bad2d & burned2d).sum())} in the burned area')
    return '; '.join(parts)


def parse_feds_flag(series):
    return series.astype(str).str.strip().str.lower().isin(['true', '1', '1.0'])


def steps_with(mask):
    """1D mask of the steps (first axis) of a 3D mask that have any True cell."""
    if mask.shape[0] == 0:
        return np.zeros(0, bool)
    return mask.reshape(mask.shape[0], -1).any(axis=1)


MAX_RANGES = 20


def to_ranges(idx):
    """Sorted 1-based band indices as ranges, e.g. [1, 2, 3, 7] -> [(1, 3), (7, 7)]."""
    idx = np.asarray(sorted(set(int(i) for i in idx)))
    if idx.size == 0:
        return []
    breaks = np.flatnonzero(np.diff(idx) > 1)
    starts = np.r_[idx[0], idx[breaks + 1]]
    ends = np.r_[idx[breaks], idx[-1]]
    return list(zip(starts.tolist(), ends.tolist()))


def band_text(idx):
    """1-based band indices as text, e.g. '1-3, 7' (at most MAX_RANGES ranges, then '...')."""
    ranges = to_ranges(idx)
    text = ', '.join(f'{a}' if a == b else f'{a}-{b}' for a, b in ranges[:MAX_RANGES])
    return text + (', ...' if len(ranges) > MAX_RANGES else '')


def bad_bands(bad):
    """Bands (1-based, as text) of a 2D or 3D mask with any True cell; '1' for a single band."""
    if bad.ndim == 2 or bad.shape[0] == 1:
        return '1' if bad.any() else ''
    return band_text(np.flatnonzero(steps_with(bad)) + 1)


def band_times(bands, times):
    """The times (UTC) of band ranges such as '889-912, 950', from a DatetimeIndex of the bands."""
    if not bands or bands == 'all' or times is None:
        return ''
    fmt = '%Y-%m-%d %H:%M'
    out = []
    for part in bands.split(', '):
        if part == '...':
            out.append('...')
            continue
        a, _, b = part.partition('-')
        a, b = int(a), int(b or a)
        if not (1 <= a <= b <= len(times)):
            return ''
        out.append(times[a - 1].strftime(fmt) if a == b else
                   f'{times[a - 1].strftime(fmt)} to {times[b - 1].strftime(fmt)}')
    return '; '.join(out)


# ----------------------------------------------------------------------------------------------------------------
# Checks
# ----------------------------------------------------------------------------------------------------------------

def check_fire_times(rep, fire_dir):
    """Check fire_times.csv. Returns (hourly times, FEDS times) or (None, None) if it cannot be used."""
    path = os.path.join(fire_dir, 'fire_times.csv')
    try:
        ft = pd.read_csv(path)
        times = pd.DatetimeIndex(pd.to_datetime(ft['time']))
        feds = parse_feds_flag(ft['feds']).to_numpy()
    except Exception as e:
        rep.add('fire_times', False, detail=f'cannot read {path}: {e}')
        return None, None

    problems = []
    if len(times) == 0:
        rep.add('fire_times', False, detail='no rows')
        return None, None
    steps = np.diff(times.values).astype('timedelta64[m]').astype(int)
    if times.has_duplicates:
        problems.append(f'{int(times.duplicated().sum())} duplicated times')
    if (steps != 60).any():
        bad = np.flatnonzero(steps != 60)
        problems.append(f'{bad.size} gaps that are not 1 hour (first after {times[bad[0]]})')
    if times[0] != times[0].normalize():
        problems.append(f'starts at {times[0]}, not at 00:00')
    if times[-1] != times[-1].normalize() + pd.Timedelta(hours=23):
        problems.append(f'ends at {times[-1]}, not at 23:00')

    feds_times = times[feds]
    if len(feds_times) < MIN_FEDS_STEPS:
        problems.append(f'{len(feds_times)} FEDS steps (fewer than {MIN_FEDS_STEPS})')
    if len(feds_times):
        gaps = np.diff(feds_times.values).astype('timedelta64[m]').astype(int)
        if (gaps % 720 != 0).any() or (gaps <= 0).any():
            problems.append('FEDS steps are not a multiple of 12 hours apart')
        first, last = feds_times[0], feds_times[-1]
        # The window starts one day before the trimmed window's start; when that start is an empty perimeter, the
        # first FEDS step is 12 hours later than the window's start
        starts = {(first - pd.Timedelta(days=1)).normalize(), (first - pd.Timedelta(hours=36)).normalize()}
        if times[0] not in starts:
            problems.append(f'hourly range starts at {times[0]}, first FEDS step is {first}')
        end = last.normalize() + pd.Timedelta(days=1, hours=23)
        if times[-1] != end:
            problems.append(f'hourly range ends at {times[-1]}, expected {end} (last FEDS step {last})')
    rep.add('fire_times', not problems, detail='; '.join(problems) or
            f'{len(times)} hours, {len(feds_times)} FEDS steps, {feds_times[0]} to {feds_times[-1]}')
    return times, feds_times


def check_values(rep, layer, arr, nodata, burned2d, border2d):
    """Missing, fill-value, range and categorical checks of one layer. Returns its statistics."""
    is_float = arr.dtype.kind == 'f'
    missing = np.isnan(arr) if is_float else np.zeros(arr.shape, bool)
    if nodata is not None and not (isinstance(nodata, float) and np.isnan(nodata)):
        missing |= arr == nodata
    fill = ~missing & (arr <= FILL_VALUE_MAX)
    usable = ~missing & ~fill

    # Missing values
    n_missing = int(missing.sum())
    miss2d = missing.any(axis=0) if missing.ndim == 3 else missing
    if layer.missing_ok:
        rep.add('missing', True, INFO, layer.name, n_missing, f'{n_missing} missing cells allowed (flat cells)')
    elif layer.category == 'fire_spread':
        # An entirely NaN band means no data at that step (e.g. no fireline); only partly NaN bands are errors
        empty = missing.reshape(missing.shape[0], -1).all(axis=1)
        rep.add('empty_bands', True, INFO, layer.name, int(empty.sum()),
                f'{int(empty.sum())} of {empty.size} steps entirely NaN (no data)')
        partial = missing & ~empty[:, None, None]
        n_partial = int(partial.sum())
        rep.add('missing', n_partial == 0, ERROR, layer.name, n_partial,
                'partly missing bands: ' + describe_bad(partial, arr, border2d, burned2d) if n_partial else '',
                bad_bands(partial))
    elif layer.temporal != 'static':
        sea = np.zeros(missing.shape[1:], bool)
        if layer.category == 'low_res_climate' and missing.ndim == 3 and missing.shape[0] > 0:
            # ERA5-Land is land-only: cells with no data at any hour are its land-sea mask (sea), which is kept as
            # NaN. They are an expected gap.
            sea = missing.all(axis=0)
            n_sea = int(sea.sum())
            if n_sea:
                rep.add('era5_sea_no_data', False, INFO, layer.name, n_sea,
                        f'{n_sea} of {sea.size} cells have no ERA5-Land data at any hour (sea: ERA5-Land is '
                        f'land-only); kept as NaN', 'all')
            missing = missing & ~sea[None]
            n_missing = int(missing.sum())
        # Hours with no data at all (apart from the sea): the source has none for that hour and they cannot be filled
        # from it [warning]. Cells missing in only part of an hour (holes) are errors.
        land = ~sea.reshape(-1)
        flat = missing.reshape(missing.shape[0], -1)
        whole = flat[:, land].all(axis=1) if land.any() else np.zeros(flat.shape[0], bool)
        holes = missing & ~whole[:, None, None]
        n_holes, n_whole = int(holes.sum()), int(whole.sum())
        rep.add('missing', n_holes == 0, ERROR, layer.name, n_holes,
                'partly missing hours: ' + describe_bad(holes, arr, border2d, burned2d) if n_holes else '',
                bad_bands(holes))
        rep.add('missing_hours', n_whole == 0, WARN, layer.name, n_whole,
                f'{n_whole} of {whole.size} hours have no data at all (none in the source)' if n_whole else '',
                band_text(np.flatnonzero(whole) + 1))
    else:
        # Static layers: the gaps lie where the source has no data (LANDFIRE and roads cover the US only: sea, Canada,
        # Mexico) and cannot be filled [warning], split by whether the gap reaches the final burned area
        if n_missing == 0:
            rep.add('missing', True, WARN, layer.name)
        else:
            n_burned = int((miss2d & burned2d).sum()) if burned2d is not None else None
            kind = STATIC_GAP_KINDS[2] if n_burned is None else STATIC_GAP_KINDS[0] if n_burned else STATIC_GAP_KINDS[1]
            rep.add('missing', False, WARN, layer.name, n_missing,
                    f'{kind}: ' + describe_bad(missing, arr, border2d, burned2d), bad_bands(missing))

    # Fill values that are not declared nodata (e.g. -9999 kept, or blended into neighbours by resampling)
    n_fill = int(fill.sum())
    rep.add('fill_value', n_fill == 0, ERROR, layer.name, n_fill,
            describe_bad(fill, arr, border2d, burned2d) if n_fill else '', bad_bands(fill))

    # Range
    tol = 1e-6 * max(1.0, abs(layer.vmin), abs(layer.vmax))
    out = usable & ((arr < layer.vmin - tol) | (arr > layer.vmax + tol))
    n_out = int(out.sum())
    rep.add('range', n_out == 0, ERROR, layer.name, n_out,
            f'valid range {layer.vmin}..{layer.vmax}; ' + describe_bad(out, arr, border2d, burned2d) if n_out else '',
            bad_bands(out))

    # Categorical codes
    if layer.kind in ('binary', 'categorical'):
        non_integer = usable & (arr != np.round(arr)) if is_float else np.zeros(arr.shape, bool)
        bad = non_integer.copy()
        if layer.values is not None:
            bad |= usable & ~non_integer & ~np.isin(arr, layer.values)
        n_bad = int(bad.sum())
        detail = ''
        if n_bad:
            codes = np.unique(arr[bad & ~non_integer])
            detail = (f'{int(non_integer.sum())} non-integer cells (categorical data resampled by interpolation?); '
                      f'invalid codes {codes[:10].tolist()}; ' + describe_bad(bad, arr, border2d, burned2d))
        rep.add('categorical', n_bad == 0, ERROR, layer.name, n_bad, detail, bad_bands(bad))

    vals = arr[usable]
    return {'min': float(vals.min()) if vals.size else np.nan, 'max': float(vals.max()) if vals.size else np.nan,
            'mean': float(vals.mean(dtype=np.float64)) if vals.size else np.nan,
            'n_cells': int(arr.size), 'n_missing': n_missing, 'n_fill': n_fill, 'n_out_of_range': n_out}


def check_fire_spread(rep, arrays):
    """Consistency of farea, fline, nfp, frp and frpconf (arrays of shape (FEDS steps, rows, cols))."""
    farea = arrays.get('farea')
    if farea is None:
        return None
    fa = np.nan_to_num(farea, nan=0) > 0.5
    n_steps = fa.shape[0]

    empty = np.flatnonzero(fa.reshape(n_steps, -1).sum(axis=1) == 0)
    rep.add('farea_nonempty', empty.size == 0, ERROR, 'farea', empty.size,
            f'empty FEDS steps (1-based): {(empty + 1)[:10].tolist()}' if empty.size else '', band_text(empty + 1))

    lost = fa[:-1] & ~fa[1:]
    lost_steps = np.flatnonzero(steps_with(lost))
    area = fa.reshape(n_steps, -1).sum(axis=1)
    rep.add('farea_monotonic', lost_steps.size == 0, ERROR, 'farea', int(lost.sum()),
            f'{int(lost.sum())} cells unburned again at {lost_steps.size} steps (first at step {lost_steps[0] + 2}); '
            f'area decreases at {int((np.diff(area) < 0).sum())} steps' if lost_steps.size else '',
            band_text(lost_steps + 2))

    fline = arrays.get('fline')
    if fline is not None and fline.shape == farea.shape:
        fl = np.nan_to_num(fline, nan=0) > 0.5
        outside = fl & ~fa
        rep.add('fline_in_farea', not outside.any(), ERROR, 'fline', int(outside.sum()),
                f'{int(outside.sum())} fireline cells outside farea at '
                f'{int(steps_with(outside).sum())} steps' if outside.any() else '', bad_bands(outside))
        off_edge = np.zeros(n_steps, int)
        for i in range(n_steps):
            off_edge[i] = int((fl[i] & ~edge(fa[i])).sum())
        rep.add('fline_on_edge', off_edge.sum() == 0, ERROR, 'fline', int(off_edge.sum()),
                f'{int(off_edge.sum())} fireline cells that are not edge cells of farea at '
                f'{int((off_edge > 0).sum())} steps' if off_edge.sum() else '', band_text(np.flatnonzero(off_edge) + 1))
        rep.add('fline_first_step', fl[0].any(), ERROR, 'fline', 0 if fl[0].any() else 1,
                '' if fl[0].any() else 'no fireline at the first FEDS step', '1')
        share = float(steps_with(fl).mean())
        rep.add('fline_share', True, INFO, 'fline', 0, f'{share:.0%} of FEDS steps have a fireline')

    nfp = arrays.get('nfp')
    if nfp is not None and nfp.shape == farea.shape:
        nf = np.nan_to_num(nfp, nan=0) > 0.5
        n_nfp = int(nf.sum())
        n_out = int((nf & ~fa).sum())
        rep.add('nfp_outside_farea', True, INFO, 'nfp', n_out,
                f'{n_out} of {n_nfp} new fire pixel cells ({n_out / n_nfp:.1%}) outside farea' if n_nfp else
                'no new fire pixel cells')

    frp, frpconf = arrays.get('frp'), arrays.get('frpconf')
    if frp is not None and frpconf is not None and frp.shape == frpconf.shape:
        a = np.nan_to_num(frp, nan=0) > 0
        b = np.nan_to_num(frpconf, nan=0) > 0
        n_diff = int((a ^ b).sum())
        n_any = int((a | b).sum())
        rep.add('frp_frpconf_match', True, INFO, 'frpconf', n_diff,
                f'{n_diff} of {n_any} fire pixel cells have frp > 0 or frpconf > 0 but not both (allowed)')
    return fa[-1]


def accumulation_share(tp, times, start_hours=(23, 0, 1, 2), min_rain=1e-4, min_rises=3):
    """
    Share of rainy pixel-days in which tp never decreases during the day and rises at least `min_rises` times, the
    signature of ERA5-Land's accumulated precipitation, which rises through the day and restarts at 01:00 UTC. Days
    are tried for start hours around that time (allowing for a shifted time index), and the largest share is
    returned. Hourly (de-accumulated) precipitation scores well below 0.5.

    Returns:
        tuple: (largest share, number of rainy pixel-days tested at that start hour, number of different days with
         a rainy pixel, that start hour)
    """
    best = (0.0, 0, 0, None)
    flat = tp.reshape(tp.shape[0], -1)
    for start_hour in start_hours:
        day = (times - pd.Timedelta(hours=start_hour)).normalize()
        codes, _ = pd.factorize(day)
        n_rainy = n_rising = n_days = 0
        for code in np.unique(codes):
            idx = np.flatnonzero(codes == code)
            if idx.size < 12:
                continue
            sub = flat[idx]
            ok = np.isfinite(sub).all(axis=0)
            diffs = np.diff(sub, axis=0)
            rises = (diffs > 1e-7).sum(axis=0)
            rainy = ok & (np.where(np.isfinite(sub), sub, -np.inf).max(axis=0) > min_rain) & (rises >= min_rises)
            never_drops = (diffs >= -1e-7).all(axis=0)
            n_rainy += int(rainy.sum())
            n_rising += int((rainy & never_drops).sum())
            n_days += int(rainy.any())
        share = n_rising / n_rainy if n_rainy else 0.0
        if share > best[0] or best[3] is None:
            best = (share, n_rainy, n_days, start_hour)
    return best


def check_repeated_bands(rep, name, arr):
    """Share of hourly bands identical to the previous hour (stale or forward-filled hours)."""
    if arr.shape[0] < 2:
        return
    flat = arr.reshape(arr.shape[0], -1)
    has_data = ~np.isnan(flat).all(axis=1) if flat.dtype.kind == 'f' else np.ones(flat.shape[0], bool)
    same = np.array([has_data[i] and np.array_equal(flat[i], flat[i + 1], equal_nan=True)
                     for i in range(flat.shape[0] - 1)])
    share = float(same.mean())
    detail = f'{int(same.sum())} of {same.size} hours ({share:.0%}) identical to the previous hour' if same.any() else ''
    bands = band_text(np.flatnonzero(same) + 2)
    if name in REPEAT_ALLOWED:
        rep.add('repeated_bands', True, INFO, name, int(same.sum()),
                f'{detail} ({REPEAT_ALLOWED[name]})' if detail else '', bands)
    else:
        rep.add('repeated_bands', share <= REPEAT_SHARE_MAX, WARN, name, int(same.sum()), detail, bands)


def check_climate(rep, arrays, times):
    """Precipitation accumulation and dewpoint vs temperature."""
    tp = arrays.get('tp')
    if tp is not None and times is not None and tp.shape[0] == len(times):
        share, n_rainy, n_days, start_hour = accumulation_share(tp, times)
        if n_days < MIN_RAINY_DAYS:
            rep.add('precip_accumulation', True, ERROR, 'tp', 0,
                    f'{n_rainy} rainy pixel-days on {n_days} days: too few to test')
        else:
            accumulated = share >= ACCUMULATION_SHARE
            rep.add('precip_accumulation', not accumulated, ERROR, 'tp', n_rainy if accumulated else 0,
                    f'{share:.0%} of {n_rainy} rainy pixel-days ({n_days} days) rise all day without dropping (days '
                    f'starting at {start_hour:02d}:00 UTC)' + ('; tp looks like an accumulation' if accumulated else ''))

    t2m, d2m = arrays.get('t2m'), arrays.get('d2m')
    if t2m is not None and d2m is not None and t2m.shape == d2m.shape:
        both = np.isfinite(t2m) & np.isfinite(d2m)
        over = both & (d2m > t2m + 0.5)
        n_over = int(over.sum())
        rep.add('dewpoint_le_temp', n_over == 0, WARN, 'd2m', n_over,
                f'{n_over} of {int(both.sum())} cells with d2m > t2m + 0.5 K (max excess '
                f'{float((d2m - t2m)[over].max()):.2f} K)' if n_over else '', bad_bands(over))


def describe_bounds(bounds, ref):
    """
    Compare a layer's bounds with farea's. Returns '' when they match, otherwise e.g. 'smaller than farea: ends 60 m
    short at the bottom, 30 m short at the right'.
    """
    # Positive: the layer stops short of farea at that edge; negative: it extends beyond farea
    short = {'left': bounds.left - ref.left, 'bottom': bounds.bottom - ref.bottom,
             'right': ref.right - bounds.right, 'top': ref.top - bounds.top}
    diffs = {edge: d for edge, d in short.items() if abs(d) > EDGE_TOL_M}
    if not diffs:
        return ''
    if all(d > 0 for d in diffs.values()):
        kind = 'smaller than farea'
    elif all(d < 0 for d in diffs.values()):
        kind = 'larger than farea'
    else:
        kind = 'shifted from farea'
    parts = [f'{abs(d):g} m {"short" if d > 0 else "beyond"} at the {edge}' for edge, d in diffs.items()]
    return f'{kind}: ' + ', '.join(parts)


def check_fire(job):
    """
    Run all checks of one fire.

    Args:
        job (tuple): (fire ID, fire folder, options dict, this fire's row of the decisions file as a dict, or None)

    Returns:
        tuple: (check rows, layer statistics rows)
    """
    fid, fire_dir, opts, dec = job
    rep = Report(fid)
    stats = []
    is_alaska = fid.upper().startswith(opts['alaska_prefix'])

    times, feds_times = check_fire_times(rep, fire_dir)
    n_hours = len(times) if times is not None else None
    n_feds = len(feds_times) if feds_times is not None else None

    # Layers present
    files, duplicates, unexpected = match_layers(fire_dir)
    for layer in LAYERS:
        if layer.name in duplicates:
            rep.add('layer_present', False, ERROR, layer.name, len(duplicates[layer.name]),
                    'several files match: ' + ', '.join(os.path.relpath(p, fire_dir) for p in duplicates[layer.name]))
        elif layer.name not in files:
            reason = expected_missing(fid, layer, opts['alaska_prefix'])
            if reason:
                rep.add('layer_missing_expected', False, INFO, layer.name, 1, reason)
            else:
                severity = WARN if is_alaska and layer.category != 'fire_spread' else ERROR
                rep.add('layer_present', False, severity, layer.name, 1, f'missing in {layer.category}/')
        else:
            rep.add('layer_present', True, ERROR, layer.name)
    rep.add('layer_count', len(files) == len(LAYERS), INFO, '', len(LAYERS) - len(files),
            f'{len(files)} of {len(LAYERS)} layers')
    for f in unexpected:
        rep.add('unexpected_file', False, WARN, '', 1, f)

    # Grid metadata of every layer
    meta = {}
    for name, path in files.items():
        try:
            with rasterio.open(path) as src:
                meta[name] = {'crs': src.crs.to_epsg() if src.crs else None, 'transform': src.transform,
                              'bounds': src.bounds, 'count': src.count, 'dtype': src.dtypes[0],
                              'nodata': src.nodata, 'shape': (src.height, src.width)}
        except Exception as e:
            rep.add('readable', False, ERROR, name, 1, str(e))
    ref = meta.get('farea') or (next(iter(meta.values())) if meta else None)
    expected_crs = CRS_EPSG_ALASKA if is_alaska else CRS_EPSG
    for name, m in meta.items():
        layer = LAYER_BY_NAME[name]
        t = m['transform']
        whole = '1' if layer.temporal == 'static' else 'all'
        rep.add('grid_crs', m['crs'] == expected_crs, ERROR, name, int(m['crs'] != expected_crs),
                f'CRS EPSG:{m["crs"]}, expected EPSG:{expected_crs}' if m['crs'] != expected_crs else '', whole)
        north_up = t.b == 0 and t.d == 0 and t.e < 0
        rep.add('grid_orientation', north_up, ERROR, name, int(not north_up), '' if north_up else 'not north-up',
                whole)
        res_ok = abs(t.a - RES[layer.category]) <= 1e-6 and abs(-t.e - RES[layer.category]) <= 1e-6
        rep.add('grid_resolution', res_ok, ERROR, name, int(not res_ok),
                '' if res_ok else f'resolution {t.a:g} x {-t.e:g} m, expected {RES[layer.category]} m', whole)
        if ref is not None and name != 'farea':
            detail = describe_bounds(m['bounds'], ref['bounds'])
            rep.add('grid_bounds', not detail, ERROR, name, int(bool(detail)), detail, whole)
        if name == 'farea':
            b = m['bounds']
            bad = [size for size in (b.right - b.left, b.top - b.bottom)
                   if abs(size / COARSEST_RES - round(size / COARSEST_RES)) > 1e-6]
            rep.add('grid_extent', not bad, ERROR, name, len(bad),
                    f'extent {b.right - b.left:g} x {b.top - b.bottom:g} m is not a multiple of {COARSEST_RES} m'
                    if bad else '', whole)

        expected = {'feds': n_feds, 'hourly': n_hours, 'static': 1}[layer.temporal]
        if expected is not None:
            rep.add('band_count', m['count'] == expected, ERROR, name, abs(m['count'] - expected),
                    f'{m["count"]} bands, expected {expected} ({layer.temporal})' if m['count'] != expected else '')

    # Read layers one at a time (fire_spread first, for the burned area used by the other layers' checks)
    def read(name):
        try:
            with rasterio.open(files[name]) as src:
                return src.read()
        except Exception as e:
            rep.add('readable', False, ERROR, name, 1, str(e))
            return None

    def record_stats(name, arr, s):
        m = meta[name]
        stats.append({'fire_id': fid, 'layer': name, 'file': os.path.relpath(files[name], fire_dir),
                      'bands': arr.shape[0], 'rows': arr.shape[1], 'cols': arr.shape[2], 'dtype': m['dtype'],
                      'nodata': m['nodata'], 'res': m['transform'].a, **s})

    fs_res = RES['fire_spread']
    fs_arrays = {}
    for name in FIRE_SPREAD:
        if name not in meta:
            continue
        arr = read(name)
        if arr is None:
            continue
        border = border_mask(arr.shape[1:], opts['border_px'])
        s = check_values(rep, LAYER_BY_NAME[name], arr, meta[name]['nodata'], None, border)
        record_stats(name, arr, s)
        fs_arrays[name] = arr
    shapes = {a.shape for a in fs_arrays.values()}
    if len(shapes) > 1:
        rep.add('band_count', False, ERROR, 'fire_spread', len(shapes),
                f'fire_spread layers differ in shape: { {k: v.shape for k, v in fs_arrays.items()} }')
    burned = check_fire_spread(rep, fs_arrays)
    fs_arrays.clear()

    climate = {}
    for layer in LAYERS:
        if layer.category == 'fire_spread' or layer.name not in meta:
            continue
        arr = read(layer.name)
        if arr is None:
            continue
        burned2d = to_grid(burned, fs_res, arr.shape[1:], meta[layer.name]['transform'].a)
        border = border_mask(arr.shape[1:], opts['border_px'])
        s = check_values(rep, layer, arr, meta[layer.name]['nodata'], burned2d, border)
        record_stats(layer.name, arr, s)
        if layer.name in REPEAT_CHECK_LAYERS:
            check_repeated_bands(rep, layer.name, arr)
        if layer.name in ('tp', 't2m', 'd2m'):     # 9 km layers: small enough to keep
            climate[layer.name] = arr.astype('float64') if arr.dtype.kind != 'f' else arr
        del arr
    check_climate(rep, climate, times)

    # Trimming and filtering
    if dec is not None and feds_times is not None:
        problems = []
        if int(dec['n_feds_times']) != n_feds:
            problems.append(f'{n_feds} FEDS steps, decisions file has {int(dec["n_feds_times"])}')
        first = pd.Timestamp(dec['first_feds_time'])
        if len(feds_times) and feds_times[0] != first:
            problems.append(f'first FEDS step {feds_times[0]}, decisions file has {first}')
        rep.add('trim_window', not problems, ERROR, '', len(problems), '; '.join(problems))

    # Times (UTC) of the affected bands of dynamic layers
    for row in rep.rows:
        layer = LAYER_BY_NAME.get(row['layer'])
        if row['bands'] and layer is not None and layer.temporal != 'static':
            index = feds_times if layer.temporal == 'feds' else times
            row['times'] = band_times(row['bands'], pd.DatetimeIndex(index) if index is not None else None)
    return rep.rows, stats


# ----------------------------------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------------------------------

def parse_args(args=None):
    parser = argparse.ArgumentParser(
        description='Validate a PyroStack dataset release (see the module docstring for the checks).',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--dataset-dir', required=True, help='Folder with one folder per fire')
    parser.add_argument('--results-dir', default=None,
                        help='Output folder (default: <dataset-dir>_validation next to the dataset)')
    parser.add_argument('--decisions', default=None,
                        help='Filter decisions CSV (Event_ID, decision, n_feds_times, first_feds_time) to check the '
                             'fire list and each fire\'s trimmed FEDS window against')
    parser.add_argument('--fids', nargs='+', default=None, help='Only check these fires')
    parser.add_argument('--max-fires', type=int, default=None, help='Only check the first N fires (for testing)')
    parser.add_argument('--n-workers', type=int, default=4, help='Fires checked in parallel')
    parser.add_argument('--alaska-prefix', default='AK', help='Event_ID prefix of Alaska fires')
    parser.add_argument('--border-px', type=int, default=2,
                        help='Width (cells) of the raster border reported separately for bad values')
    return parser.parse_args(args)


SEVERITY_ORDER = {ERROR: 0, WARN: 1, INFO: 2}


def issue_kind(row):
    """
    Sub-type of an issue used to split its fire list (grid_bounds: smaller than, larger than or shifted from farea;
    static-layer gaps: whether they reach the burned area).
    """
    prefix = row['detail'].split(':')[0] if ':' in row['detail'] else ''
    if row['check'] == 'grid_bounds' or (row['check'] == 'missing' and prefix in STATIC_GAP_KINDS):
        return prefix
    return ''


def fires_by_issue(rows):
    """
    One row per issue: check, severity and kind, with the layers of one category that fail in exactly the same fires
    merged.

    Returns:
        pd.DataFrame: check, kind, severity, layers, n_fires, example (fire: detail), fire_ids (space separated)
    """
    out = []
    if rows.empty:
        return pd.DataFrame(columns=['check', 'kind', 'severity', 'layers', 'n_fires', 'example', 'fire_ids'])
    category = rows['layer'].map(lambda l: LAYER_BY_NAME[l].category if l in LAYER_BY_NAME else '')
    rows = rows.assign(kind=rows.apply(issue_kind, axis=1), category=category)
    for (check, kind, severity, _), g in rows.groupby(['check', 'kind', 'severity', 'category'], sort=True):
        merged = {}
        for layer, gl in g.groupby('layer', sort=True):
            merged.setdefault(frozenset(gl['fire_id']), []).append(layer)
        for fset, layers in merged.items():
            first = g[g['layer'].isin(layers)].iloc[0]
            out.append({'check': check, 'kind': kind, 'severity': severity,
                        'layers': ', '.join(l for l in layers if l), 'n_fires': len(fset),
                        'example': f'{first["fire_id"]}: {first["detail"]}', 'fire_ids': ' '.join(sorted(fset))})
    df = pd.DataFrame(out)
    if df.empty:
        return df
    df['order'] = df['severity'].map(SEVERITY_ORDER)
    return df.sort_values(['order', 'check', 'kind', 'n_fires'], ascending=[True, True, True, False]) \
        .drop(columns='order').reset_index(drop=True)


def fire_details(rows, groups):
    """
    One row per issue (as in fires_by_issue), fire and set of bands: the layers failing with the same bands and times.

    Returns:
        pd.DataFrame: check, kind, severity, issue_layers, fire_id, layers, bands, times, detail
    """
    cols = ['check', 'kind', 'severity', 'issue_layers', 'fire_id', 'layers', 'bands', 'times', 'detail']
    if rows.empty or groups.empty:
        return pd.DataFrame(columns=cols)
    rows = rows.assign(kind=rows.apply(issue_kind, axis=1))
    out = []
    for g in groups.itertuples():
        layers = [l for l in g.layers.split(', ') if l] or ['']
        sub = rows[(rows['check'] == g.check) & (rows['kind'] == g.kind) & (rows['severity'] == g.severity)
                   & rows['layer'].isin(layers) & rows['fire_id'].isin(g.fire_ids.split())]
        for (fid, bands, times), gf in sub.groupby(['fire_id', 'bands', 'times'], sort=True):
            out.append({'check': g.check, 'kind': g.kind, 'severity': g.severity, 'issue_layers': g.layers,
                        'fire_id': fid, 'layers': ', '.join(l for l in gf['layer'] if l), 'bands': bands,
                        'times': times, 'detail': gf.iloc[0]['detail']})
    return pd.DataFrame(out, columns=cols)


def format_fire_list(fire_ids, per_line=5, indent='    '):
    ids = fire_ids.split()
    return [indent + '  '.join(ids[i:i + per_line]) for i in range(0, len(ids), per_line)]


def write_summary(checks, fires_df, dataset_level, n_fires, dataset_dir, issue_groups, expected_groups):
    """The report: overview table, then the fires of every issue and of every expected gap."""
    lines = ['PyroStack validation report', f'Dataset: {dataset_dir}', '',
             f'Fires checked: {n_fires}',
             f'Fires with errors: {int((fires_df["n_errors"] > 0).sum())}',
             f'Fires with warnings: {int((fires_df["n_warnings"] > 0).sum())}', '']
    for row in dataset_level:
        lines.append(f'[{row["severity"].upper()}] {row["check"]}: {row["detail"]}')
    if dataset_level:
        lines.append('')

    # 1. One line per check that passed everywhere, one line per failing layer and severity otherwise
    lines += ['=' * 118, '1. Checks', '=' * 118,
              f'{"check":20s} {"layer":9s} {"result":8s} {"fires":>6s} {"failing":>8s}  examples | first detail']
    tested = checks[checks['severity'] != INFO]
    for check, gc in tested.groupby('check', sort=True):
        n_tested_fires = gc['fire_id'].nunique()
        failed = gc[~gc['passed']]
        if failed.empty:
            n_layers = gc.loc[gc['layer'] != '', 'layer'].nunique()
            layers = f'{n_layers} layers' if n_layers else ''
            lines.append(f'{check:20s} {layers:9s} {"ok":8s} {n_tested_fires:6d} {0:8d}')
            continue
        for (layer, severity), gs in failed.groupby(['layer', 'severity'], sort=True):
            fids = gs['fire_id'].unique()
            n_tested = gc.loc[gc['layer'] == layer, 'fire_id'].nunique()
            lines.append(f'{check:20s} {layer:9s} {severity:8s} {n_tested:6d} {len(fids):8d}  '
                         f'{", ".join(fids[:3])}{" ..." if len(fids) > 3 else ""} | {gs.iloc[0]["detail"][:150]}')

    # 2. Fires of every issue
    lines += ['', '=' * 118, '2. Fires by issue (errors, then warnings). Details per fire are in issues.csv.', '=' * 118]
    if issue_groups.empty:
        lines.append('No issues.')
    for i, g in enumerate(issue_groups.itertuples(), 1):
        kind = f' ({g.kind})' if g.kind else ''
        lines += ['', f'2.{i} [{g.severity.upper()}] {g.check}{kind} | {g.layers or "-"} | {g.n_fires} fires',
                  f'    e.g. {g.example[:300]}', '    (bands and times per fire: issue_fire_details.csv)']
        lines += format_fire_list(g.fire_ids)

    # 3. Expected gaps
    lines += ['', '=' * 118, '3. Expected gaps (not counted as issues)', '=' * 118]
    if expected_groups.empty:
        lines.append('None.')
    for i, g in enumerate(expected_groups.itertuples(), 1):
        lines += ['', f'3.{i} {g.check} | {g.layers or "-"} | {g.n_fires} fires', f'    {g.example.split(": ", 1)[1]}']
        lines += format_fire_list(g.fire_ids)

    # 4. Allowed (not counted as issues)
    lines += ['', '=' * 118, '4. Allowed (not counted as issues)', '=' * 118,
              '', '4.1 Entirely NaN fire_spread bands (no data at that step)']
    eb = checks[checks['check'] == 'empty_bands']
    steps = eb['detail'].str.extract(r'of (\d+) steps')[0].astype(float)
    for layer, ge in eb.assign(steps=steps).groupby('layer', sort=False):
        lines.append(f'    {layer:8s} {int((ge["n_bad"] > 0).sum()):5d} fires with entirely NaN bands; '
                     f'{int(ge["n_bad"].sum())} of {int(ge["steps"].sum())} steps')
    for i, (layer, why) in enumerate(REPEAT_ALLOWED.items(), 2):
        rb = checks[(checks['check'] == 'repeated_bands') & (checks['layer'] == layer) & (checks['n_bad'] > 0)]
        hours = rb['detail'].str.extract(r'^(\d+) of (\d+) hours').astype(float)
        many = rb[hours[0] / hours[1] > REPEAT_SHARE_MAX]
        lines += ['', f'4.{i} {layer} hours identical to the previous hour ({why})',
                  f'    {len(rb)} fires with repeated hours; {len(many)} with more than {REPEAT_SHARE_MAX:.0%} of hours:']
        lines += format_fire_list(' '.join(sorted(many['fire_id'])))
    return '\n'.join(lines)


def main(args=None):
    a = parse_args(args)
    dataset_dir = os.path.abspath(a.dataset_dir)
    results_dir = a.results_dir or dataset_dir.rstrip('/\\') + '_validation'
    os.makedirs(results_dir, exist_ok=True)

    fires = find_fires(dataset_dir)
    dataset_level = []
    for fid, paths in sorted(fires.items()):
        if len(paths) > 1:
            dataset_level.append({'check': 'duplicate_fire', 'severity': ERROR,
                                  'detail': f'{fid} in {len(paths)} folders: {paths}'})
    fids = sorted(fires)
    if a.fids:
        missing = sorted(set(a.fids) - set(fids))
        if missing:
            print(f'Not found in the dataset: {missing}')
        fids = [f for f in fids if f in set(a.fids)]
    if a.max_fires:
        fids = fids[:a.max_fires]
    if not fids:
        sys.exit(f'No fire folders found in {dataset_dir}')

    decisions = None
    if a.decisions:
        dec = pd.read_csv(a.decisions)
        dec = dec[dec['decision'] == 'include']
        decisions = dec.set_index('Event_ID').to_dict(orient='index')
        if not a.fids and not a.max_fires:
            not_in_dataset = sorted(set(decisions) - set(fires))
            not_included = sorted(set(fires) - set(decisions))
            dataset_level.append({'check': 'fire_list', 'severity': ERROR if not_in_dataset or not_included else INFO,
                                  'detail': f'{len(decisions)} included fires in the decisions file; '
                                            f'{len(not_in_dataset)} missing from the dataset {not_in_dataset[:5]}; '
                                            f'{len(not_included)} in the dataset but not included {not_included[:5]}'})

    opts = {'alaska_prefix': a.alaska_prefix.upper(), 'border_px': a.border_px}
    jobs = []
    for fid in fids:
        dec_row = None
        if decisions is not None and fid in decisions:
            dec_row = {k: decisions[fid][k] for k in ('n_feds_times', 'first_feds_time')}
        jobs.append((fid, fires[fid][0], opts, dec_row))
    rows, stats = [], []
    if a.n_workers > 1:
        with ProcessPoolExecutor(max_workers=a.n_workers) as pool:
            futures = {pool.submit(check_fire, job): job[0] for job in jobs}
            for fut in tqdm(as_completed(futures), total=len(futures), desc='Checking fires'):
                fid = futures[fut]
                try:
                    r, s = fut.result()
                except Exception as e:
                    r, s = [{'fire_id': fid, 'check': 'crashed', 'layer': '', 'passed': False, 'severity': ERROR,
                             'n_bad': 1, 'detail': repr(e)}], []
                rows.extend(r)
                stats.extend(s)
    else:
        for job in tqdm(jobs, desc='Checking fires'):
            try:
                r, s = check_fire(job)
            except Exception as e:
                r, s = [{'fire_id': job[0], 'check': 'crashed', 'layer': '', 'passed': False, 'severity': ERROR,
                         'n_bad': 1, 'detail': repr(e)}], []
            rows.extend(r)
            stats.extend(s)

    checks = pd.DataFrame(rows).sort_values(['fire_id', 'check', 'layer'], kind='stable')
    issues = checks[~checks['passed'] & checks['severity'].isin([ERROR, WARN])]
    fires_df = pd.DataFrame({'fire_id': fids})
    fires_df['alaska'] = fires_df['fire_id'].str.upper().str.startswith(opts['alaska_prefix'])
    for severity, col in ((ERROR, 'n_errors'), (WARN, 'n_warnings')):
        counts = issues[issues['severity'] == severity].groupby('fire_id').size()
        fires_df[col] = fires_df['fire_id'].map(counts).fillna(0).astype(int)
    fires_df['path'] = fires_df['fire_id'].map(lambda f: fires[f][0])

    issue_groups = fires_by_issue(issues)
    expected_rows = checks[checks['check'].isin(EXPECTED_GAP_CHECKS) & ~checks['passed']]
    expected_groups = fires_by_issue(expected_rows)
    details = pd.concat([fire_details(issues, issue_groups), fire_details(expected_rows, expected_groups)],
                        ignore_index=True)

    checks.to_csv(os.path.join(results_dir, 'checks.csv'), index=False)
    issues.to_csv(os.path.join(results_dir, 'issues.csv'), index=False)
    issue_groups.to_csv(os.path.join(results_dir, 'issue_fires.csv'), index=False)
    details.to_csv(os.path.join(results_dir, 'issue_fire_details.csv'), index=False)
    fires_df.to_csv(os.path.join(results_dir, 'fires.csv'), index=False)
    pd.DataFrame(stats).to_csv(os.path.join(results_dir, 'layer_stats.csv'), index=False)
    summary = write_summary(checks, fires_df, dataset_level, len(fids), dataset_dir, issue_groups, expected_groups)
    with open(os.path.join(results_dir, 'summary.txt'), 'w') as f:
        f.write(summary + '\n')
    print(summary.split('\n2. Fires by issue')[0].rsplit('\n', 1)[0])     # the overview; the fire lists are in the file
    print(f'\nResults written to {results_dir} (summary.txt has the list of fires of every issue)')

    any_error = (fires_df['n_errors'] > 0).any() or any(r['severity'] == ERROR for r in dataset_level)
    return 1 if any_error else 0


if __name__ == '__main__':
    sys.exit(main())
