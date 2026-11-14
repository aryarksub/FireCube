"""
Gridded time of arrival (TOA) of the compared product against NIROPS.

For each kept NIROPS fire (matching.match_fires), the product's arrival time raster is
read over a window that covers the matched fire's final perimeter and the NIROPS
perimeters. Cells outside the matched fire's final perimeter are masked, so a
neighbouring fire on the same raster does not enter. Each NIROPS perimeter except the
last (the fires were matched on it) contributes its one-cell outline on the same grid;
the earliest perimeter wins where outlines overlap. ΔTOA = product − NIROPS in hours on
the outline cells where the product has a time; negative means the product is earlier.

Per cell also the spread rate at the NIROPS edge: the distance from the cell to the
previous NIROPS perimeter over the time between the two flights. It is NaN on the
outline of the first perimeter.
"""
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import rasterio.features
import rasterio.windows
from scipy import ndimage

from utils import stats
from utils.nirops import NIROPS_DT_COL

WITHIN_HR = (12.0, 24.0)
# one VIIRS pixel (375 m) per 12 hours: the slowest spread a 12-hourly VIIRS product
# resolves
PIXEL_PER_STEP_M_PER_HR = 375.0 / 12.0
SPREAD_SETS = ('all', 'pixel', 'fastest_third')
PAD_CELLS = 2


def hours_since(times, epoch):
    """
    Hours from `epoch` to each time.

    Parameters
    ----------
    times : pandas.Series
        tz-aware UTC.
    epoch : pandas.Timestamp
        tz-aware UTC.

    Returns
    -------
    numpy.ndarray of float64
    """
    return ((times - epoch).dt.total_seconds() / 3600.0).to_numpy(dtype=float)


def rasterize(geom, transform, shape, all_touched=False):
    """Boolean mask of a geometry on a grid."""
    return rasterio.features.rasterize([(geom, 1)], out_shape=shape, transform=transform,
                                       fill=0, dtype='uint8',
                                       all_touched=all_touched).astype(bool)


def read_window(src, geoms, pad=PAD_CELLS):
    """
    Arrival time raster over the bounds of some geometries.

    Parameters
    ----------
    src : rasterio.DatasetReader
        Arrival time raster, band 1, in a projected CRS.
    geoms : geopandas.GeoSeries
        Geometries in the raster's CRS.
    pad : int
        Cells added around the bounds.

    Returns
    -------
    toa : numpy.ndarray of float64
        NaN at nodata.
    transform : affine.Affine
    """
    x0, y0, x1, y1 = geoms.total_bounds
    res_x, res_y = src.res
    win = rasterio.windows.from_bounds(x0 - pad * res_x, y0 - pad * res_y,
                                       x1 + pad * res_x, y1 + pad * res_y, src.transform)
    win = win.round_offsets().round_lengths()
    toa = src.read(1, window=win, boundless=True, fill_value=np.nan).astype(float)
    if src.nodata is not None and not np.isnan(src.nodata):
        toa[toa == src.nodata] = np.nan
    return toa, src.window_transform(win)


def nirops_outlines(perims, hours, transform, shape, cell_m):
    """
    NIROPS TOA on the outline cells of each perimeter, and the attributes of each cell.

    Parameters
    ----------
    perims : geopandas.GeoDataFrame
        NIROPS perimeters of one fire in time order, in the grid's CRS.
    hours : numpy.ndarray
        Time of each perimeter (hours since the epoch).
    transform : affine.Affine
    shape : tuple of int
    cell_m : float
        Cell size in metres.

    Returns
    -------
    dict of numpy.ndarray
        toa (NaN off the outlines), k (index of the perimeter that set the cell, -1
        elsewhere), inside_prev (cell inside perimeter k-1), inside_earlier (inside any
        perimeter before k), dist_prev_m (distance to the nearest cell of perimeter k-1,
        0 inside it, NaN for k = 0).
    """
    n = len(perims)
    filled = [ndimage.binary_fill_holes(rasterize(g, transform, shape))
              for g in perims.geometry]
    outlines = [f & ~ndimage.binary_erosion(f) for f in filled]
    toa = np.full(shape, np.nan)
    k = np.full(shape, -1, dtype=int)
    for i in range(n - 1, -1, -1):      # reverse order: the earliest wins on overlap
        toa[outlines[i]] = hours[i]
        k[outlines[i]] = i
    inside_prev = np.zeros(shape, dtype=bool)
    inside_earlier = np.zeros(shape, dtype=bool)
    dist_prev = np.full(shape, np.nan)
    earlier = np.zeros(shape, dtype=bool)
    for i in range(n):
        sel = k == i
        if i > 0 and sel.any():
            prev = filled[i - 1]
            inside_prev[sel] = prev[sel]
            inside_earlier[sel] = earlier[sel]
            if prev.any():
                dist_prev[sel] = ndimage.distance_transform_edt(~prev)[sel] * cell_m
        earlier |= filled[i]
    return dict(toa=toa, k=k, inside_prev=inside_prev, inside_earlier=inside_earlier,
                dist_prev_m=dist_prev)


def fire_cells(src, nirops_fire, final_geom, epoch):
    """
    Cell table of one fire, and its rasters.

    Parameters
    ----------
    src : rasterio.DatasetReader
        Arrival time raster (hours since `epoch`).
    nirops_fire : geopandas.GeoDataFrame
        NIROPS perimeters of the fire without its last one, in the raster's CRS.
    final_geom : shapely.Geometry
        Final perimeter of the matched fire, in the raster's CRS.
    epoch : pandas.Timestamp

    Returns
    -------
    cells : pandas.DataFrame
        One row per NIROPS outline cell: row, col (in the window), k (1 = first
        perimeter), n_nirops, nirops_toa_hr, model_toa_hr, delta_toa_hr (NaN where the
        product has no time), t_prev_hr, gap_hr, inside_prev, inside_earlier,
        dist_prev_m, spread_m_per_hr.
    rasters : dict
        model (masked), nirops, delta, transform.
    """
    nf = nirops_fire.sort_values(NIROPS_DT_COL)
    geoms = gpd.GeoSeries(list(nf.geometry) + [final_geom], crs=nf.crs)
    model, tf = read_window(src, geoms)
    model[~rasterize(final_geom, tf, model.shape, all_touched=True)] = np.nan
    hours = hours_since(nf[NIROPS_DT_COL], epoch)
    att = nirops_outlines(nf, hours, tf, model.shape, abs(tf.a))
    rows, cols = np.nonzero(~np.isnan(att['toa']))
    kk = att['k'][rows, cols]
    t_prev = np.where(kk > 0, hours[np.maximum(kk - 1, 0)], np.nan)
    gap = hours[kk] - t_prev
    dist = att['dist_prev_m'][rows, cols]
    model_c = model[rows, cols]
    nir_c = att['toa'][rows, cols]
    cells = pd.DataFrame({'row': rows, 'col': cols, 'k': kk + 1, 'n_nirops': len(nf),
                          'nirops_toa_hr': nir_c, 'model_toa_hr': model_c,
                          'delta_toa_hr': model_c - nir_c, 't_prev_hr': t_prev,
                          'gap_hr': gap, 'inside_prev': att['inside_prev'][rows, cols],
                          'inside_earlier': att['inside_earlier'][rows, cols],
                          'dist_prev_m': dist,
                          'spread_m_per_hr': np.where(gap > 0, dist / gap, np.nan)})
    delta = np.full(model.shape, np.nan)
    delta[rows, cols] = cells['delta_toa_hr']
    return cells, dict(model=model, nirops=att['toa'], delta=delta, transform=tf)


def fire_stats(cells, within=WITHIN_HR):
    """
    Per fire: cells with a ΔTOA, median ΔTOA and the shares within each bound.

    Parameters
    ----------
    cells : pandas.DataFrame
        Cell table of all fires (nirops_id, delta_toa_hr).

    Returns
    -------
    pandas.DataFrame
        Index nirops_id; n_cells, delta_median_hr, share_within_<b>h.
    """
    d = cells.dropna(subset=['delta_toa_hr'])
    g = d.groupby('nirops_id')['delta_toa_hr']
    out = pd.DataFrame({'n_cells': g.size(), 'delta_median_hr': g.median()})
    for b in within:
        out[f'share_within_{int(b)}h'] = g.agg(lambda s, b=b: float((s.abs() <= b).mean()))
    return out


def spread_sets(cells, pixel_m_per_hr=PIXEL_PER_STEP_M_PER_HR):
    """
    Nested cell sets by the spread rate at the NIROPS edge.

    - 'all': every cell with a ΔTOA.
    - 'pixel': cells spreading at least `pixel_m_per_hr`.
    - 'fastest_third': cells above the upper tercile of the spread rate of the cells
      with k > 1.

    Parameters
    ----------
    cells : pandas.DataFrame
        Cell table (k, spread_m_per_hr, delta_toa_hr).

    Returns
    -------
    masks : dict of str to numpy.ndarray of bool
        One mask over the rows of `cells` with a ΔTOA, per SPREAD_SETS name.
    upper_tercile : float
        Spread rate (m/h) of the fastest third.
    """
    d = cells.dropna(subset=['delta_toa_hr'])
    rate = d['spread_m_per_hr']
    upper_tercile = float(rate[d['k'] > 1].quantile(2 / 3))
    masks = {'all': np.ones(len(d), dtype=bool),
             'pixel': (rate >= pixel_m_per_hr).to_numpy(),
             'fastest_third': (rate > upper_tercile).to_numpy()}
    return masks, upper_tercile


def scores(fires, n_boot=stats.N_BOOT, seed=stats.SEED, ci=stats.CI, within=WITHIN_HR):
    """
    Summary across fires: median and IQR of the fire medians with a bootstrap interval
    over fires, and median and IQR of each share.

    Parameters
    ----------
    fires : pandas.DataFrame
        fire_stats output.

    Returns
    -------
    dict
    """
    out = dict(n_fires=len(fires), n_cells=int(fires['n_cells'].sum()) if len(fires) else 0)
    if fires.empty:
        return out
    med = fires['delta_median_hr']
    lo, hi = stats.median_interval(med, stats.resample_rows(len(fires), n_boot, seed), ci)
    out.update(delta_median_hr=float(med.median()), delta_q25_hr=float(med.quantile(0.25)),
               delta_q75_hr=float(med.quantile(0.75)), delta_median_lo=lo,
               delta_median_hi=hi)
    for b in within:
        s = fires[f'share_within_{int(b)}h']
        out.update({f'share_within_{int(b)}h_median': float(s.median()),
                    f'share_within_{int(b)}h_q25': float(s.quantile(0.25)),
                    f'share_within_{int(b)}h_q75': float(s.quantile(0.75))})
    return out


def share_within_curve(cells, hours):
    """
    Per fire the share of its cells with |ΔTOA| <= x for every x; median and IQR over
    fires.

    Parameters
    ----------
    cells : pandas.DataFrame
        Cell table (nirops_id, delta_toa_hr).
    hours : array-like
        Bounds x in hours.

    Returns
    -------
    pandas.DataFrame
        hours, median, q25, q75, n_fires.
    """
    d = cells.dropna(subset=['delta_toa_hr'])
    absd = d['delta_toa_hr'].abs().to_numpy()
    codes, uniq = pd.factorize(d['nirops_id'].to_numpy())
    rows = []
    for x in hours:
        share = pd.Series(absd <= x).groupby(codes).mean()
        rows.append({'hours': float(x), 'median': share.median(),
                     'q25': share.quantile(0.25), 'q75': share.quantile(0.75),
                     'n_fires': len(uniq)})
    return pd.DataFrame(rows)
