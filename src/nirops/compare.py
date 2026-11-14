"""
Comparison of one fire's cube with a reference, step by step: each FEDS step with an observed fire area is paired with
the reference observation closest to it in time (delta_hr = observation time - FEDS step time), and agreement is
measured when that observation is at most max_delta_hr away. Within a time window of w hours, the compared steps are
those with |delta_hr| <= w.

Fire area against NIROPS perimeters, between the NIROPS polygon and the outline of the cube's burned 300 m pixels:
- iou: intersection over union;
- feds_in_nirops: share of the FEDS area inside the NIROPS perimeter (low: FEDS maps area NIROPS does not);
- nirops_in_feds: share of the NIROPS area inside the FEDS area (low: FEDS misses burned area);
- area_ratio: FEDS area / NIROPS area.

Active fireline against NIFC heat polygons buffered by near_m:
- precision: share of the cube's fire line pixels near heat;
- recall: share of the fire's edge near heat that is fire line;
- precision_chance: share of the fire's whole edge near heat, i.e. the precision of fire line pixels placed at random on
  the edge. Precision above it means the fire line is placed where the heat is.
The edge is the outer boundary of the burned pixels plus the fire line pixels.
"""
import numpy as np
import pandas as pd
import rasterio.features
from scipy import ndimage

from nirops.sources import mask_to_geometry

AREA_METRICS = ['iou', 'feds_in_nirops', 'nirops_in_feds', 'area_ratio']
FIRELINE_METRICS = ['precision', 'recall', 'precision_chance']


def closest(step, times):
    """
    Observation closest in time to a FEDS step.

    Args:
        step (pandas.Timestamp): FEDS step time.
        times (pandas.Series): Observation times (tz-aware UTC), with a RangeIndex.

    Returns:
        tuple: (index of the closest observation, its offset from the step in hours)
    """
    delta = (times - step).dt.total_seconds() / 3600.0
    i = delta.abs().idxmin()
    return i, float(delta[i])


def area_agreement(feds, ref):
    """Agreement of a FEDS fire area polygon with a NIROPS perimeter (module docstring)."""
    inter = feds.intersection(ref).area
    return {'iou': inter / (feds.area + ref.area - inter) if feds.area + ref.area > 0 else np.nan,
            'feds_in_nirops': inter / feds.area if feds.area > 0 else np.nan,
            'nirops_in_feds': inter / ref.area if ref.area > 0 else np.nan,
            'area_ratio': feds.area / ref.area if ref.area > 0 else np.nan}


def area_rows(cube, nirops, time_col, max_delta_hr):
    """
    One row per FEDS step of the cube with an observed fire area, against the closest NIROPS perimeter.

    Args:
        cube (sources.Cube): The fire's cube.
        nirops (GeoDataFrame): Cleaned perimeters of the fire's NIROPS incident.
        time_col (str): Time column of `nirops`.
        max_delta_hr (float): Agreement is measured when the closest perimeter is at most this many hours away.

    Returns:
        list: dicts feds_time_utc, feds_area_km2, nirops_time_utc, delta_hr, nirops_area_km2 and, for steps within
        max_delta_hr, AREA_METRICS.
    """
    nir = nirops.to_crs(cube.crs).reset_index(drop=True)
    burned = cube.read_masks(cube.farea_path)
    px_km2 = cube.pixel_size ** 2 / 1e6
    rows = []
    for band, t in zip(cube.steps['band'], cube.steps['time_utc']):
        if band not in burned:
            continue  # no FEDS observation at this step
        i, delta = closest(t, nir[time_col])
        ref = nir.geometry[i]
        row = {'feds_time_utc': t, 'feds_area_km2': burned[band].sum() * px_km2, 'nirops_time_utc': nir[time_col][i],
               'delta_hr': delta, 'nirops_area_km2': ref.area / 1e6}
        if abs(delta) <= max_delta_hr:
            row.update(area_agreement(mask_to_geometry(burned[band], cube.transform), ref))
        rows.append(row)
    return rows


def exterior_ring(burned):
    """
    Burned pixels on the outer edge of the fire area: holes are filled first, so their edges do not count, and the
    raster border is not an edge (border_value=1).

    Args:
        burned (np.ndarray): Burned pixels.

    Returns:
        np.ndarray: Boolean mask of the edge pixels (burned pixels with an unburned 4-neighbour outside the fire).
    """
    filled = ndimage.binary_fill_holes(burned)
    return filled & ~ndimage.binary_erosion(filled, border_value=1)


def fireline_agreement(burned, fline, zone):
    """
    Precision, recall and chance precision of a fire line mask against a near-heat mask (module docstring).

    Args:
        burned, fline, zone (np.ndarray): Burned, fire line and near-heat pixels on the same grid.

    Returns:
        dict: FIRELINE_METRICS (NaN when undefined).
    """
    edge = exterior_ring(burned) | fline
    line_near, edge_near = int((fline & zone).sum()), int((edge & zone).sum())
    return {'precision': line_near / fline.sum() if fline.any() else np.nan,
            'recall': line_near / edge_near if edge_near else np.nan,
            'precision_chance': edge_near / edge.sum() if edge.any() else np.nan}


def zone_mask(heat, cube, near_m):
    """Cube pixels whose centre lies within near_m of the heat polygons (pixel centres add no extra tolerance)."""
    return rasterio.features.rasterize([(heat.buffer(near_m), 1)], out_shape=cube.shape, transform=cube.transform,
                                       fill=0, all_touched=False, dtype='uint8').astype(bool)


def fireline_rows(cube, flights, near_m, max_delta_hr):
    """
    One row per FEDS step of the cube with an observed fire area, against the closest heat flight.

    Args:
        cube (sources.Cube): The fire's cube (with a fline.tif).
        flights (GeoDataFrame): The fire's heat observations, one per flight: flight_utc, geometry (union of the heat
            polygons).
        near_m (float): Buffer of the heat polygons (m).
        max_delta_hr (float): Agreement is measured when the closest flight is at most this many hours away.

    Returns:
        list: dicts feds_time_utc, feds_fireline_km, heat_time_utc, delta_hr, heat_area_km2 and, for steps within
        max_delta_hr, FIRELINE_METRICS.
    """
    fl = flights.to_crs(cube.crs).reset_index(drop=True)
    burned = cube.read_masks(cube.farea_path)
    lines = cube.read_masks(cube.fline_path)   # an entirely missing band: no fire line at that step
    no_line = np.zeros(cube.shape, dtype=bool)
    rows = []
    for band, t in zip(cube.steps['band'], cube.steps['time_utc']):
        if band not in burned:
            continue
        line = lines.get(band, no_line)
        i, delta = closest(t, fl['flight_utc'])
        heat = fl.geometry[i]
        row = {'feds_time_utc': t, 'feds_fireline_km': line.sum() * cube.pixel_size / 1000.0,
               'heat_time_utc': fl['flight_utc'][i], 'delta_hr': delta, 'heat_area_km2': heat.area / 1e6}
        if abs(delta) <= max_delta_hr:
            row.update(fireline_agreement(burned[band], line, zone_mask(heat, cube, near_m)))
        rows.append(row)
    return rows


def fire_table(steps, id_columns, metrics, max_delta_hr):
    """
    Per fire: number of FEDS steps, number of compared steps, and the median of each metric over the compared steps.

    Args:
        steps (DataFrame): Step rows of all fires.
        id_columns (list): Per-fire columns kept from the step rows (e.g. fire_name).
        metrics (list): Metric columns.
        max_delta_hr (float): Compared steps are those with |delta_hr| <= max_delta_hr; metrics of the other steps are
            ignored.

    Returns:
        DataFrame
    """
    compared = steps['delta_hr'].abs() <= max_delta_hr
    g = steps.assign(compared=compared, **{m: steps[m].where(compared) for m in metrics}).groupby('fire_id', sort=True)
    out = g[id_columns].first()
    out['n_feds_steps'] = g.size()
    out['n_compared_steps'] = g['compared'].sum()
    return pd.concat([out, g[metrics].median().add_suffix('_median')], axis=1).reset_index()


def summary_table(steps, metrics, windows_hr, counts):
    """
    Overall numbers, one column per time window: counts, then for each metric the median over all compared steps and
    over the fires' medians.

    Args:
        steps (DataFrame): Step rows of all fires, with the metrics filled at least up to the widest window.
        metrics (list): Metric columns.
        windows_hr (iterable): Time windows w (hours); the compared steps of a window are those with |delta_hr| <= w.
        counts (dict): Counts listed first (e.g. matched fires), the same in every window.

    Returns:
        DataFrame: measure, within_<w>h for each window (counts as integers, medians rounded to 4 decimals).
    """
    table = {'measure': list(counts) + [
        'fires with a compared step', 'FEDS steps', 'compared steps (closest observation within the window)',
        'median |delta_hr| of compared steps'] + [
        f'{m}: {over}' for m in metrics
        for over in ('median over compared steps', 'median over fires (of the per-fire medians)')]}
    for w in windows_hr:
        compared = steps[steps['delta_hr'].abs() <= w]
        fire_medians = compared.groupby('fire_id')[metrics].median()
        values = list(counts.values()) + [compared['fire_id'].nunique(), len(steps), len(compared),
                                          round(compared['delta_hr'].abs().median(), 4)]
        for m in metrics:
            values += [round(compared[m].median(), 4), round(fire_medians[m].median(), 4)]
        table[f'within_{w:g}h'] = values
    return pd.DataFrame(table, dtype=object)
