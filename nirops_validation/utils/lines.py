"""
Fire lines of the compared product against NIROPS infrared heat.

Each heat stamp (heat.stamp_table) with a matched fire (matching.match_heat) is paired
with a perimeter of that fire by two rules: the window rule (pairing.pair_window,
earliest stamp per window) and the nearest perimeter. Stamps of one fire and flight
time are merged into one mapping.

Per mapping, in a local equal-area projection centred on the fire's final perimeter,
the heat polygons are merged and buffered by `near_m`, and the share of a line's length
inside that zone is measured. Lines: each line type of the product at the paired
perimeter time, `rest` (the perimeter's outer line outside all fire lines) and
`rest_<type>` (the outer line outside that line type alone). Fire lines are taken to lie
on the perimeter's outer line, within `on_perimeter_m`. Intense heat alone is scored the
same way (zone `intense`).

Precision of a line type: the share of its length near heat. Recall: the share of the
perimeter's outer line near heat that lies on the line. Chance levels are those of a
line drawn at random on the perimeter: precision is the share of the whole outer line
near heat, recall the line's length over the outer line's length.
"""
import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from utils.common import local_laea, perimeter_line
from utils.heat import INTENSE
from utils.pairing import PAIRING_CONFIG, nearest_time, pair_window

NEAR_M = 375.0              # one VIIRS pixel at nadir
ON_PERIMETER_M = 1.0
INTENSE_MIN_DIFF = 0.10
RULES = ('window', 'nearest')
ZONES = ('heat', 'intense')
RESERVED = ('rest', 'perimeter')


def pair_stamps(stamps, perims, config=PAIRING_CONFIG):
    """
    Perimeter time of each matched stamp by the window rule and the nearest rule.

    Parameters
    ----------
    stamps : pandas.DataFrame
        heat.stamp_table rows with fire_id (matching.match_heat) and flight_utc.
    perims : pandas.DataFrame
        Perimeters of the product (fire_id, time_utc).
    config : dict
        PAIRING_CONFIG (window_hr, one_flight_per_perimeter).

    Returns
    -------
    pandas.DataFrame
        Index of `stamps`; step_window (NaT outside every window, or not the earliest
        stamp of its window) and step_nearest.
    """
    out = pd.DataFrame({'step_window': pd.Series(pd.NaT, index=stamps.index, dtype='datetime64[ns, UTC]'),
                        'step_nearest': pd.Series(pd.NaT, index=stamps.index, dtype='datetime64[ns, UTC]')})
    for fid, st in stamps[stamps['fire_id'].notna()].groupby('fire_id'):
        times = perims.loc[perims['fire_id'] == fid, 'time_utc']
        if times.empty:
            continue
        for i, t in st['flight_utc'].dropna().items():
            out.loc[i, 'step_nearest'] = nearest_time(t, list(times))
        for p in pair_window(st['flight_utc'].dropna(), times, config).itertuples(index=False):
            out.loc[p.nirops_row, 'step_window'] = p.perim_utc
    return out


def mapping_table(stamps, heat):
    """
    One row per mapping (fire and flight), with its heat zones.

    Parameters
    ----------
    stamps : pandas.DataFrame
        Stamps with fire_id, flight_utc, step_window and step_nearest.
    heat : geopandas.GeoDataFrame
        heat.read_heat output (irwin_id, stamp, FeatureCategory, geometry).

    Returns
    -------
    pandas.DataFrame
        fire_id, flight_utc, incidents, step_window, step_nearest, heat (union of all
        heat polygons) and intense (union of the intense ones, None if none), EPSG:4326.
    """
    kept = stamps[stamps['fire_id'].notna()]
    rows = []
    for (fid, flight), g in kept.groupby(['fire_id', 'flight_utc'], sort=True):
        keys = set(zip(g['irwin_id'], pd.to_datetime(g['stamp'], utc=True)))
        sel = heat[[k in keys for k in zip(heat['irwin_id'], heat['stamp'])]]
        intense = sel[sel['FeatureCategory'] == INTENSE]
        rows.append({'fire_id': fid, 'flight_utc': flight,
                     'incidents': '/'.join(sorted(set(g['name']))),
                     'step_window': g['step_window'].iloc[0],
                     'step_nearest': g['step_nearest'].iloc[0],
                     'heat': shapely.union_all(sel.geometry.to_numpy()),
                     'intense': (shapely.union_all(intense.geometry.to_numpy())
                                 if len(intense) else None)})
    return pd.DataFrame(rows)


def check_line_types(types):
    """Refuse line type names that collide with the baseline columns."""
    bad = [t for t in types if t in RESERVED or str(t).startswith('rest_')]
    if bad:
        raise ValueError(f'line types {bad} collide with the baseline names {RESERVED}; '
                         f'rename them')


def step_lines(lines_step, types, crs):
    """
    The lines of one perimeter time, merged per line type, in `crs`.

    Parameters
    ----------
    lines_step : geopandas.GeoDataFrame
        Line rows of one fire and time (line_type, geometry).
    types : sequence of str
        All line types of the product.
    crs : str

    Returns
    -------
    dict
        Line type to shapely geometry (empty if the type has no line at this time).
    """
    out = {}
    for t in types:
        rows = lines_step[lines_step['line_type'] == t]
        out[t] = (shapely.union_all(rows.to_crs(crs).geometry.to_numpy()) if len(rows)
                  else shapely.MultiLineString())
    return out


def line_lengths(boundary, lines, zone, on_perimeter_m=ON_PERIMETER_M):
    """
    Length and length inside the zone of each line type and of the baselines.

    Parameters
    ----------
    boundary : shapely.Geometry
        Outer line of the perimeter (common.perimeter_line).
    lines : dict
        step_lines output.
    zone : shapely.Geometry or None
        Heat polygons buffered by NEAR_M; None gives zero inside lengths.
    on_perimeter_m : float
        Distance within which a fire line counts as lying on the outer line.

    Returns
    -------
    dict
        <name>_km and <name>_near_km for every line type, rest, rest_<type> and
        perimeter (the whole outer line).
    """
    present = [g for g in lines.values() if not g.is_empty]
    geoms = dict(lines)
    geoms['rest'] = (boundary.difference(shapely.union_all(present).buffer(on_perimeter_m))
                     if present else boundary)
    for t, g in lines.items():
        geoms[f'rest_{t}'] = (boundary.difference(g.buffer(on_perimeter_m))
                              if not g.is_empty else boundary)
    geoms['perimeter'] = boundary
    out = {}
    for name, g in geoms.items():
        out[f'{name}_km'] = g.length / 1000
        out[f'{name}_near_km'] = (g.intersection(zone).length / 1000
                                  if zone is not None and not g.is_empty else 0.0)
    return out


def mapping_lengths(maps, fires, perims, lines, near_m=NEAR_M,
                    on_perimeter_m=ON_PERIMETER_M):
    """
    Line lengths per mapping, rule and zone.

    Parameters
    ----------
    maps : pandas.DataFrame
        mapping_table output.
    fires : geopandas.GeoDataFrame
        common.fire_extents output (final perimeters, for the local projection).
    perims : geopandas.GeoDataFrame
        Perimeters of the product (fire_id, time_utc, geometry).
    lines : geopandas.GeoDataFrame
        Fire lines of the product (fire_id, time_utc, line_type, geometry).
    near_m, on_perimeter_m : float

    Returns
    -------
    pandas.DataFrame
        fire_id, flight_utc, incidents, rule, step, zone and the line_lengths columns.
    """
    types = sorted(lines['line_type'].unique())
    check_line_types(types)
    final_4326 = fires.set_index('fire_id').geometry.to_crs(4326)
    rows = []
    for m in maps.itertuples(index=False):
        crs = local_laea(final_4326.loc[m.fire_id])
        p = perims[perims['fire_id'] == m.fire_id]
        ln = lines[lines['fire_id'] == m.fire_id]
        zones = {z: (gpd.GeoSeries([getattr(m, z)], crs=4326).to_crs(crs).iloc[0].buffer(near_m)
                     if getattr(m, z) is not None else None) for z in ZONES}
        for rule in RULES:
            step = getattr(m, f'step_{rule}')
            if pd.isna(step):
                continue
            geom = p.loc[p['time_utc'] == step]
            if geom.empty:
                continue
            boundary = perimeter_line(geom.to_crs(crs).geometry.iloc[0])
            sl = step_lines(ln[ln['time_utc'] == step], types, crs)
            for z in ZONES:
                rows.append({'fire_id': m.fire_id, 'flight_utc': m.flight_utc,
                             'incidents': m.incidents, 'rule': rule, 'step': step,
                             'zone': z, **line_lengths(boundary, sl, zones[z],
                                                       on_perimeter_m)})
    return pd.DataFrame(rows)


def line_types_of(lengths):
    """Fire line types in a mapping_lengths table."""
    base = {'rest', 'perimeter'}
    return [c[:-3] for c in lengths.columns
            if c.endswith('_km') and not c.endswith('_near_km')
            and c[:-3] not in base and not c.startswith('rest_')]


def summarize(lengths):
    """
    Share of each line near heat: pooled over mappings, and per fire (median, range).

    Parameters
    ----------
    lengths : pandas.DataFrame
        mapping_lengths output.

    Returns
    -------
    pandas.DataFrame
        rule, zone, line_type, n_mappings, n_fires, length_km, pooled_share,
        fire_median, fire_min, fire_max.
    """
    types = line_types_of(lengths)
    names = types + ['rest'] + [f'rest_{t}' for t in types] + ['perimeter']
    rows = []
    for (rule, zone), g in lengths.groupby(['rule', 'zone'], sort=True):
        per = g.groupby('fire_id').sum(numeric_only=True)
        for t in names:
            tot, near = g[f'{t}_km'].sum(), g[f'{t}_near_km'].sum()
            pf = per[f'{t}_near_km'] / per[f'{t}_km'].where(per[f'{t}_km'] > 0)
            rows.append({'rule': rule, 'zone': zone, 'line_type': t, 'n_mappings': len(g),
                         'n_fires': g['fire_id'].nunique(), 'length_km': tot,
                         'pooled_share': near / tot if tot > 0 else np.nan,
                         'fire_median': pf.median(), 'fire_min': pf.min(),
                         'fire_max': pf.max()})
    return pd.DataFrame(rows)


def intense_test(summary, types, min_diff=INTENSE_MIN_DIFF):
    """
    Whether intense heat alone changes the result, per rule: a pooled share that
    differs by at least `min_diff`, or another order of the line types.

    Parameters
    ----------
    summary : pandas.DataFrame
        summarize output.
    types : list of str
        Fire line types.

    Returns
    -------
    pandas.DataFrame
        rule, max_abs_diff, order_heat, order_intense, differs.
    """
    rows = []
    for rule, g in summary.groupby('rule', sort=True):
        p = g.pivot(index='line_type', columns='zone', values='pooled_share')
        p = p.reindex(list(types) + ['rest'])
        diff = (p['intense'] - p['heat']).abs().max()
        order_h = list(p['heat'].sort_values(ascending=False).index)
        order_i = list(p['intense'].sort_values(ascending=False).index)
        rows.append({'rule': rule, 'max_abs_diff': diff, 'order_heat': ' > '.join(order_h),
                     'order_intense': ' > '.join(order_i),
                     'differs': bool(diff >= min_diff or order_h != order_i)})
    return pd.DataFrame(rows)


def _pr(near, length, rest_near):
    """Precision and recall from summed lengths (Series or floats)."""
    with np.errstate(divide='ignore', invalid='ignore'):
        precision = near / length
        recall = near / (near + rest_near)
    return precision, recall


def precision_recall(lengths):
    """
    Precision and recall of each line type against the outer line near heat.

    Parameters
    ----------
    lengths : pandas.DataFrame
        mapping_lengths output (zone 'heat' is used).

    Returns
    -------
    pandas.DataFrame
        rule, line_type, measure, pooled, fire_median, fire_q25, fire_q75, fire_min,
        fire_max.
    """
    m = lengths[lengths['zone'] == 'heat']
    rows = []
    for rule, g in m.groupby('rule', sort=True):
        per = g.groupby('fire_id').sum(numeric_only=True)
        for t in line_types_of(lengths):
            pooled = _pr(g[f'{t}_near_km'].sum(), g[f'{t}_km'].sum(),
                         g[f'rest_{t}_near_km'].sum())
            per_fire = _pr(per[f'{t}_near_km'], per[f'{t}_km'].where(per[f'{t}_km'] > 0),
                           per[f'rest_{t}_near_km'])
            for k, meas in enumerate(('precision', 'recall')):
                v = per_fire[k].replace([np.inf, -np.inf], np.nan)
                rows.append({'rule': rule, 'line_type': t, 'measure': meas,
                             'pooled': float(pooled[k]), 'fire_median': v.median(),
                             'fire_q25': v.quantile(0.25), 'fire_q75': v.quantile(0.75),
                             'fire_min': v.min(), 'fire_max': v.max()})
    return pd.DataFrame(rows)


def per_fire_values(lengths):
    """
    Precision and recall of each line type per fire.

    Returns
    -------
    pandas.DataFrame
        rule, line_type, measure, fire_id, value (NaN rows dropped).
    """
    m = lengths[lengths['zone'] == 'heat']
    rows = []
    for rule, g in m.groupby('rule', sort=True):
        per = g.groupby('fire_id').sum(numeric_only=True)
        for t in line_types_of(lengths):
            vals = _pr(per[f'{t}_near_km'], per[f'{t}_km'].where(per[f'{t}_km'] > 0),
                       per[f'rest_{t}_near_km'])
            for meas, val in zip(('precision', 'recall'), vals):
                for fid, v in val.replace([np.inf, -np.inf], np.nan).dropna().items():
                    rows.append({'rule': rule, 'line_type': t, 'measure': meas,
                                 'fire_id': fid, 'value': v})
    return pd.DataFrame(rows)


def chance_levels(lengths):
    """
    Precision and recall of a line drawn at random on the perimeter.

    Returns
    -------
    pandas.DataFrame
        rule, line_type, precision, recall.
    """
    m = lengths[lengths['zone'] == 'heat']
    rows = []
    for rule, g in m.groupby('rule', sort=True):
        total = g['perimeter_km'].sum()
        near = g['perimeter_near_km'].sum()
        for t in line_types_of(lengths):
            rows.append({'rule': rule, 'line_type': t, 'precision': near / total,
                         'recall': g[f'{t}_km'].sum() / total})
    return pd.DataFrame(rows)
