"""
Matching of NIROPS fires and heat mappings to the fires of the compared product.

NIROPS fires: each NIROPS fire is a reference with its last perimeter as geometry and
its first flight as start. Fires of the product overlapping it in space, within a time
window around that start and above a sliver share, are its candidates; the candidate
with the highest IoU is its match, kept when that IoU reaches `iou_min`.

Heat mappings: each mapping goes to the fire burning at the flight time (start <=
flight <= end) whose final perimeter holds the largest share of the mapping's heat
area, kept when that share is at least `min_share`.
"""
import warnings

import geopandas as gpd
import pandas as pd

from utils.nirops import NIROPS_DT_COL, NIROPS_ID_COL

MATCH_CONFIG = dict(
    before_days=10,      # fire start <= NIROPS first flight + before_days
    after_days=2,        # fire end >= NIROPS first flight - after_days
    min_intersect_frac=0.01,   # overlap of at least 1 % of the NIROPS area
    iou_min=0.7,
)
MIN_HEAT_SHARE = 0.5


def nirops_references(nirops):
    """
    One reference row per NIROPS fire.

    Parameters
    ----------
    nirops : geopandas.GeoDataFrame
        Cleaned NIROPS perimeters (equal-area CRS).

    Returns
    -------
    geopandas.GeoDataFrame
        nirops_id, start_utc (first flight), ref_km2 and geometry (last perimeter).
    """
    n = nirops.sort_values([NIROPS_ID_COL, NIROPS_DT_COL], kind='stable')
    g = n.groupby(NIROPS_ID_COL)
    ref = g.last()[['geometry']].reset_index().rename(columns={NIROPS_ID_COL: 'nirops_id'})
    ref['start_utc'] = ref['nirops_id'].map(g[NIROPS_DT_COL].min())
    ref = gpd.GeoDataFrame(ref, geometry='geometry', crs=nirops.crs)
    ref['ref_km2'] = ref.geometry.area / 1e6
    return ref


def _best_fire(cands, ref_geom, ref_km2, ref_start):
    """
    Candidate with the highest IoU; ties go to the start closest to the reference,
    then to the lowest fire ID.

    Returns
    -------
    tuple
        (iou, fire_id, fire_km2, inter_km2)
    """
    rows = []
    for _, r in cands.iterrows():
        inter = ref_geom.intersection(r.geometry).area / 1e6
        area = r.geometry.area / 1e6
        union = ref_km2 + area - inter
        iou = inter / union if union > 0 else 0.0
        offset = abs((r['start_utc'] - ref_start).total_seconds())
        rows.append((iou, offset, r['fire_id'], area, inter))
    iou, _, fid, area, inter = min(rows, key=lambda c: (-round(c[0], 12), c[1], c[2]))
    return iou, fid, area, inter


def match_fires(nirops, fires, config=MATCH_CONFIG):
    """
    Fire of the product matched to each NIROPS fire.

    Parameters
    ----------
    nirops : geopandas.GeoDataFrame
        Cleaned NIROPS perimeters.
    fires : geopandas.GeoDataFrame
        common.fire_extents output (fire_id, start_utc, end_utc, final perimeter), same
        CRS as `nirops`.
    config : dict
        MATCH_CONFIG.

    Returns
    -------
    pandas.DataFrame
        One row per NIROPS fire with a candidate: nirops_id, fire_id, match_iou,
        n_candidates, kept (match_iou >= iou_min).
    """
    ref = nirops_references(nirops)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        inter = gpd.overlay(fires[['fire_id', 'start_utc', 'end_utc', 'geometry']],
                            ref[['nirops_id', 'start_utc', 'ref_km2', 'geometry']],
                            how='intersection', keep_geom_type=False)
    cols = ['nirops_id', 'fire_id', 'match_iou', 'n_candidates', 'kept']
    if inter.empty:
        return pd.DataFrame(columns=cols)
    ref_start = inter['start_utc_2']
    ok = ((inter['start_utc_1'] <= ref_start + pd.Timedelta(days=config['before_days']))
          & (inter['end_utc'] >= ref_start - pd.Timedelta(days=config['after_days']))
          & (inter.geometry.area / 1e6 >= config['min_intersect_frac'] * inter['ref_km2']))
    inter = inter[ok]
    ref_idx = ref.set_index('nirops_id')
    fire_idx = fires.set_index('fire_id')
    rows = []
    for nid, g in inter.groupby('nirops_id'):
        cand = fire_idx.loc[sorted(set(g['fire_id']))].reset_index()
        iou, fid, _, _ = _best_fire(cand, ref_idx.geometry.loc[nid],
                                    ref_idx.at[nid, 'ref_km2'], ref_idx.at[nid, 'start_utc'])
        rows.append({'nirops_id': nid, 'fire_id': fid, 'match_iou': iou,
                     'n_candidates': len(cand), 'kept': iou >= config['iou_min']})
    return pd.DataFrame(rows, columns=cols)


def match_heat(mappings, fires, min_share=MIN_HEAT_SHARE):
    """
    Fire of each heat mapping.

    Parameters
    ----------
    mappings : geopandas.GeoDataFrame
        heat.stamp_table rows (flight_utc, geometry), equal-area CRS.
    fires : geopandas.GeoDataFrame
        common.fire_extents output, same CRS.
    min_share : float
        Smallest share of the mapping's heat area inside the fire's final perimeter.

    Returns
    -------
    pandas.DataFrame
        Index of `mappings`; fire_id (None if no fire is kept), heat_share (of the
        best burning fire, 0 if none).
    """
    sidx = fires.sindex
    rows = {}
    for i, r in mappings.iterrows():
        best, share = None, 0.0
        area = r.geometry.area
        if area > 0 and pd.notna(r['flight_utc']):
            for j in sidx.query(r.geometry, predicate='intersects'):
                if not (fires['start_utc'].iloc[j] <= r['flight_utc']
                        <= fires['end_utc'].iloc[j]):
                    continue
                s = r.geometry.intersection(fires.geometry.iloc[j]).area / area
                if s > share:
                    best, share = fires['fire_id'].iloc[j], s
        rows[i] = {'fire_id': best if share >= min_share else None, 'heat_share': share}
    return pd.DataFrame.from_dict(rows, orient='index')

