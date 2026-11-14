"""
Perimeters of the compared product against NIROPS flights.

Each kept NIROPS fire (matching.match_fires) has its flights paired with the
perimeters of its matched fire (pairing.pair_window). Per pair: the IoU, the areas and
their intersection. The ratio of a flight's IoU to the fire's final IoU (the match
IoU) shows how much of the final agreement holds at the flight; the growth stage is the
NIROPS area at the flight over the final NIROPS area.

Scores: per fire the median IoU over its flights; across fires the median and IQR of
these medians, with a bootstrap interval over fires; the IoU over flights weighted by
the NIROPS area, with a bootstrap interval that resamples whole fires; commission error,
omission error and relative bias pooled over flights; the ratio as median per fire, then
median, IQR and bootstrap interval over fires.
"""
import numpy as np
import pandas as pd

from utils import stats
from utils.matching import nirops_references
from utils.nirops import NIROPS_DT_COL, NIROPS_ID_COL
from utils.pairing import PAIRING_CONFIG, drop_last_perimeter, pair_window

STAGE_BINS = [0, 0.25, 0.5, 0.75, 0.9, 1.0]


def flight_pairs(nirops, matches, perims, config=PAIRING_CONFIG):
    """
    IoU of every flight paired with a perimeter.

    Parameters
    ----------
    nirops : geopandas.GeoDataFrame
        Cleaned NIROPS perimeters (equal-area CRS).
    matches : pandas.DataFrame
        Kept rows of matching.match_fires (nirops_id, fire_id).
    perims : geopandas.GeoDataFrame
        Perimeters of the product (fire_id, time_utc, geometry), same CRS.
    config : dict
        PAIRING_CONFIG.

    Returns
    -------
    pandas.DataFrame
        nirops_id, fire_id, nirops_row, perim_utc, flight_utc, offset_hr,
        nirops_km2, model_km2, inter_km2, iou.
    """
    nir, per = nirops, perims
    if config['exclude_last']:
        last = pd.to_datetime(nir[NIROPS_DT_COL]).groupby(nir[NIROPS_ID_COL]).idxmax()
        nir = nir.drop(index=last.values)
        per = drop_last_perimeter(per)
    rows = []
    for m in matches.itertuples(index=False):
        nf = nir[nir[NIROPS_ID_COL] == m.nirops_id]
        pf = per[per['fire_id'] == m.fire_id]
        if nf.empty or pf.empty:
            continue
        for p in pair_window(nf[NIROPS_DT_COL], pf['time_utc'], config).itertuples(index=False):
            g_n, g_p = nf.geometry.loc[p.nirops_row], pf.geometry.loc[p.perim_row]
            empty = g_p is None or g_p.is_empty
            inter = 0.0 if empty else g_n.intersection(g_p).area
            union = g_n.area if empty else g_n.union(g_p).area
            rows.append({'nirops_id': m.nirops_id, 'fire_id': m.fire_id,
                         'nirops_row': p.nirops_row, 'perim_utc': p.perim_utc,
                         'flight_utc': p.flight_utc, 'offset_hr': p.offset_hr,
                         'nirops_km2': g_n.area / 1e6,
                         'model_km2': 0.0 if empty else g_p.area / 1e6,
                         'inter_km2': inter / 1e6,
                         'iou': inter / union if union > 0 else 0.0})
    return pd.DataFrame(rows)


def add_ratio(pairs, matches, nirops):
    """
    Flight IoU over the fire's final IoU, and the growth stage of the flight.

    Parameters
    ----------
    pairs : pandas.DataFrame
        flight_pairs output.
    matches : pandas.DataFrame
        matching.match_fires output (nirops_id, match_iou).
    nirops : geopandas.GeoDataFrame
        All cleaned NIROPS perimeters (for the final NIROPS area).

    Returns
    -------
    pandas.DataFrame
        pairs with final_iou, nirops_final_km2, growth_stage and iou_ratio.
    """
    ref = nirops_references(nirops).set_index('nirops_id')['ref_km2']
    out = pairs.copy()
    out['final_iou'] = out['nirops_id'].map(matches.set_index('nirops_id')['match_iou'])
    out['nirops_final_km2'] = out['nirops_id'].map(ref)
    out['growth_stage'] = out['nirops_km2'] / out['nirops_final_km2']
    out['iou_ratio'] = out['iou'] / out['final_iou']
    return out


def fire_table(pairs):
    """
    Per NIROPS fire: number of flights, median IoU and median ratio over its flights.

    Parameters
    ----------
    pairs : pandas.DataFrame
        add_ratio output.

    Returns
    -------
    pandas.DataFrame
        Index nirops_id; fire_id, n_flights, iou_median, ratio_median.
    """
    g = pairs.groupby('nirops_id')
    return pd.DataFrame({'fire_id': g['fire_id'].first(), 'n_flights': g.size(),
                         'iou_median': g['iou'].median(),
                         'ratio_median': g['iou_ratio'].median()})


def scores(pairs, n_nirops_fires, n_kept, n_boot=stats.N_BOOT, seed=stats.SEED,
           ci=stats.CI):
    """
    Scores of the paired perimeters (module docstring).

    Parameters
    ----------
    pairs : pandas.DataFrame
        add_ratio output.
    n_nirops_fires : int
        NIROPS fires before matching.
    n_kept : int
        NIROPS fires kept by the matching; those with a paired flight are a subset
        (n_fires).

    Returns
    -------
    dict
    """
    out = dict(n_nirops_fires=n_nirops_fires, n_kept=n_kept,
               match_rate=n_kept / n_nirops_fires if n_nirops_fires else np.nan,
               n_fires=int(pairs['nirops_id'].nunique()) if len(pairs) else 0,
               n_flights=len(pairs))
    if pairs.empty:
        return out
    fires = fire_table(pairs)
    f_picks = stats.resample_rows(len(fires), n_boot, seed)
    med = fires['iou_median']
    lo, hi = stats.median_interval(med, f_picks, ci)
    out.update(fire_iou_median=float(med.median()), fire_iou_q25=float(med.quantile(0.25)),
               fire_iou_q75=float(med.quantile(0.75)), fire_iou_median_lo=lo,
               fire_iou_median_hi=hi)
    picks = stats.resample_rows(len(pairs), n_boot, seed, groups=pairs['nirops_id'].to_numpy())
    area = pairs['nirops_km2'].to_numpy(dtype=float)
    iou = pairs['iou'].to_numpy(dtype=float)
    lo, hi = stats.weighted_mean_interval(iou, area, picks, ci)
    model = pairs['model_km2'].to_numpy(dtype=float)
    inter = pairs['inter_km2'].to_numpy(dtype=float)
    out.update(flight_iou_area=float((iou * area).sum() / area.sum()),
               flight_iou_area_lo=lo, flight_iou_area_hi=hi,
               commission_area=float((model - inter).sum() / model.sum()),
               omission_area=float((area - inter).sum() / area.sum()),
               rel_bias_area=float((model.sum() - area.sum()) / area.sum()))
    r = fires['ratio_median']
    lo, hi = stats.median_interval(r, f_picks, ci)
    out.update(ratio_median=float(r.median()), ratio_q25=float(r.quantile(0.25)),
               ratio_q75=float(r.quantile(0.75)), ratio_median_lo=lo, ratio_median_hi=hi)
    return out


def ratio_classes(pairs, bins=STAGE_BINS):
    """
    Ratio of flight IoU to final IoU per growth stage class: flights, median and IQR.

    Parameters
    ----------
    pairs : pandas.DataFrame
        add_ratio output.

    Returns
    -------
    pandas.DataFrame
        stage_lo, stage_hi, n_flights, median, q25, q75 per class.
    """
    stage = pairs['growth_stage'].clip(upper=1.0)
    cls = pd.cut(stage, bins, include_lowest=True)
    g = pairs['iou_ratio'].groupby(cls, observed=False)
    out = pd.DataFrame({'n_flights': g.size(), 'median': g.median(),
                        'q25': g.quantile(0.25), 'q75': g.quantile(0.75)})
    out.insert(0, 'stage_hi', [b.right for b in out.index])
    out.insert(0, 'stage_lo', [max(b.left, 0.0) for b in out.index])
    return out.reset_index(drop=True)
