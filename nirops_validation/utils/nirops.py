"""
NIROPS perimeters (Magstadt et al.): consistency check, cleaned set and reading.

The consistency check flags a perimeter when more than `tolerance_pct` of its area
lies outside the next perimeter of the same fire, the next perimeter buffered by
`buffer_m` to absorb small mapping offsets. Flagged perimeters are dropped from the
cleaned set, and so are the fires of EXCLUDED_FIRES (removed after a visual check).
"""
import geopandas as gpd
import numpy as np
import pandas as pd

from utils.common import to_crs_valid

NIROPS_ID_COL = 'Incident_C'
NIROPS_DT_COL = 'UTC'
TOLERANCE_PCT = 5.0
BUFFER_M = 150.0
# Fires removed after a visual check of the flagged perimeters.
EXCLUDED_FIRES = ('CA-BEU-004024_River', 'CA-RRU-119353_Snow', 'CA-SNF-001402_Bullfrog',
                  'OR-UPF-000303_DiamondComplex_Ooya', 'NM-LNF-000130_ThreeRivers',
                  'WA-OWF-000454_WindyPass', 'WA-SES-000263_VantageHighway',
                  'WA-SES-000445_MoeCanyon',
                  # same fire as CA-SQF-002622_SQFComplex, mapped twice under separate
                  # incident names; the complex-level record is kept
                  'CA-SQF-002541_Castle')


def consistency_check(gdf, tolerance_pct=TOLERANCE_PCT, buffer_m=BUFFER_M,
                      id_col=NIROPS_ID_COL, time_col='_dt'):
    """
    Share of each perimeter's area outside the next perimeter of its fire.

    Parameters
    ----------
    gdf : geopandas.GeoDataFrame
        NIROPS perimeters in an equal-area CRS (metres), with `id_col` and `time_col`
        (tz-aware UTC).
    tolerance_pct : float
        Share of the area (%) allowed outside the next perimeter.
    buffer_m : float
        Buffer of the next perimeter (metres).

    Returns
    -------
    pandas.DataFrame
        One row per perimeter: id_col, orig_idx (row label in gdf), step, n_steps, dt,
        area_m2, area_outside_m2, pct_outside, flagged. The last perimeter of a fire
        has no next one and is never flagged.
    """
    records = []
    for fid, grp in gdf.groupby(id_col, sort=False):
        grp = grp.sort_values(time_col)
        n = len(grp)
        for i in range(n):
            geom = grp.geometry.iloc[i]
            area = geom.area if geom is not None and not geom.is_empty else np.nan
            out_area, pct = 0.0, 0.0
            if i < n - 1:
                outside = geom.difference(grp.geometry.iloc[i + 1].buffer(buffer_m))
                out_area = outside.area if not outside.is_empty else 0.0
                pct = out_area / geom.area * 100 if geom.area > 0 else 0.0
            records.append({id_col: fid, 'orig_idx': grp.index[i], 'step': i,
                            'n_steps': n, 'dt': grp[time_col].iloc[i], 'area_m2': area,
                            'area_outside_m2': out_area, 'pct_outside': pct,
                            'flagged': pct > tolerance_pct})
    return pd.DataFrame(records)


def clean(gdf, check, excluded=EXCLUDED_FIRES, id_col=NIROPS_ID_COL):
    """
    Cleaned set: without the flagged perimeters and the excluded fires.

    Parameters
    ----------
    gdf : geopandas.GeoDataFrame
        NIROPS perimeters.
    check : pandas.DataFrame
        consistency_check output.
    excluded : sequence of str
        Fire IDs to drop.

    Returns
    -------
    geopandas.GeoDataFrame
    """
    flagged = check.loc[check['flagged'], 'orig_idx']
    out = gdf[~gdf.index.isin(flagged)]
    return out[~out[id_col].isin(list(excluded))]


def read_cleaned(path, crs):
    """
    Cleaned NIROPS perimeters with UTC times, in an equal-area CRS.

    Parameters
    ----------
    path : str
        Output of scripts/prep_nirops.py.
    crs : str

    Returns
    -------
    geopandas.GeoDataFrame
        NIROPS_ID_COL, NIROPS_DT_COL (tz-aware UTC), geometry and the other columns of
        the file.
    """
    n = gpd.read_file(path)
    n[NIROPS_DT_COL] = pd.to_datetime(n[NIROPS_DT_COL], utc=True)
    return to_crs_valid(n, crs, 'NIROPS')


def drop_last(nirops):
    """
    NIROPS perimeters without each fire's last one (the fires are matched on it).

    Parameters
    ----------
    nirops : geopandas.GeoDataFrame

    Returns
    -------
    geopandas.GeoDataFrame
    """
    utc = pd.to_datetime(nirops[NIROPS_DT_COL], utc=True)
    last = utc.groupby(nirops[NIROPS_ID_COL]).idxmax()
    return nirops.drop(index=last.values)
