"""
Reference data: NIROPS IR perimeters (Magstadt et al., 2020-2024) for fire area and NIFC IR heat polygons (2018 event
data archive) for active fireline, read and cleaned with nirops_validation's rules.

The NIROPS shapefile is about 2 GB of detailed polygons, so its attributes (DBF) are read first and geometries are then
read for selected rows by feature ID; a `where` filter would scan the whole file.
"""
from concurrent.futures import ThreadPoolExecutor

import geopandas as gpd
import pandas as pd
import pyogrio

from nirops import nv
from nirops.sources import to_utc

ID_COL = nv.nirops.NIROPS_ID_COL      # 'Incident_C'
TIME_COL = nv.nirops.NIROPS_DT_COL    # 'UTC'
# The consistency check runs on outlines simplified by this tolerance (m), far below its 150 m buffer: about ten times
# faster on the detailed NIROPS polygons, with the same perimeters flagged
CHECK_SIMPLIFY_M = 10.0


def load_attributes(shp):
    """
    NIROPS attributes without geometries.

    Args:
        shp (str): NIROPS shapefile.

    Returns:
        DataFrame: Indexed by shapefile feature ID; Incident_C, UTC (tz-aware UTC), irwin (normalised IRWIN ID) and the
        other columns of the file.
    """
    df = pyogrio.read_dataframe(shp, read_geometry=False, fid_as_index=True)
    df[TIME_COL] = to_utc(df[TIME_COL])
    df['irwin'] = nv.heat.normalise_id(df['IRWINID']).to_numpy()
    df.index.name = 'nirops_fid'
    return df


def last_rows(attrs):
    """
    Feature ID of each incident's last perimeter in time.

    Returns:
        pandas.Series: Incident_C -> feature ID.
    """
    return attrs.sort_values([ID_COL, TIME_COL], kind='stable').groupby(ID_COL).tail(1).reset_index() \
        .set_index(ID_COL)['nirops_fid']


def load_geometries(shp, fids, crs):
    """
    NIROPS perimeters of the given feature IDs, in an equal-area CRS, with geometries repaired.

    Args:
        shp (str): NIROPS shapefile.
        fids (iterable): Feature IDs to read.
        crs (str): Target CRS.

    Returns:
        GeoDataFrame: Indexed by feature ID; Incident_C, UTC (tz-aware UTC), irwin, geometry and the other columns.
    """
    fids = sorted(set(int(f) for f in fids))
    if not fids:
        return gpd.GeoDataFrame({ID_COL: [], TIME_COL: []}, geometry=[], crs=crs)
    gdf = pyogrio.read_dataframe(shp, fids=fids, fid_as_index=True)
    gdf[TIME_COL] = to_utc(gdf[TIME_COL])
    gdf['irwin'] = nv.heat.normalise_id(gdf['IRWINID']).to_numpy()
    gdf.index.name = 'nirops_fid'
    return nv.common.to_crs_valid(gdf, crs, f'NIROPS ({len(gdf)} perimeters)')


def load_perimeters(shp, fids, crs, n_workers=1):
    """
    Cleaned NIROPS perimeters of the given feature IDs. Perimeters of one incident with the same time are merged, and
    nirops_validation's consistency check drops a perimeter when more than 5 % of its area lies outside the incident's
    next perimeter buffered by 150 m (a perimeter cannot shrink, so the mapping is inconsistent); its EXCLUDED_FIRES
    are removed. The check runs per incident in `n_workers` threads, on simplified outlines (CHECK_SIMPLIFY_M); the
    returned perimeters keep their full detail.

    Returns:
        tuple: (GeoDataFrame with Incident_C, UTC and geometry; number of perimeters dropped by the consistency check)
    """
    raw = load_geometries(shp, fids, crs)
    if raw.empty:
        return raw[[ID_COL, TIME_COL, 'geometry']], 0
    gdf = raw[[ID_COL, TIME_COL, 'geometry']].dissolve([ID_COL, TIME_COL]).reset_index()
    simple = gdf.assign(_dt=gdf[TIME_COL], geometry=gdf.geometry.simplify(CHECK_SIMPLIFY_M))
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        check = pd.concat(ex.map(nv.nirops.consistency_check, [g for _, g in simple.groupby(ID_COL)]))
    return nv.nirops.clean(gdf, check).reset_index(drop=True), int(check['flagged'].sum())


def load_heat(gdb, crs):
    """
    NIFC IR heat polygons (IR Intense Heat and IR Scattered Heat) grouped by incident and time stamp, with the flight
    time in UTC from nirops_validation's rules (heat.read_heat and heat.stamp_table). Stamps without a flight time
    (state without a known time zone) are left out.

    Args:
        gdb (str): NIFC event data archive (file geodatabase).
        crs (str): Target CRS.

    Returns:
        GeoDataFrame: irwin_id, name, flight_utc, geometry (union of the stamp's heat polygons).
    """
    polys, _ = nv.heat.read_heat(gdb)
    stamps = nv.heat.stamp_table(polys)
    stamps = stamps[stamps['flight_utc'].notna()].reset_index(drop=True)
    stamps['flight_utc'] = to_utc(stamps['flight_utc'])
    return nv.common.to_crs_valid(stamps[['irwin_id', 'name', 'flight_utc', 'geometry']], crs, 'heat stamps')
