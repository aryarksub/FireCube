"""
Infrared heat polygons of the NIFC event data archive: cleaning and flight time.

Cleaning rules, applied in this order:
1. Polygons of the categories `IR Intense Heat` and `IR Scattered Heat`.
2. Polygons with an `IRWINID` (incident names repeat in the archive); the ID is
   normalised (upper case, braces and blanks removed).
3. Polygons with a `PolygonDateTime`.
4. Exact duplicates (same ID, category, time stamp and geometry) once.

Flight time. `PolygonDateTime` is stored as UTC, but holds two kinds of stamp (checked
on the 2018 archive):
- with seconds: true UTC, a median 0.7 h before the polygon's `CreateDate`;
- without seconds: local clock time stored as UTC, read as UTC a median 16 h before
  `CreateDate`.
Rule: a stamp with seconds is UTC. A stamp without seconds is local clock time in the
incident's time zone, unless that puts the flight after the polygon's `CreateDate`;
then it is UTC. The time zone comes from the state of the polygon's `UnitID`, Idaho
split at 45.5 N (north on Pacific time).

A stamp is the heat polygons of one incident and time stamp (stamp_table).
"""
import geopandas as gpd
import numpy as np
import pandas as pd
import pyogrio
import shapely

HEAT_CATEGORIES = ('IR Intense Heat', 'IR Scattered Heat')
INTENSE = 'IR Intense Heat'
# Time zone of a unit's state (first two letters of UnitID). States of the 2018
# incidents; add a state when another year needs it.
STATE_TZ = {'CA': 'America/Los_Angeles', 'OR': 'America/Los_Angeles',
            'WA': 'America/Los_Angeles', 'NV': 'America/Los_Angeles',
            'MT': 'America/Denver', 'WY': 'America/Denver', 'UT': 'America/Denver',
            'CO': 'America/Denver', 'NM': 'America/Denver', 'AZ': 'America/Phoenix',
            'FL': 'America/New_York', 'MN': 'America/Chicago'}
IDAHO_PACIFIC_LAT = 45.5
RULE_UTC = 'seconds: UTC'
RULE_LOCAL = 'no seconds: local'
RULE_LOCAL_AFTER = 'no seconds, local after creation: UTC'


def normalise_id(ids):
    """IRWIN IDs in upper case without braces and blanks; missing stays missing."""
    s = pd.Series(ids, dtype=object)
    out = s.astype(str).str.upper().str.strip().str.strip('{}').str.strip()
    return out.where(s.notna())


def polygon_layer(gdb):
    """Name of the event polygon layer of an archive (e.g. Event_Polygon_2018)."""
    names = [n for n, _ in pyogrio.list_layers(gdb) if 'Event_Polygon' in n]
    if len(names) != 1:
        raise ValueError(f'{gdb}: expected one Event_Polygon layer, found {names}; '
                         f'pass the layer name')
    return names[0]


def read_heat(gdb, layer=None, categories=HEAT_CATEGORIES):
    """
    Heat polygons of the archive after the cleaning rules 1 to 4.

    Parameters
    ----------
    gdb : str
        File geodatabase of the NIFC event data archive of one year.
    layer : str, optional
        Polygon layer; default the one Event_Polygon layer.

    Returns
    -------
    geopandas.GeoDataFrame
        EPSG:4326, with irwin_id, stamp (PolygonDateTime, UTC), created (CreateDate,
        UTC).
    report : dict
        Polygons read and dropped per rule.
    """
    layer = layer or polygon_layer(gdb)
    cats = ', '.join(f"'{c}'" for c in categories)
    df = pyogrio.read_dataframe(gdb, layer=layer, where=f'FeatureCategory IN ({cats})')
    df = df.to_crs(4326)
    report = {'read': len(df)}
    df['irwin_id'] = normalise_id(df['IRWINID'])
    report['no_id'] = int(df['irwin_id'].isna().sum())
    df = df[df['irwin_id'].notna()]
    report['no_time'] = int(df['PolygonDateTime'].isna().sum())
    df = df[df['PolygonDateTime'].notna()].copy()
    df['stamp'] = pd.to_datetime(df['PolygonDateTime'], utc=True)
    df['created'] = pd.to_datetime(df['CreateDate'], utc=True)
    dup = pd.DataFrame({'i': df['irwin_id'], 'c': df['FeatureCategory'], 't': df['stamp'],
                        'g': df.geometry.to_wkb()}).duplicated()
    report['duplicates'] = int(dup.sum())
    df = df[~dup.to_numpy()]
    report['kept'] = len(df)
    return gpd.GeoDataFrame(df, geometry='geometry', crs=4326), report


def time_zone(unit_id, lat):
    """
    IANA time zone of a polygon from its unit's state and latitude.

    Parameters
    ----------
    unit_id : str
        NIFC UnitID, e.g. 'CASHU' or 'MT-FNF'.
    lat : float
        Latitude of the polygon (degrees), for the Idaho split.

    Returns
    -------
    str or None
        None for a state without an entry in STATE_TZ.
    """
    state = str(unit_id).strip()[:2].upper()
    if state == 'ID':
        return 'America/Los_Angeles' if lat >= IDAHO_PACIFIC_LAT else 'America/Boise'
    return STATE_TZ.get(state)


def flight_time(stamp, created, tz):
    """
    Flight time in UTC of one time stamp (rule in the module docstring).

    Parameters
    ----------
    stamp, created : pandas.Timestamp
        PolygonDateTime and CreateDate, tz-aware UTC.
    tz : str
        IANA time zone of the incident.

    Returns
    -------
    flight : pandas.Timestamp
        UTC.
    rule : str
        RULE_UTC, RULE_LOCAL or RULE_LOCAL_AFTER.
    """
    if stamp.second != 0 or stamp.microsecond != 0:
        return stamp, RULE_UTC
    local = stamp.tz_localize(None).tz_localize(tz).tz_convert('UTC')
    if pd.notna(created) and local > created:
        return stamp, RULE_LOCAL_AFTER
    return local, RULE_LOCAL


def stamp_table(heat):
    """
    One row per incident and time stamp, with the flight time.

    Parameters
    ----------
    heat : geopandas.GeoDataFrame
        read_heat output.

    Returns
    -------
    geopandas.GeoDataFrame
        irwin_id, name, stamp, created (earliest of the stamp's polygons), tz, rule,
        flight_utc, flight_local_hour, n_polygons, intense (stamp has intense heat),
        geometry (union of the stamp's heat polygons, EPSG:4326).
    """
    pts = heat.geometry.representative_point()
    h = heat.assign(lat=pts.y.to_numpy())
    h['tz'] = [time_zone(u, la) for u, la in zip(h['UnitID'], h['lat'])]
    rows = []
    for (iid, stamp), g in h.groupby(['irwin_id', 'stamp'], sort=True):
        tz = g['tz'].mode().iloc[0] if g['tz'].notna().any() else None
        created = g['created'].min()
        if tz is None:
            flight, rule = pd.NaT, 'no time zone'
        else:
            flight, rule = flight_time(stamp, created, tz)
        rows.append({'irwin_id': iid,
                     'name': g['IncidentName'].astype(str).str.strip().mode().iloc[0],
                     'stamp': stamp, 'created': created, 'tz': tz, 'rule': rule,
                     'flight_utc': flight,
                     'flight_local_hour': (flight.tz_convert(tz).hour if tz is not None
                                           else np.nan),
                     'n_polygons': len(g),
                     'intense': bool((g['FeatureCategory'] == INTENSE).any()),
                     'geometry': shapely.make_valid(shapely.union_all(g.geometry.to_numpy()))})
    return gpd.GeoDataFrame(rows, geometry='geometry', crs=heat.crs)


def incident_table(stamps):
    """
    One row per incident: names, time zone, stamps by rule, first and last flight.

    Parameters
    ----------
    stamps : pandas.DataFrame
        stamp_table output.

    Returns
    -------
    pandas.DataFrame
    """
    g = stamps.groupby('irwin_id', sort=False)
    out = pd.DataFrame({
        'name': g['name'].agg(lambda s: '/'.join(sorted(set(s)))),
        'tz': g['tz'].agg(lambda s: '/'.join(sorted(set(map(str, s))))),
        'n_times': g.size(),
        'n_utc': g['rule'].agg(lambda s: int((s == RULE_UTC).sum())),
        'n_local': g['rule'].agg(lambda s: int((s == RULE_LOCAL).sum())),
        'n_local_after': g['rule'].agg(lambda s: int((s == RULE_LOCAL_AFTER).sum())),
        'n_polygons': g['n_polygons'].sum(),
        'first_flight_utc': g['flight_utc'].min(),
        'last_flight_utc': g['flight_utc'].max(),
    })
    return out.sort_values('n_times', ascending=False)
