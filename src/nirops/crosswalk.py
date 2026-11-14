"""
Matching of NIROPS incidents and NIFC heat stamps to PyroStack fires. Matching uses the fires' MTBS final perimeters,
which neither PyroStack nor NIROPS produced, and the fires' first and last FEDS steps as their time span.

NIROPS incident -> fire:
1. IRWIN ID: the incident's IRWINID equals the fire's MTBS irwinID, and the incident's last perimeter lies mostly inside
   the MTBS perimeter and covers part of it. This rules out wrong IDs and complexes mapped as one NIROPS incident.
2. Location, for incidents without an accepted IRWIN match (often parts of complexes, which NIROPS and MTBS record
   under different IDs): nirops_validation's match_fires (IoU of the last NIROPS perimeter with the MTBS perimeter
   >= 0.7, fire burning around the first flight).
Each fire keeps one incident and each incident one fire: the pair whose last NIROPS perimeter agrees best with the MTBS
perimeter.

Heat stamp -> fire: the IRWIN ID first (most of the heat inside the MTBS perimeter, flight within the fire's time span
with slack), otherwise nirops_validation's match_heat (largest heat share among the fires burning at the flight).
"""
import geopandas as gpd
import pandas as pd

from nirops import nv, reference
from nirops.reference import ID_COL, TIME_COL

MIN_NIROPS_IN_MTBS = 0.5    # share of the last NIROPS perimeter inside the MTBS perimeter
MIN_MTBS_COVERED = 0.05     # share of the MTBS perimeter covered by the last NIROPS perimeter
MIN_HEAT_SHARE = nv.matching.MIN_HEAT_SHARE   # share of a heat stamp inside the MTBS perimeter (0.5)
TIME_SLACK = pd.Timedelta(days=2)


def fire_extents(fires, mtbs):
    """
    Match geometry and time span of each fire: its MTBS final perimeter and its first and last FEDS steps.

    Args:
        fires (DataFrame): fire_id, start_utc, end_utc.
        mtbs (GeoDataFrame): sources.load_mtbs output (Event_ID index).

    Returns:
        GeoDataFrame: fire_id, start_utc, end_utc, geometry, in the CRS of `mtbs`; fires without an MTBS perimeter are
        left out.
    """
    f = fires[fires['fire_id'].isin(mtbs.index)].reset_index(drop=True)
    return gpd.GeoDataFrame(f[['fire_id', 'start_utc', 'end_utc']],
                            geometry=mtbs.geometry.reindex(f['fire_id']).to_numpy(), crs=mtbs.crs)


def irwin_to_fires(mtbs, fire_ids):
    """
    Normalised MTBS irwinID -> list of fire event IDs, for the given fires.

    Returns:
        dict
    """
    m = mtbs.loc[mtbs.index.isin(list(fire_ids))]
    table = pd.DataFrame({'irwin': nv.heat.normalise_id(m['irwinID']).to_numpy(), 'fire_id': m.index}).dropna()
    return table.groupby('irwin')['fire_id'].agg(list).to_dict()


def _share(a, b):
    """Area of a inside b over the area of a."""
    return float(a.intersection(b).area / a.area) if a.area > 0 else 0.0


def match_nirops(shp, extents, mtbs, crs, n_workers):
    """
    Match NIROPS incidents to PyroStack fires (module docstring) and load the matched incidents' cleaned perimeters.

    Args:
        shp (str): NIROPS shapefile.
        extents (GeoDataFrame): fire_extents output (equal-area CRS `crs`).
        mtbs (GeoDataFrame): sources.load_mtbs output.
        crs (str): Equal-area CRS.
        n_workers (int): Threads for the NIROPS cleaning.

    Returns:
        tuple: (matches DataFrame fire_id, nirops_incident, match ('irwin' or 'location'), match_iou; cleaned NIROPS
        perimeters of the matched incidents; DataFrame of rejected IRWIN matches; number of NIROPS perimeters dropped
        by the consistency check)
    """
    attrs = reference.load_attributes(shp)
    attrs = attrs[~attrs[ID_COL].isin(nv.nirops.EXCLUDED_FIRES)]
    ext = extents.set_index('fire_id')
    irw = irwin_to_fires(mtbs, ext.index)
    incident_irwin = attrs.groupby(ID_COL)['irwin'].first().dropna()
    irwin_pairs = [(nid, fid) for nid, i in incident_irwin.items() for fid in irw.get(i, [])]

    # Incidents without an IRWIN match are candidates for the location match when their last perimeter overlaps a fire
    others = sorted(set(attrs[ID_COL]) - {nid for nid, _ in irwin_pairs})
    last = reference.load_geometries(shp, reference.last_rows(attrs)[others], crs)
    hits = gpd.sjoin(last[[ID_COL, 'geometry']], extents[['geometry']], predicate='intersects')
    incidents = {nid for nid, _ in irwin_pairs} | set(hits[ID_COL])
    nirops, n_flagged = reference.load_perimeters(shp, attrs.index[attrs[ID_COL].isin(incidents)], crs, n_workers)

    rows, rejected = [], []
    last_perim = nirops.sort_values(TIME_COL).groupby(ID_COL).geometry.last()
    for nid, fid in irwin_pairs:
        if nid not in last_perim.index:
            rejected.append((nid, fid, 'no NIROPS perimeter left after cleaning'))
            continue
        n_geom, m_geom = last_perim[nid], ext.geometry[fid]
        inside, covered = _share(n_geom, m_geom), _share(m_geom, n_geom)
        if inside < MIN_NIROPS_IN_MTBS or covered < MIN_MTBS_COVERED:
            rejected.append((nid, fid, f'{inside:.0%} of the last NIROPS perimeter inside the MTBS perimeter, '
                                       f'{covered:.0%} of the MTBS perimeter covered'))
            continue
        inter = n_geom.intersection(m_geom).area
        rows.append((fid, nid, 'irwin', inter / (n_geom.area + m_geom.area - inter)))
    # Location match for the overlapping incidents and the incidents whose IRWIN match was rejected
    accepted = {r[1] for r in rows}
    located = nirops[nirops[ID_COL].isin(set(hits[ID_COL]) | ({nid for nid, _, _ in rejected} - accepted))]
    if len(located):
        found = nv.matching.match_fires(located, extents)
        rows += [(r.fire_id, r.nirops_id, 'location', r.match_iou) for r in found[found['kept']].itertuples()]

    matches = pd.DataFrame(rows, columns=['fire_id', 'nirops_incident', 'match', 'match_iou'])
    matches = matches.sort_values('match_iou', ascending=False).drop_duplicates('fire_id') \
        .drop_duplicates('nirops_incident').sort_values('fire_id', ignore_index=True)
    nirops = nirops[nirops[ID_COL].isin(matches['nirops_incident'])].reset_index(drop=True)
    rejected = pd.DataFrame(rejected, columns=['nirops_incident', 'fire_id', 'reason'])
    return matches, nirops, rejected, n_flagged


def match_heat_stamps(stamps, extents, mtbs):
    """
    Fire of each NIFC heat stamp (one incident and time stamp): the IRWIN crosswalk first, kept when at least
    MIN_HEAT_SHARE of the stamp's heat area lies inside the fire's MTBS perimeter and the flight falls within the fire's
    time span (with slack); otherwise nirops_validation's match_heat.

    Args:
        stamps (GeoDataFrame): reference.load_heat output in the equal-area CRS of `extents`.
        extents (GeoDataFrame): fire_extents output.
        mtbs (GeoDataFrame): sources.load_mtbs output.

    Returns:
        GeoDataFrame: `stamps` with fire_id (None if unmatched) and match ('irwin', 'location' or None).
    """
    ext = extents.set_index('fire_id')
    irw = irwin_to_fires(mtbs, ext.index)
    fire_ids, match = [None] * len(stamps), [None] * len(stamps)
    for k, r in enumerate(stamps.itertuples()):
        best, best_share = None, 0.0
        for fid in irw.get(r.irwin_id, []):
            e = ext.loc[fid]
            if e['start_utc'] - TIME_SLACK <= r.flight_utc <= e['end_utc'] + TIME_SLACK and r.geometry.area > 0:
                s = _share(r.geometry, e.geometry)
                if s >= MIN_HEAT_SHARE and s > best_share:
                    best, best_share = fid, s
        if best is not None:
            fire_ids[k], match[k] = best, 'irwin'
    out = stamps.assign(fire_id=fire_ids, match=match)
    rest = out[out['match'].isna()]
    if len(rest) and len(extents):
        found = nv.matching.match_heat(rest, extents, MIN_HEAT_SHARE)
        hit = found.index[found['fire_id'].notna()]
        out.loc[hit, 'fire_id'] = found.loc[hit, 'fire_id']
        out.loc[hit, 'match'] = 'location'
    return out
