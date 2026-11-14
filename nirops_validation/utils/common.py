"""
Helpers used by several comparisons: projection with geometry repair, a local
equal-area projection, the outline of a perimeter, output folders and the settings
record of a run.
"""
import datetime
import json
import os
import subprocess
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import LineString, MultiLineString


def to_crs_valid(gdf, crs, label):
    """
    Reproject, then repair invalid geometries.

    Invalid rows are repaired with `shapely.make_valid(method='structure',
    keep_collapsed=False)`, which keeps polygon parts and holes. Missing and empty
    geometries are left as they are.

    Parameters
    ----------
    gdf : geopandas.GeoDataFrame
        Polygons.
    crs : str
        Target CRS.
    label : str
        Name of the data in the printed summary.

    Returns
    -------
    geopandas.GeoDataFrame

    Raises
    ------
    ValueError
        If a geometry is not polygonal after the repair.
    """
    out = gdf.to_crs(crs).copy()
    geoms = np.asarray(out.geometry.values, dtype=object)
    missing = shapely.is_missing(geoms) | shapely.is_empty(geoms)
    invalid = ~shapely.is_valid(geoms) & ~missing
    geoms[invalid] = shapely.make_valid(geoms[invalid], method='structure',
                                        keep_collapsed=False)
    types = shapely.get_type_id(geoms)
    polygonal = np.isin(types, [shapely.GeometryType.POLYGON,
                                shapely.GeometryType.MULTIPOLYGON])
    bad = ~missing & (~polygonal | shapely.is_empty(geoms))
    if bad.any():
        raise ValueError(f'{label}: {int(bad.sum())} geometries empty or not polygonal '
                         f'after the repair (rows {list(out.index[bad][:20])})')
    out[out.geometry.name] = gpd.GeoSeries(geoms, index=out.index, crs=out.crs)
    print(f'{label}: {int(invalid.sum())} of {len(out)} geometries repaired')
    return out


def local_laea(geom_4326):
    """
    Lambert azimuthal equal-area projection centred on a geometry.

    Parameters
    ----------
    geom_4326 : shapely.Geometry
        Geometry in EPSG:4326.

    Returns
    -------
    str
        PROJ string, metres.
    """
    c = geom_4326.centroid
    return f'+proj=laea +lat_0={c.y} +lon_0={c.x} +datum=WGS84 +units=m'


def perimeter_line(geom):
    """
    Outer line of a perimeter: the exterior ring of each polygon part.

    Parameters
    ----------
    geom : shapely.Polygon or shapely.MultiPolygon
        Perimeter in a projected CRS.

    Returns
    -------
    shapely.MultiLineString
        Empty for an empty perimeter.
    """
    if geom is None or geom.is_empty:
        return MultiLineString()
    rings = [LineString(p.exterior.coords) for p in shapely.get_parts(geom)
             if p.geom_type == 'Polygon']
    return MultiLineString(rings) if rings else MultiLineString()


def read_perimeters(path, fire_col, time_col, crs):
    """
    Timestamped perimeters, renamed to fire_id and time_utc, in an equal-area CRS.

    Parameters
    ----------
    path : str
        Vector file (GeoPackage, shapefile, ...) with one row per perimeter.
    fire_col, time_col : str
        Columns of the fire ID and the perimeter time (UTC, or tz-aware).
    crs : str
        Equal-area CRS (metres).

    Returns
    -------
    geopandas.GeoDataFrame
        fire_id (str), time_utc (tz-aware UTC), geometry.
    """
    gdf = gpd.read_file(path)
    for c in (fire_col, time_col):
        if c not in gdf.columns:
            raise KeyError(f'{path} has no column {c!r}; columns: {list(gdf.columns)}')
    gdf = gdf.rename(columns={fire_col: 'fire_id', time_col: 'time_utc'})
    gdf['fire_id'] = gdf['fire_id'].astype(str)
    gdf['time_utc'] = pd.to_datetime(gdf['time_utc'], utc=True)
    gdf = gdf[['fire_id', 'time_utc', 'geometry']]
    return to_crs_valid(gdf, crs, os.path.basename(path))


def fire_extents(perims):
    """
    One row per fire: the last perimeter as final perimeter, first and last time.

    Parameters
    ----------
    perims : geopandas.GeoDataFrame
        read_perimeters output.

    Returns
    -------
    geopandas.GeoDataFrame
        fire_id, start_utc, end_utc, geometry (last perimeter), same CRS.
    """
    p = perims.sort_values(['fire_id', 'time_utc'], kind='stable')
    g = p.groupby('fire_id')
    out = g.last()[['geometry']].reset_index()
    out['start_utc'] = out['fire_id'].map(g['time_utc'].min())
    out['end_utc'] = out['fire_id'].map(g['time_utc'].max())
    return gpd.GeoDataFrame(out[['fire_id', 'start_utc', 'end_utc', 'geometry']],
                            geometry='geometry', crs=perims.crs)


def new_out_dir(path):
    """
    Create an output folder; refuse one that exists.

    Parameters
    ----------
    path : str
    """
    if os.path.exists(path):
        sys.exit(f'{path} exists; use a new output folder')
    os.makedirs(path)


def _git_commit(folder):
    """Commit hash and dirty flag of the git checkout holding `folder`, if any."""
    try:
        commit = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=folder,
                                capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(['git', 'status', '--porcelain', '--', '.'], cwd=folder,
                               capture_output=True, text=True, check=True).stdout.strip()
        return commit, bool(dirty)
    except (OSError, subprocess.CalledProcessError):
        return None, None


def write_run_meta(out_dir, script_path, inputs, settings):
    """
    Write run_meta.json: script, time, inputs, settings and code version.

    Parameters
    ----------
    out_dir : str
        Output folder of the run.
    script_path : str
        Path of the running script (`__file__`).
    inputs : list of str
        Input files.
    settings : dict
        Arguments and constants of the run.
    """
    commit, dirty = _git_commit(os.path.dirname(os.path.abspath(script_path)))
    meta = dict(script=os.path.basename(script_path),
                time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                inputs=[os.path.abspath(i) for i in inputs if i],
                settings=settings, git_commit=commit, uncommitted_changes=dirty,
                python=sys.version.split()[0])
    with open(os.path.join(out_dir, 'run_meta.json'), 'w') as f:
        json.dump(meta, f, indent=2, default=str)
