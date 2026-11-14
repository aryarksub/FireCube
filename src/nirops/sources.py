"""
Readers for PyroStack data: MTBS perimeters (used for matching) and cubes (fire_times.csv and the fire_spread rasters).
"""
import os
from dataclasses import dataclass

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import rasterio.features
import shapely

# MTBS columns used for the crosswalk to NIROPS / NIFC (irwinID), as fire names and as the fires' final perimeters
MTBS_COLUMNS = ['Event_ID', 'irwinID', 'Incid_Name']


class CubeError(Exception):
    """A cube that cannot be read consistently (the fire is skipped and the reason logged)."""


def to_utc(values):
    """
    Convert times to tz-aware UTC timestamps with nanosecond resolution, so times from different files compare exactly.
    Naive times are taken to be UTC: fire_times.csv and the NIROPS UTC column hold naive UTC times.

    Args:
        values (pandas.Series): Times.

    Returns:
        pandas.Series: tz-aware UTC times in ns.
    """
    return pd.to_datetime(values, utc=True).dt.as_unit('ns')


def load_mtbs(path, crs):
    """
    Load the MTBS final perimeters and IRWIN IDs, one row per fire, in the given CRS. Invalid geometries are repaired.

    Args:
        path (str): MTBS file (any vector format GDAL reads; the provided file is a GeoPackage named .geojson).
        crs (str): Target CRS.

    Returns:
        GeoDataFrame: Event_ID index; irwinID, Incid_Name, geometry.
    """
    mtbs = gpd.read_file(path, columns=MTBS_COLUMNS)[MTBS_COLUMNS + ['geometry']]
    mtbs = mtbs.drop_duplicates(subset='Event_ID', keep='first').set_index('Event_ID').to_crs(crs)
    mtbs['geometry'] = mtbs.geometry.make_valid()
    return mtbs


def list_cube_fids(cubes_dir):
    """
    Get the fire event IDs of all cubes (directories with a fire_times.csv file) in the given directory.

    Args:
        cubes_dir (str): Directory with one subdirectory per fire.

    Returns:
        list: Sorted list of fire event IDs.
    """
    if not os.path.isdir(cubes_dir):
        return []
    return sorted(d for d in os.listdir(cubes_dir) if os.path.isfile(os.path.join(cubes_dir, d, 'fire_times.csv')))


def read_cube_steps(cube_dir):
    """
    Get the FEDS steps of a cube: band i of each fire_spread TIF is the i-th row of fire_times.csv with feds=True.

    Args:
        cube_dir (str): Path to a fire's cube directory.

    Returns:
        DataFrame: band (1-based) and time_utc (tz-aware UTC) per FEDS step.
    """
    ft = pd.read_csv(os.path.join(cube_dir, 'fire_times.csv'))
    feds_flag = ft['feds'].astype(str).str.strip().str.lower().eq('true')
    times = to_utc(ft.loc[feds_flag, 'time']).reset_index(drop=True)
    return pd.DataFrame({'band': np.arange(1, len(times) + 1), 'time_utc': times})


def mask_to_geometry(mask, transform):
    """
    Burned pixels of a mask as one (Multi)Polygon of pixel outlines.

    Args:
        mask (np.ndarray): 2D boolean array of burned pixels.
        transform (Affine): Raster transform of the mask.

    Returns:
        shapely geometry: Union of the pixel polygons (empty Polygon when nothing burned).
    """
    if not mask.any():
        return shapely.Polygon()
    shapes = rasterio.features.shapes(mask.astype('uint8'), mask=mask, transform=transform)
    return shapely.union_all([shapely.geometry.shape(geom) for geom, _ in shapes])


@dataclass
class Cube:
    """
    The fire_spread layers of one cube on their own grid.

    Attributes:
        farea_path (str): Fire area raster.
        fline_path (str): Fire line raster, or None when the cube has none (the fire had no FEDS fire line).
        steps (DataFrame): band and time_utc of every FEDS step (see read_cube_steps).
        transform (Affine), crs, shape (tuple): Grid of the cube.
    """
    farea_path: str
    fline_path: str
    steps: pd.DataFrame
    transform: object
    crs: object
    shape: tuple

    @property
    def pixel_size(self):
        return abs(self.transform.a)

    def read_masks(self, path):
        """
        Masks (value > 0.5) of every band of a fire_spread raster; bands that are entirely missing are left out.

        Returns:
            dict: band -> 2D boolean mask.
        """
        with rasterio.open(path) as src:
            arr = src.read()
        return {b: arr[b - 1] > 0.5 for b in self.steps['band'] if not np.all(np.isnan(arr[b - 1]))}


def open_cube(cube_dir):
    """
    Open a cube and check that its layers agree with fire_times.csv.

    Args:
        cube_dir (str): Path to the fire's cube directory.

    Raises:
        CubeError: When farea.tif is missing or a band count does not match the FEDS rows of fire_times.csv.

    Returns:
        Cube: The opened cube.
    """
    farea_path = os.path.join(cube_dir, 'fire_spread', 'farea.tif')
    fline_path = os.path.join(cube_dir, 'fire_spread', 'fline.tif')
    if not os.path.isfile(farea_path):
        raise CubeError(f'no {farea_path}')
    steps = read_cube_steps(cube_dir)
    with rasterio.open(farea_path) as src:
        if src.count != len(steps):
            raise CubeError(f'farea.tif has {src.count} bands but fire_times.csv has {len(steps)} FEDS rows')
        transform, crs, shape = src.transform, src.crs, (src.height, src.width)
    if not os.path.isfile(fline_path):
        fline_path = None
    else:
        with rasterio.open(fline_path) as src:
            if src.count != len(steps) or (src.height, src.width) != shape or src.transform != transform:
                raise CubeError(f'fline.tif ({src.count} bands) does not match farea.tif')
    return Cube(farea_path, fline_path, steps, transform, crs, shape)
