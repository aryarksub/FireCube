import os

import pandas as pd

FIRE_TIMES_CSV = 'fire_times.csv'


def load_firelist(paths):
    """
    Combine fire lists into a single DataFrame, keeping the first occurrence of each Event_ID.

    Args:
        paths (list): Paths to fire list CSV files. Missing files are skipped.

    Returns:
        DataFrame: Fire metadata indexed by Event_ID.
    """
    dfs = [pd.read_csv(p, index_col=0) for p in paths if os.path.exists(p)]
    firelist = pd.concat(dfs, ignore_index=True).drop_duplicates(subset='Event_ID', keep='first')
    return firelist.set_index('Event_ID')


def load_fst_csv(path):
    """
    Load the fst_st/fst_ed precomputed by compute_fst_all.py (local solar time), used to cross-check the windows
    computed from the GeoPackages.

    Args:
        path (str): Path to the fire list with fst_st/fst_ed columns.

    Returns:
        DataFrame: fst_st and fst_ed indexed by Event_ID, or None when the file does not exist.
    """
    if not path or not os.path.exists(path):
        return None
    fst = pd.read_csv(path, index_col=0).drop_duplicates(subset='Event_ID', keep='first').set_index('Event_ID')
    return pd.DataFrame({
        'fst_st': pd.to_datetime(fst['fst_st'], format='mixed'),
        'fst_ed': pd.to_datetime(fst['fst_ed'], format='mixed'),
    })


def index_gpkgs(feds_dir):
    """
    Map each fire event ID to its GeoPackage path (FEDS files are stored under per-year folders).

    Args:
        feds_dir (str): Top-level FEDS directory.

    Returns:
        dict: Dictionary mapping fire event IDs to GeoPackage paths.
    """
    paths = {}
    for root, _, files in os.walk(feds_dir):
        for f in files:
            if f.endswith('.gpkg'):
                paths[f[:-len('.gpkg')]] = os.path.join(root, f)
    return paths


def lst_to_utc_delta(fire_row):
    """
    Get the LST -> UTC conversion used in main.process_single_fire, so GeoPackage times line up with fire_times.csv.

    Args:
        fire_row (pandas.Series): Fire list row with lon0/lon1 columns.

    Returns:
        pandas.Timedelta: Time delta to add to local solar times to obtain UTC times.
    """
    center_lon = round((fire_row['lon0'] + fire_row['lon1']) / 2, 2)
    return pd.to_timedelta(1, unit='hours') - pd.to_timedelta(round(center_lon / 15), unit='hours')


def list_cube_fids(cubes_dir):
    """
    Get the fire event IDs of all cubes (directories with a fire_times.csv file) in the given directory.

    Args:
        cubes_dir (str): Directory with one subdirectory per fire.

    Returns:
        list: Sorted list of fire event IDs.
    """
    return sorted(
        d for d in os.listdir(cubes_dir) if os.path.isfile(os.path.join(cubes_dir, d, FIRE_TIMES_CSV))
    )


def read_fire_times(cube_dir):
    """
    Read a cube's fire_times.csv (one row per hour, UTC; feds=True rows are the times of the fire_spread bands).
    Times are kept as written so a trimmed copy can be written back unchanged.

    Args:
        cube_dir (str): Path to a fire's cube directory.

    Returns:
        DataFrame: fire_times.csv with a boolean feds column.
    """
    ft = pd.read_csv(os.path.join(cube_dir, FIRE_TIMES_CSV), dtype={'time': str})
    ft['feds'] = ft['feds'].astype(str).str.strip().str.lower().eq('true')
    return ft
