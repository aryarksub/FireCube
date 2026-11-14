import importlib
import os
import sys

import numpy as np
import pandas as pd
import pyogrio

FST_MODULES = ('fst_algorithm', 'compute_fst_all')


def load_fst_modules(code_dir):
    """
    Import the trimming algorithm (fst_algorithm.py) and its fire list driver (compute_fst_all.py) from the given
    directory, so the cubes are trimmed with exactly that code.

    Args:
        code_dir (str): Directory containing fst_algorithm.py and compute_fst_all.py.

    Raises:
        FileNotFoundError: Occurs when either file is missing.

    Returns:
        tuple: (fst_algorithm module, compute_fst_all module)
    """
    code_dir = os.path.abspath(code_dir)
    for name in FST_MODULES:
        if not os.path.isfile(os.path.join(code_dir, f'{name}.py')):
            raise FileNotFoundError(f'{name}.py not found in {code_dir}')
    # compute_fst_all imports fst_algorithm by name, so the directory itself must be importable
    if code_dir not in sys.path:
        sys.path.append(code_dir)
    # Import without writing __pycache__ into the data directory
    dont_write_bytecode, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        return tuple(importlib.import_module(name) for name in FST_MODULES)
    finally:
        sys.dont_write_bytecode = dont_write_bytecode


def fire_spread_window(gpkg_path, fst_algorithm, compute_fst_all):
    """
    Compute a fire's active spread window from the cumulative burned area (farea) of its FEDS perimeters, as
    compute_fst_all.main does for each fire of the fire list.

    Args:
        gpkg_path (str): Path to the fire's FEDS GeoPackage.
        fst_algorithm (module): inputData/fst_algorithm.py.
        compute_fst_all (module): inputData/compute_fst_all.py.

    Raises:
        ValueError: Occurs when the GeoPackage has no perimeters or the window is empty.

    Returns:
        tuple: (dict with tst/ted and fst_st/fst_ed in local solar time, number of perimeter steps, sporadic
         episodes skipped, perimeter steps removed at each end and fraction of final area at fst_st/fst_ed;
         Series of all perimeter times)
    """
    df = pyogrio.read_dataframe(gpkg_path, layer='perimeter', read_geometry=False)
    if len(df) == 0:
        raise ValueError('GeoPackage has no perimeters')
    df['t'] = pd.to_datetime(df['t'])
    df = df.sort_values('t').reset_index(drop=True)
    t = df['t']
    farea = df['farea'].to_numpy(dtype=float)
    n = len(df)
    a_final = farea[-1]

    si = int(fst_algorithm.compute_fst_st(farea))
    ei = int(fst_algorithm.compute_fst_ed(farea))
    if ei < si:
        raise ValueError(f'fst_ed (step {ei}) is before fst_st (step {si})')
    window = {
        'gpkg_steps': n,
        'tst': t.iloc[0],
        'ted': t.iloc[-1],
        'fst_st': t.iloc[si],
        'fst_ed': t.iloc[ei],
        'n_skips_start': int(compute_fst_all.n_skips_for(farea)),
        'n_steps_removed_start': si,
        'n_steps_removed_end': (n - 1) - ei,
        'farea_frac_at_fst_st': farea[si] / a_final if a_final > 0 else np.nan,
        'farea_frac_at_fst_ed': farea[ei] / a_final if a_final > 0 else np.nan,
    }
    return window, t
