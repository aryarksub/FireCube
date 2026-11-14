"""
Bootstrap over whole fires.

The same resampled rows are used for every measure of a run (`resample_rows`), so
intervals of measures computed from one draw stay paired.
"""
import numpy as np
import pandas as pd

N_BOOT = 1000
SEED = 0
CI = 0.95


def resample_rows(n, n_boot=N_BOOT, seed=SEED, groups=None):
    """
    Row positions of each bootstrap draw.

    Parameters
    ----------
    n : int
        Number of rows.
    n_boot, seed : int
    groups : array-like, optional
        Group of each row (e.g. the fire of each flight); whole groups are resampled.
        Default: rows are resampled singly.

    Returns
    -------
    list of numpy.ndarray
    """
    rng = np.random.default_rng(seed)
    if groups is None:
        return [rng.integers(0, n, n) for _ in range(n_boot)]
    codes, uniq = pd.factorize(pd.Series(groups).to_numpy())
    members = [np.flatnonzero(codes == g) for g in range(len(uniq))]
    return [np.concatenate([members[g] for g in rng.integers(0, len(members), len(members))])
            for _ in range(n_boot)]


def median_interval(values, picks, ci=CI):
    """
    Bootstrap interval of the median.

    Parameters
    ----------
    values : array-like
    picks : list of numpy.ndarray
        resample_rows output over the rows of `values`.
    ci : float

    Returns
    -------
    (float, float)
    """
    x = np.asarray(values, dtype=float)
    boot = np.array([np.median(x[p]) for p in picks])
    a = (1 - ci) / 2
    return float(np.quantile(boot, a)), float(np.quantile(boot, 1 - a))


def weighted_mean_interval(values, weights, picks, ci=CI):
    """
    Bootstrap interval of a weighted mean.

    Parameters
    ----------
    values, weights : array-like
    picks : list of numpy.ndarray
    ci : float

    Returns
    -------
    (float, float)
    """
    x = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    boot = np.array([(x[p] * w[p]).sum() / w[p].sum() for p in picks])
    a = (1 - ci) / 2
    return float(np.quantile(boot, a)), float(np.quantile(boot, 1 - a))
