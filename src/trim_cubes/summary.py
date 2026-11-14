import os

import numpy as np
import pandas as pd

TOTAL_ID = 'ALL'
# Counts per fire; the whole-dataset row holds their sums
COUNT_COLUMNS = [
    'n_fires_before', 'n_fires_after', 'trimmed', 'trimmed_start', 'trimmed_end',
    'feds_timesteps_before', 'feds_timesteps_after', 'feds_timesteps_removed_start', 'feds_timesteps_removed_end',
    'hourly_timesteps_before', 'hourly_timesteps_after',
    'gpkg_steps', 'n_skips_start', 'n_steps_removed_start', 'n_steps_removed_end',
]
SUM_COLUMNS = COUNT_COLUMNS + ['feds_duration_days_before', 'feds_duration_days_after']
SUMMARY_COLUMNS = [
    'Event_ID', 'status', 'error',
    'n_fires_before', 'n_fires_after', 'trimmed', 'trimmed_start', 'trimmed_end',
    # FEDS timesteps (fire_spread bands, 12-hourly) and hourly timesteps (fire_times.csv rows, hourly TIF bands)
    'feds_timesteps_before', 'feds_timesteps_after', 'feds_timesteps_removed_start', 'feds_timesteps_removed_end',
    'pct_feds_timesteps_kept',
    'hourly_timesteps_before', 'hourly_timesteps_after', 'pct_hourly_timesteps_kept',
    # First to last FEDS observation (UTC)
    'feds_duration_days_before', 'feds_duration_days_after',
    'first_feds_time_before', 'last_feds_time_before', 'first_feds_time_after', 'last_feds_time_after',
    # Active spread window from fst_algorithm (local solar time on the GeoPackage's 12-hour grid, and UTC)
    'tst', 'ted', 'fst_st', 'fst_ed', 'fst_st_utc', 'fst_ed_utc',
    'gpkg_steps', 'n_skips_start', 'n_steps_removed_start', 'n_steps_removed_end',
    'farea_frac_at_fst_st', 'farea_frac_at_fst_ed',
    # Whether fst_st/fst_ed match the precomputed fire list (fireslist2012-2024_fst.csv)
    'fst_matches_csv',
]


def timestep_summary(fire_times, suffix):
    """
    Summarize a cube's timesteps.

    Args:
        fire_times (DataFrame): fire_times.csv (see fire_data.read_fire_times).
        suffix (str): Suffix of the column names ('before' or 'after').

    Returns:
        dict: Number of FEDS and hourly timesteps, first/last FEDS observation and FEDS duration in days.
    """
    times = pd.to_datetime(fire_times['time'])
    feds_times = times[fire_times['feds'].to_numpy()]
    first, last = (feds_times.min(), feds_times.max()) if len(feds_times) else (pd.NaT, pd.NaT)
    return {
        f'feds_timesteps_{suffix}': len(feds_times),
        f'hourly_timesteps_{suffix}': len(times),
        f'first_feds_time_{suffix}': first,
        f'last_feds_time_{suffix}': last,
        f'feds_duration_days_{suffix}': (last - first).total_seconds() / 86400 if len(feds_times) else np.nan,
    }


def _pct(part, whole):
    return round(100 * part / whole, 2) if whole else np.nan


def build_summary(records):
    """
    Build the summary table: one row per fire (sorted by Event_ID) and a last row (Event_ID 'ALL') for the whole
    dataset, holding the sums of the counts and durations. Its 'before' columns count every cube and its 'after'
    columns every cube in the trimmed dataset, so fires that could not be trimmed count as removed.

    Args:
        records (list): Per-fire dicts (see main.process_fire).

    Returns:
        DataFrame: Summary table.
    """
    fires = pd.DataFrame(records).reindex(columns=SUMMARY_COLUMNS).sort_values('Event_ID').reset_index(drop=True)
    for kind in ('feds', 'hourly'):
        fires[f'pct_{kind}_timesteps_kept'] = [
            _pct(a, b) for a, b in zip(fires[f'{kind}_timesteps_after'], fires[f'{kind}_timesteps_before'])
        ]

    total = {col: fires[col].sum() for col in SUM_COLUMNS}
    total.update({
        'Event_ID': TOTAL_ID,
        'status': f'{int(total["n_fires_after"])} of {int(total["n_fires_before"])} fires in the trimmed dataset',
        'error': f'{int((fires["status"] == "error").sum())} fires with errors',
        'pct_feds_timesteps_kept': _pct(total['feds_timesteps_after'], total['feds_timesteps_before']),
        'pct_hourly_timesteps_kept': _pct(total['hourly_timesteps_after'], total['hourly_timesteps_before']),
        'fst_matches_csv': int((fires['fst_matches_csv'] == True).sum()),  # noqa: E712 (column holds True/False/NaN)
    })
    # Object column so fires keep True/False next to the whole-dataset count
    fires['fst_matches_csv'] = fires['fst_matches_csv'].astype(object)
    summary = pd.concat([fires, pd.DataFrame([total])], ignore_index=True)
    for col in COUNT_COLUMNS:
        summary[col] = summary[col].astype('Int64')
    return summary


def save_summary(summary, path):
    """
    Save the summary table as a CSV file.

    Args:
        summary (DataFrame): Summary table (see build_summary).
        path (str): Output CSV path.

    Returns:
        str: Path to the saved file.
    """
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    summary.to_csv(path, index=False)
    return path
