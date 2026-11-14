import json
import math
import os
from dataclasses import asdict
from datetime import datetime

import numpy as np
import pandas as pd

from filter_v2.filters import filter_summary
from filter_v2.summary import lowest_iou_fires, size_duration_table, start_window_failures, state_table

RUNS_INDEX_CSV = 'runs_summary.csv'
FILTER_LABELS = {'iou': 'IoU', 'min_timesteps': 'Min timesteps', 'start_window': 'Start window'}
STAT_COLS = ['mtbs_iou', 'feds_mtbs_iou', 'cube_in_mtbs_frac', 'mtbs_in_cube_frac', 'mtbs_outside_extent_frac',
             'mean_raster_iou', 'n_feds_times', 'start_offset_hours']


def decision_counts(result):
    """
    Count fires per decision.

    Args:
        result (FilterResult): Result of filters.apply_filters.

    Returns:
        dict: Counts of all, decided, included, excluded, and not evaluated fires.
    """
    decisions = result.fires['decision']
    n_incl, n_excl = int((decisions == 'include').sum()), int((decisions == 'exclude').sum())
    return {
        'n_fires': len(decisions),
        'n_decided': n_incl + n_excl,
        'n_included': n_incl,
        'n_excluded': n_excl,
        'n_not_evaluated': int((decisions == 'not evaluated').sum()),
    }


def build_run_report(result, tables, sensitivity):
    """
    Build the human-readable report of a run (filters applied, decision counts, per-filter counts, and summary
    statistics).

    Args:
        result (FilterResult): Result of filters.apply_filters.
        tables (dict): Summary tables (see summary.summary_tables).
        sensitivity (DataFrame): Sensitivity table (see summary.sensitivity_table).

    Returns:
        str: Report text.
    """
    fires = result.fires
    counts = decision_counts(result)
    lines = [f'Run tag: {result.run_tag}', 'Filters applied:']
    for name, (on, rule) in result.rules.items():
        lines.append(f'  {FILTER_LABELS[name]}: ' + (f'on (passes if {rule})' if on else 'off'))
    lines.append('Ignition: MTBS ignition date, at the FEDS spread start time (fst_st) when it falls on that day, '
                 'otherwise at the start of the day (local solar time, compared in UTC)')
    lines.append(f'Fires: {counts["n_fires"]} | decided: {counts["n_decided"]} | '
                 f'not evaluated: {counts["n_not_evaluated"]}')
    if counts['n_decided']:
        lines.append(f'Included: {counts["n_included"]} ({100 * counts["n_included"] / counts["n_decided"]:.1f}% of decided)')
        lines.append(f'Excluded: {counts["n_excluded"]} ({100 * counts["n_excluded"] / counts["n_decided"]:.1f}% of decided)')

    def section(title, df):
        lines.extend(['', title, df.to_string()])

    section('Per-filter counts (only enabled filters affect the decision)', filter_summary(result))
    section('Exclusion reasons (combinations of failed filters)',
            fires.loc[fires['decision'] == 'exclude', 'exclusion_reasons'].value_counts().rename('fires'))
    section('Ignition time source', fires['ignition_source'].value_counts(dropna=False).rename('fires'))
    section('Per-fire statistics', fires.reindex(columns=STAT_COLS).astype(float).describe().T)
    for title, table in tables.items():
        section(title, table)
    section('States (10 with the most decided fires)', state_table(result))
    section('% excluded by fire size (rows) and duration in days (columns)', size_duration_table(fires))
    section(f'Exclusion at other IoU thresholds ({int(fires["mtbs_iou"].notna().sum())} fires with an MTBS IoU)',
            sensitivity)
    section('Lowest IoU with MTBS', lowest_iou_fires(result))
    section('Furthest outside the start window (30 largest offsets)', start_window_failures(result))
    return '\n'.join(lines) + '\n'


def run_summary_row(result, settings, config, run_dir):
    """
    Get the one-row summary of a run: filter settings (empty for disabled filters), decision counts, and per-filter
    counts.

    Args:
        result (FilterResult): Result of filters.apply_filters.
        settings (RunSettings): Filter settings of the run.
        config (FilterConfig): Filtering configuration.
        run_dir (str): Output directory of the run.

    Returns:
        dict: Run summary.
    """
    counts = decision_counts(result)
    per_filter = filter_summary(result)
    lo_h, hi_h = settings.start_window_hours
    row = {
        'run_tag': result.run_tag,
        'iou_filter': settings.apply_iou_filter,
        'iou_threshold': settings.iou_threshold if settings.apply_iou_filter else None,
        'min_timesteps_filter': settings.apply_min_timesteps_filter,
        'min_timesteps': settings.min_timesteps if settings.apply_min_timesteps_filter else None,
        'start_window_filter': settings.apply_start_window_filter,
        'start_window_lower_hours': lo_h if settings.apply_start_window_filter else None,
        'start_window_upper_hours': hi_h if settings.apply_start_window_filter else None,
        **counts,
        'pct_excluded_of_decided': round(100 * counts['n_excluded'] / counts['n_decided'], 1)
        if counts['n_decided'] else None,
    }
    for name in result.rules:
        enabled = name in result.enabled
        row[f'fail_{name}'] = int(per_filter.at[name, 'fires failing']) if enabled else None
        row[f'fail_only_{name}'] = int(per_filter.at[name, 'failing only this (enabled) filter']) if enabled else None
        row[f'not_evaluable_{name}'] = int(per_filter.at[name, 'not evaluable']) if enabled else None
    row.update({
        'run_dir': os.path.abspath(run_dir),
        'cubes_dir': os.path.abspath(config.cubes_dir),
        'created': datetime.now().isoformat(timespec='seconds'),
    })
    return row


def _jsonable(value):
    # Convert numpy/pandas values and infinities into JSON-friendly values
    if isinstance(value, dict):
        return {k: _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if value is pd.NA:
        return None
    if isinstance(value, float) and math.isinf(value):
        return 'inf' if value > 0 else '-inf'
    return value


def write_run_files(run_dir, settings, config, row, result, report):
    """
    Write a run's config.json (all settings), summary.json (settings, counts, exclusion reasons), and summary.txt
    (human-readable report).

    Args:
        run_dir (str): Output directory of the run.
        settings (RunSettings): Filter settings of the run.
        config (FilterConfig): Filtering configuration.
        row (dict): Run summary (see run_summary_row).
        result (FilterResult): Result of filters.apply_filters.
        report (str): Report text (see build_run_report).

    Returns:
        list: Paths to the written files.
    """
    run_config = {
        'run_tag': result.run_tag,
        **asdict(settings),
        'cubes_dir': os.path.abspath(config.cubes_dir),
        'feds_dir': os.path.abspath(config.feds_dir),
        'firelist_paths': [os.path.abspath(p) for p in config.firelist_paths],
        'mtbs_path': os.path.abspath(config.mtbs_path),
        'fst_path': os.path.abspath(config.fst_path),
        'results_dir': os.path.abspath(config.results_dir),
        'sensitivity_thresholds': config.sensitivity_thresholds,
        'size_bins_acres': config.size_bins_acres,
        'duration_bins_days': config.duration_bins_days,
    }
    fires = result.fires
    summary = {
        **row,
        'filters_applied': {name: {'enabled': on, 'passes_if': rule} for name, (on, rule) in result.rules.items()},
        'exclusion_reasons': fires.loc[fires['decision'] == 'exclude', 'exclusion_reasons'].value_counts().to_dict(),
        'ignition_source': fires['ignition_source'].fillna('missing').value_counts().to_dict(),
    }

    paths = [os.path.join(run_dir, name) for name in ('config.json', 'summary.json', 'summary.txt')]
    for path, content in zip(paths[:2], (run_config, summary)):
        with open(path, 'w', encoding='utf-8') as f:
            json.dump(_jsonable(content), f, indent=2)
    with open(paths[2], 'w', encoding='utf-8') as f:
        f.write(report)
    return paths


def update_runs_index(results_dir, rows):
    """
    Add run summaries to the runs index (runs_summary.csv) in the results directory. Rows of runs with the same
    run tag are replaced; rows of other runs are kept, so the index accumulates across invocations.

    Args:
        results_dir (str): Top-level results directory.
        rows (list): Run summaries (see run_summary_row).

    Returns:
        tuple: (path to the index, index DataFrame)
    """
    path = os.path.join(results_dir, RUNS_INDEX_CSV)
    new = pd.DataFrame(rows)
    if os.path.exists(path):
        old = pd.read_csv(path)
        index = pd.concat([old[~old['run_tag'].isin(new['run_tag'])], new], ignore_index=True)
    else:
        index = new
    sort_cols = ['iou_threshold', 'min_timesteps', 'start_window_lower_hours', 'start_window_upper_hours', 'run_tag']
    index = index.sort_values(sort_cols, na_position='first').reset_index(drop=True)
    index.to_csv(path, index=False)
    return path, index
