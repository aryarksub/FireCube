"""
Cross-run statistics for filter_v2 results: which kinds of fires (by size, duration, incident type) each filter and
each run excludes.

Reads every run folder in --results-dir (written by main.py), stacks the runs' decisions.csv files with their settings
(config.json) into one long table, assigns each fire to size/duration groups, and writes summary tables.

Usage (from the repository root):
    python src/filter_v2/analyze.py
    python src/filter_v2/analyze.py --quantiles=4 --size-bins-acres=1000,2000,5000,inf
    python src/filter_v2/analyze.py --runs=iou0.75_minsteps2_start-12h+36h,iou0.90_minsteps2_start-12h+36h

Outputs (in --out-dir, default: <results-dir>/analysis):
    analysis_report.txt          all tables below, formatted for reading
    runs_overview.csv            one row per run: settings and decision counts
    fire_groups.csv              per-fire size/duration group assignments
    filter_value_effects.csv     per filter value: fires failing that filter on its own, and total exclusions of the
                                 runs using that value (min/mean/max over the other filters' settings)
    filter_failure_by_group.csv  per filter value and fire group: % of fires failing that filter
    exclusion_by_group.csv       per run and fire group: % of decided fires excluded (all enabled filters)
    excluded_vs_included.csv     per run: median characteristics of excluded vs. included fires

The functions can also be used directly for custom questions, e.g. in a notebook (with src on sys.path):
    from filter_v2.analyze import load_runs, add_fire_groups
    runs, _ = add_fire_groups(load_runs('output/filter_v2'))
    small = runs['size_quantile'].cat.codes == 0                          # first size quartile
    runs[small & (runs['iou_threshold'] == 0.75)].drop_duplicates('Event_ID')['pass_iou'].eq(False).sum()
"""
import argparse
import json
import os
import sys
from pathlib import Path

# Allow running as a script (python src/filter_v2/analyze.py) as well as a module (python -m filter_v2.analyze)
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from filter_v2.cli_utils import default_note, parse_number_list
from filter_v2.config import FilterConfig
from filter_v2.filters import bin_labels

# Filter name -> column holding that filter's setting in the long table
FILTER_PARAMS = {'iou': 'iou_threshold', 'min_timesteps': 'min_timesteps', 'start_window': 'start_window'}
FILTER_LABELS = {'iou': 'IoU', 'min_timesteps': 'Min timesteps', 'start_window': 'Start window'}
SETTING_COLS = ['run_tag', 'iou_threshold', 'min_timesteps', 'start_window']
CHARACTERISTIC_COLS = ['BurnBndAc', 'duration_days', 'n_feds_times', 'mtbs_iou', 'feds_mtbs_iou', 'cube_in_mtbs_frac', 'mtbs_in_cube_frac',
                       'start_offset_hours']


def _to_boolean(series):
    # pass_* columns are read back from CSV as True/False/empty
    return series.map({True: True, False: False, 'True': True, 'False': False}).astype('boolean')


def load_runs(results_dir, run_tags=None, cubes_dir=None):
    """
    Stack the decisions of all runs in the results directory into one long table (one row per fire per run), with
    each run's filter settings. Settings and pass_* results of disabled filters are set to missing.

    Args:
        results_dir (str): Top-level results directory written by main.py.
        run_tags (list, optional): Only load these runs. Defaults to None (all runs).
        cubes_dir (str, optional): Only load runs computed from this cubes directory. Defaults to None.

    Raises:
        FileNotFoundError: Occurs when no run folders are found.

    Returns:
        DataFrame: Long table with columns run_tag, iou_threshold, min_timesteps, start_window,
        start_window_lower_hours, start_window_upper_hours, cubes_dir, and the decisions.csv columns.
    """
    frames = []
    for name in sorted(os.listdir(results_dir)):
        run_dir = os.path.join(results_dir, name)
        config_path, decisions_path = os.path.join(run_dir, 'config.json'), os.path.join(run_dir, 'decisions.csv')
        if not (os.path.isfile(config_path) and os.path.isfile(decisions_path)):
            continue
        if run_tags and name not in run_tags:
            continue
        with open(config_path, 'r', encoding='utf-8') as f:
            cfg = json.load(f)
        if cubes_dir and os.path.normcase(os.path.abspath(cfg['cubes_dir'])) \
                != os.path.normcase(os.path.abspath(cubes_dir)):
            continue

        df = pd.read_csv(decisions_path, float_precision='round_trip')
        lo_h, hi_h = cfg['start_window_hours']
        on = {'iou': cfg['apply_iou_filter'], 'min_timesteps': cfg['apply_min_timesteps_filter'],
              'start_window': cfg['apply_start_window_filter']}
        settings = pd.DataFrame({
            'run_tag': cfg['run_tag'],
            'iou_threshold': cfg['iou_threshold'] if on['iou'] else np.nan,
            'min_timesteps': cfg['min_timesteps'] if on['min_timesteps'] else np.nan,
            'start_window': f'{lo_h:+g} h to {hi_h:+g} h' if on['start_window'] else None,
            'start_window_lower_hours': lo_h if on['start_window'] else np.nan,
            'start_window_upper_hours': hi_h if on['start_window'] else np.nan,
            'cubes_dir': cfg['cubes_dir'],
        }, index=df.index)
        df = pd.concat([settings, df], axis=1)
        for name_f, enabled in on.items():
            col = f'pass_{name_f}'
            df[col] = _to_boolean(df[col]) if enabled else pd.Series(pd.NA, index=df.index, dtype='boolean')
        frames.append(df)

    if not frames:
        raise FileNotFoundError(f'No run folders (with config.json and decisions.csv) found in {results_dir}')
    runs = pd.concat(frames, ignore_index=True)
    runs['min_timesteps'] = runs['min_timesteps'].astype('Int64')
    if runs['cubes_dir'].nunique() > 1:
        print(f'Warning: runs were computed from {runs["cubes_dir"].nunique()} different cubes directories; '
              f'use --cubes-dir to analyze one of them', flush=True)
    return runs


def _fmt_acres(v):
    if v >= 1e6:
        return f'{v / 1e6:.3g}M'
    return f'{v / 1e3:.3g}k' if v >= 1e3 else f'{v:.3g}'


def _fmt_days(v):
    return f'{v:.3g}'


def quantile_groups(values, q, fmt):
    """
    Assign values to q quantile groups (e.g. quartiles for q=4). Quantile groups whose edges coincide (ties, e.g.
    many fires with a duration of 0 days) are merged, and the label names the merged quantiles, e.g. 'Q1–Q3 (0–1)'.

    Args:
        values (pandas.Series): Values to group.
        q (int): Number of quantiles.
        fmt (callable): Function formatting an edge value.

    Returns:
        tuple: (categorical Series of group labels, list of (label, lower, upper) per group)
    """
    clean = values.dropna()
    if clean.empty:
        return pd.Series(pd.NA, index=values.index), []
    qs = clean.quantile(np.linspace(0, 1, q + 1)).values
    edges = np.unique(qs)
    if len(edges) < 2:
        label = f'Q1–Q{q} ({fmt(edges[0])})'
        return pd.Series(pd.Categorical(np.where(values.notna(), label, None), categories=[label]),
                         index=values.index), [(label, edges[0], edges[0])]

    # Which quantile intervals end up in each group after merging tied edges
    members = {}
    for k in range(q):
        j = max(int(np.searchsorted(edges, qs[k + 1], side='left')) - 1, 0)
        members.setdefault(j, []).append(k + 1)
    groups = []
    for j, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        ks = members.get(j, [])
        qlabel = (f'Q{ks[0]}' if len(ks) == 1 else f'Q{ks[0]}–Q{ks[-1]}') if ks else f'G{j + 1}'
        groups.append((f'{qlabel} ({fmt(lo)}–{fmt(hi)})', lo, hi))
    cut = pd.cut(values, edges, include_lowest=True, labels=[g[0] for g in groups])
    return cut, groups


def add_fire_groups(runs, quantiles=4, size_bins=None, duration_bins=None):
    """
    Add fire group columns to the long table: size_quantile (BurnBndAc), duration_quantile (duration in the cube,
    first to last FEDS step), and optionally fixed size_bin / duration_bin. Quantiles are computed over the unique
    fires in the table.

    Args:
        runs (DataFrame): Long table (see load_runs).
        quantiles (int, optional): Number of quantile groups. Defaults to 4 (quartiles).
        size_bins (list, optional): Fixed size bin edges in acres. Defaults to None (not added).
        duration_bins (list, optional): Fixed duration bin edges in days. Defaults to None (not added).

    Returns:
        tuple: (long table with group columns, dict mapping group column names to group descriptions)
    """
    fires = runs.drop_duplicates('Event_ID').set_index('Event_ID')[['BurnBndAc', 'duration_days']].astype(float)
    groups = pd.DataFrame(index=fires.index)
    info = {}
    groups['size_quantile'], info['size_quantile'] = quantile_groups(fires['BurnBndAc'], quantiles, _fmt_acres)
    groups['duration_quantile'], info['duration_quantile'] = quantile_groups(fires['duration_days'], quantiles,
                                                                             _fmt_days)
    if size_bins:
        labels = bin_labels(size_bins, lambda v: f'{v / 1000:g}k', '≥')
        groups['size_bin'] = pd.cut(fires['BurnBndAc'], size_bins, right=False, labels=labels)
        info['size_bin'] = [(label, lo, hi) for label, lo, hi in zip(labels, size_bins[:-1], size_bins[1:])]
    if duration_bins:
        labels = bin_labels(duration_bins, lambda v: f'{v:g}', '>')
        groups['duration_bin'] = pd.cut(fires['duration_days'], duration_bins, right=True, include_lowest=True,
                                        labels=labels)
        info['duration_bin'] = [(label, lo, hi) for label, lo, hi in zip(labels, duration_bins[:-1], duration_bins[1:])]
    runs = runs.drop(columns=[c for c in groups.columns if c in runs]).merge(
        groups, left_on='Event_ID', right_index=True, how='left')
    return runs, info


def _run_settings(runs):
    return runs.drop_duplicates('run_tag').set_index('run_tag')[SETTING_COLS[1:]]


def runs_overview(runs):
    """
    Get one row per run with its settings and decision counts.

    Args:
        runs (DataFrame): Long table (see load_runs).

    Returns:
        DataFrame: Run overview.
    """
    g = runs.groupby('run_tag')['decision']
    out = _run_settings(runs).join(pd.DataFrame({
        'n_fires': g.size(),
        'n_included': g.apply(lambda s: int((s == 'include').sum())),
        'n_excluded': g.apply(lambda s: int((s == 'exclude').sum())),
        'n_not_evaluated': g.apply(lambda s: int((s == 'not evaluated').sum())),
    }))
    decided = out['n_included'] + out['n_excluded']
    out['pct_excluded_of_decided'] = (100 * out['n_excluded'] / decided.where(decided > 0)).round(1)
    return out.reset_index()


def _failing_counts(df, col, by):
    g = df.groupby(by, observed=True)[col]
    out = pd.DataFrame({'n_evaluable': g.size(), 'n_failing': g.apply(lambda s: int((s == False).sum()))})
    out['pct_failing'] = (100 * out['n_failing'] / out['n_evaluable']).round(1)
    return out


def filter_value_effects(runs):
    """
    Get, for each value of each filter, how many fires fail that filter on its own (independent of the other
    filters), and the total exclusions (all enabled filters) of the runs using that value.

    Args:
        runs (DataFrame): Long table (see load_runs).

    Returns:
        DataFrame: One row per (filter, value).
    """
    overview = runs_overview(runs).set_index('run_tag')
    rows = []
    for name, param in FILTER_PARAMS.items():
        col = f'pass_{name}'
        # One row per fire per setting value (results of a filter do not depend on the other filters)
        df = runs[runs[col].notna()].drop_duplicates(['Event_ID', param])
        if df.empty:
            continue
        counts = _failing_counts(df, col, param)
        for value, row in counts.iterrows():
            totals = overview.loc[overview[param] == value, 'n_excluded']
            rows.append({
                'filter': name, 'value': value, **row.to_dict(),
                'n_runs': len(totals),
                'run_excluded_min': totals.min(), 'run_excluded_mean': round(totals.mean(), 1),
                'run_excluded_max': totals.max(),
            })
    return pd.DataFrame(rows)


def filter_failure_by_group(runs, group):
    """
    Get, for each value of each filter and each fire group, the share of fires failing that filter on its own.

    Args:
        runs (DataFrame): Long table with group columns (see add_fire_groups).
        group (str): Group column (e.g. 'size_quantile').

    Returns:
        DataFrame: One row per (filter, value, group).
    """
    frames = []
    for name, param in FILTER_PARAMS.items():
        col = f'pass_{name}'
        df = runs[runs[col].notna()].drop_duplicates(['Event_ID', param])
        if df.empty:
            continue
        out = _failing_counts(df, col, [param, group]).reset_index().rename(columns={param: 'value', group: 'group'})
        frames.append(out.assign(filter=name, group_by=group))
    cols = ['filter', 'value', 'group_by', 'group', 'n_evaluable', 'n_failing', 'pct_failing']
    return pd.concat(frames, ignore_index=True)[cols] if frames else pd.DataFrame(columns=cols)


def exclusion_by_group(runs, group):
    """
    Get, for each run and fire group, the share of decided fires that the run excludes (all enabled filters).

    Args:
        runs (DataFrame): Long table with group columns (see add_fire_groups).
        group (str): Group column (e.g. 'size_quantile').

    Returns:
        DataFrame: One row per (run, group), with the run's settings.
    """
    decided = runs[runs['decision'] != 'not evaluated']
    g = decided.groupby(['run_tag', group], observed=True)['decision']
    out = pd.DataFrame({'n_decided': g.size(), 'n_excluded': g.apply(lambda s: int((s == 'exclude').sum()))})
    out['pct_excluded'] = (100 * out['n_excluded'] / out['n_decided']).round(1)
    out = out.reset_index().rename(columns={group: 'group'}).assign(group_by=group)
    return out.merge(_run_settings(runs), left_on='run_tag', right_index=True)[
        SETTING_COLS + ['group_by', 'group', 'n_decided', 'n_excluded', 'pct_excluded']]


def excluded_vs_included(runs):
    """
    Get, for each run, the number and median characteristics of excluded vs. included fires.

    Args:
        runs (DataFrame): Long table (see load_runs).

    Returns:
        DataFrame: One row per (run, decision).
    """
    decided = runs[runs['decision'] != 'not evaluated']
    g = decided.groupby(['run_tag', 'decision'])
    out = g.size().rename('n_fires').to_frame().join(
        g[CHARACTERISTIC_COLS].median().add_prefix('median_').round(3))
    return out.reset_index()


def _pivot_pct(df, index, value_col='pct_excluded', n_col='n_decided', k_col='n_excluded'):
    # Pivot to 'pct (k/n)' strings, columns in group order
    cell = df[value_col].map('{:.1f}'.format) + ' (' + df[k_col].astype(str) + '/' + df[n_col].astype(str) + ')'
    table = df.assign(cell=cell).pivot(index=index, columns='group', values='cell')
    order = [c for c in df['group'].cat.categories if c in table.columns] \
        if isinstance(df['group'].dtype, pd.CategoricalDtype) else sorted(table.columns)
    return table[order].fillna('')


def analyze(runs, group_info):
    """
    Compute all cross-run tables.

    Args:
        runs (DataFrame): Long table with group columns (see add_fire_groups).
        group_info (dict): Group descriptions (see add_fire_groups).

    Returns:
        dict: Dictionary mapping output names to DataFrames.
    """
    group_cols = list(group_info) + ['Incid_Type']
    return {
        'runs_overview': runs_overview(runs),
        'fire_groups': runs.drop_duplicates('Event_ID')[['Event_ID', 'BurnBndAc', 'duration_days', 'Incid_Type']
                                                        + list(group_info)].reset_index(drop=True),
        'filter_value_effects': filter_value_effects(runs),
        'filter_failure_by_group': pd.concat([filter_failure_by_group(runs, g) for g in group_cols],
                                             ignore_index=True),
        'exclusion_by_group': pd.concat([exclusion_by_group(runs, g) for g in group_cols], ignore_index=True),
        'excluded_vs_included': excluded_vs_included(runs),
    }


def build_report(runs, group_info, tables):
    """
    Format the cross-run tables as a readable report.

    Args:
        runs (DataFrame): Long table with group columns (see add_fire_groups).
        group_info (dict): Group descriptions (see add_fire_groups).
        tables (dict): Tables from analyze.

    Returns:
        str: Report text.
    """
    lines = []

    def section(title, df):
        lines.extend(['', title, df.to_string()])

    n_fires = runs['Event_ID'].nunique()
    lines.append(f'{runs["run_tag"].nunique()} runs, {n_fires} fires (cubes: {", ".join(runs["cubes_dir"].unique())})')
    section('Runs', tables['runs_overview'].set_index('run_tag'))

    lines.extend(['', 'Fire groups (quantiles over the fires above; tied quantile edges are merged)'])
    counts = tables['fire_groups']
    for col, groups in group_info.items():
        sizes = counts[col].value_counts()
        lines.append(f'  {col}: ' + '; '.join(f'{label} [{sizes.get(label, 0)} fires]' for label, _, _ in groups))

    section('Effect of each filter value on its own (n_failing: fires failing that filter, regardless of the other '
            'filters; run_excluded_*: total exclusions of the runs using that value)',
            tables['filter_value_effects'].set_index(['filter', 'value']))

    failure = tables['filter_failure_by_group']
    for group in failure['group_by'].unique():
        for name in failure['filter'].unique():
            sub = failure[(failure['group_by'] == group) & (failure['filter'] == name)].copy()
            if sub.empty:
                continue
            sub['group'] = pd.Categorical(sub['group'], categories=_group_order(runs, group))
            section(f'% failing the {FILTER_LABELS[name]} filter (on its own) by {group}; rows: {FILTER_PARAMS[name]}',
                    _pivot_pct(sub, 'value', 'pct_failing', 'n_evaluable', 'n_failing'))

    exclusion = tables['exclusion_by_group']
    for group in exclusion['group_by'].unique():
        sub = exclusion[exclusion['group_by'] == group].copy()
        sub['group'] = pd.Categorical(sub['group'], categories=_group_order(runs, group))
        section(f'% of decided fires excluded (all enabled filters) by {group}; rows: runs',
                _pivot_pct(sub, 'run_tag'))

    section('Excluded vs. included fires (medians)', tables['excluded_vs_included'].set_index(['run_tag', 'decision']))
    return '\n'.join(lines) + '\n'


def _group_order(runs, group):
    col = runs[group]
    if isinstance(col.dtype, pd.CategoricalDtype):
        return list(col.cat.categories)
    return sorted(col.dropna().unique())


def parse_args(args=None):
    d = FilterConfig()
    parser = argparse.ArgumentParser(
        description='Cross-run statistics for filter_v2 results (which kinds of fires each filter/run excludes).',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument('--results-dir', default=d.results_dir, help='Top-level results directory of main.py')
    parser.add_argument('--out-dir', default=None,
                        help='Directory where the analysis is written' + default_note('<results-dir>/analysis'))
    parser.add_argument('--runs', action='extend', nargs='+', default=None, metavar='RUN_TAG',
                        help='Only analyze these runs (folder names; comma or space separated)'
                             + default_note('all runs'))
    parser.add_argument('--cubes-dir', default=None,
                        help='Only analyze runs computed from this cubes directory' + default_note('all'))
    parser.add_argument('--quantiles', type=int, default=4, help='Number of size/duration quantile groups')
    parser.add_argument('--size-bins-acres', action='extend', nargs='+', default=None, metavar='EDGE',
                        help='Optional fixed fire size bin edges in acres, e.g. --size-bins-acres=1000,2000,inf'
                             + default_note('not used'))
    parser.add_argument('--duration-bins-days', action='extend', nargs='+', default=None, metavar='EDGE',
                        help='Optional fixed duration bin edges in days, e.g. --duration-bins-days=0,1,7,inf'
                             + default_note('not used'))
    parsed = parser.parse_args(args)
    try:
        parsed.runs = parse_number_list(parsed.runs, str, '--runs') if parsed.runs else None
        parsed.size_bins_acres = parse_number_list(parsed.size_bins_acres, float, '--size-bins-acres') \
            if parsed.size_bins_acres else None
        parsed.duration_bins_days = parse_number_list(parsed.duration_bins_days, float, '--duration-bins-days') \
            if parsed.duration_bins_days else None
    except ValueError as e:
        parser.error(str(e))
    parsed.out_dir = parsed.out_dir or os.path.join(parsed.results_dir, 'analysis')
    return parsed


def main():
    args = parse_args()
    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 40)

    runs = load_runs(args.results_dir, run_tags=args.runs, cubes_dir=args.cubes_dir)
    runs, group_info = add_fire_groups(runs, args.quantiles, args.size_bins_acres, args.duration_bins_days)
    tables = analyze(runs, group_info)
    report = build_report(runs, group_info, tables)

    os.makedirs(args.out_dir, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(os.path.join(args.out_dir, f'{name}.csv'), index=False)
    report_path = os.path.join(args.out_dir, 'analysis_report.txt')
    with open(report_path, 'w', encoding='utf-8') as f:
        f.write(report)
    print(report)
    print(f'Saved {len(tables)} tables and {report_path}')


if __name__ == '__main__':
    main()
