"""
Filter PyroStack output cubes against MTBS.

A fire is excluded if it fails any enabled filter:
  1. IoU: IoU between the cube's final fire area (last fire_spread/farea band) and the MTBS final perimeter is below
     --iou-threshold.
  2. Minimum timesteps: fewer than --min-timesteps fire observations (FEDS timesteps) in the cube.
  3. Start window: the first cube fire observation is outside [ignition + lower, ignition + upper] hours
     (--start-window-hours). Ignition is the MTBS ignition date (Ig_Date), at the time of the FEDS spread start
     (fst_st) when that falls on the same day, otherwise at the start of the day; both times are compared in UTC.

Each filter accepts several values; one run is made for every combination of the values of the enabled filters. The
per-fire statistics are computed once and shared by all runs. Rasterization diagnostics (the v1 IoU against the
FEDS perimeters) and further MTBS comparisons are kept in the per-fire outputs.

Outputs (in --results-dir, default: output/filter_v2):
  fire_stats.csv, fire_timesteps.csv, cache_info.json     per-fire statistics shared by all runs (cache)
  runs_summary.csv                                        one row per run (accumulates across invocations)
  <run tag>/                                              e.g. iou0.50_minsteps2_start-12h+36h/
      config.json, summary.json, summary.txt, decisions.csv, excluded_fids.txt, *.png

Usage (from the repository root):
    python src/filter_v2/main.py
    python src/filter_v2/main.py --iou-threshold=0.5,0.75,0.9 --min-timesteps=2,4,6
    python src/filter_v2/main.py --start-window-hours='(-12,36),(-24,24)'
    python src/filter_v2/main.py --start-window-hours=-12:36,-24:24
    python src/filter_v2/main.py --cubes-dir=/path/to/cubes --n-workers=16 --no-start-window-filter
List options also accept space-separated values or repeated options (see cli_utils.py for all formats).
Cross-run statistics: python src/filter_v2/analyze.py (see analyze.py).
"""
import argparse
import os
import sys
from pathlib import Path

# Allow running as a script (python src/filter_v2/main.py) as well as a module (python -m filter_v2.main)
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from filter_v2.cli_utils import default_note, parse_number_list, parse_start_windows
from filter_v2.compute import compute_fire_stats_all, list_cube_fids
from filter_v2.config import FilterConfig, iter_run_settings
from filter_v2.fire_data import index_gpkgs, load_fire_spread_times, load_firelist, load_mtbs
from filter_v2.filters import apply_filters, prepare_fire_table, save_decisions
from filter_v2.plots import make_all_plots
from filter_v2.report import (
    build_run_report, decision_counts, run_summary_row, update_runs_index, write_run_files,
)
from filter_v2.summary import sensitivity_table, summary_tables


def parse_args(args=None):
    """
    Parse command-line arguments into a FilterConfig. Unspecified arguments keep the FilterConfig defaults.

    Args:
        args (list, optional): Arguments to parse. Defaults to None (sys.argv).

    Returns:
        FilterConfig: Filtering configuration.
    """
    d = FilterConfig()
    parser = argparse.ArgumentParser(
        description='Filter output cubes by IoU with MTBS final perimeters, number of timesteps, and start time '
                    'relative to MTBS ignition. Filters accept several values; one run is made for every combination.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    paths = parser.add_argument_group('paths')
    paths.add_argument('--cubes-dir', default=d.cubes_dir, help='Directory with one output cube folder per fire')
    paths.add_argument('--feds-dir', default=d.feds_dir, help='Directory with FEDS GeoPackages (per-year folders)')
    paths.add_argument('--firelists', dest='firelist_paths', nargs='+', default=d.firelist_paths,
                       help='Fire list CSVs; earlier files take precedence for fires in more than one')
    paths.add_argument('--mtbs-perimeters', dest='mtbs_path', default=d.mtbs_path,
                       help='MTBS burned area boundaries (final perimeters and Ig_Date) of the fires')
    paths.add_argument('--fire-spread-times', dest='fst_path', default=d.fst_path,
                       help='CSV with each fire\'s FEDS spread start/end (fst_st, fst_ed)')
    paths.add_argument('--results-dir', default=d.results_dir, help='Directory where outputs are written')

    # List options accept space- or comma-separated values and may be repeated (see cli_utils); their argparse
    # default is None so repeated values do not extend the default list, and defaults are filled in below.
    list_opts = {'action': 'extend', 'nargs': '+', 'default': None}

    filters = parser.add_argument_group('filters')
    filters.add_argument('--iou-filter', dest='apply_iou_filter', action=argparse.BooleanOptionalAction,
                         default=d.apply_iou_filter, help='Apply the IoU filter')
    filters.add_argument('--iou-threshold', dest='iou_thresholds', metavar='T', **list_opts,
                         help='Fires whose final fire area has an IoU with the MTBS final perimeter below the threshold '
                              'fail the IoU filter; one run per value, e.g. --iou-threshold=0.5,0.75,0.9'
                              + default_note(d.iou_thresholds))
    filters.add_argument('--min-timesteps-filter', dest='apply_min_timesteps_filter',
                         action=argparse.BooleanOptionalAction, default=d.apply_min_timesteps_filter,
                         help='Apply the minimum-timesteps filter')
    filters.add_argument('--min-timesteps', dest='min_timesteps_list', metavar='N', **list_opts,
                         help='Fires with fewer FEDS timesteps than the minimum fail the minimum-timesteps filter; '
                              'one run per value, e.g. --min-timesteps=2,4,6' + default_note(d.min_timesteps_list))
    filters.add_argument('--start-window-filter', dest='apply_start_window_filter',
                         action=argparse.BooleanOptionalAction, default=d.apply_start_window_filter,
                         help='Apply the start-window filter')
    filters.add_argument('--start-window-hours', dest='start_windows_hours', metavar='WINDOW', action='append',
                         nargs='+', default=None,
                         help='Fires whose first observation is outside [ignition + LOWER, ignition + UPPER] hours '
                              'fail the start-window filter; one run per window. Formats: '
                              "--start-window-hours -12 36 (repeatable), --start-window-hours='(-12,36),(-24,24)', "
                              "--start-window-hours='[(-12,36),(-24,24)]', --start-window-hours=-12:36,-24:24"
                              + default_note(d.start_windows_hours))

    stats = parser.add_argument_group('summary statistics')
    stats.add_argument('--sensitivity-thresholds', metavar='T', **list_opts,
                       help='IoU thresholds reported in the sensitivity table/plot'
                            + default_note(d.sensitivity_thresholds))
    stats.add_argument('--size-bins-acres', metavar='EDGE', **list_opts,
                       help='Fire size bin edges in acres (use inf for an unbounded last bin)'
                            + default_note(d.size_bins_acres))
    stats.add_argument('--duration-bins-days', metavar='EDGE', **list_opts,
                       help='Duration bin edges in days (use inf for an unbounded last bin)'
                            + default_note(d.duration_bins_days))

    run_group = parser.add_argument_group('execution')
    run_group.add_argument('--n-workers', type=int, default=d.n_workers,
                           help='Number of threads used to process fires')
    run_group.add_argument('--recompute', action='store_true', default=d.recompute,
                           help='Ignore cached per-fire results in --results-dir and recompute every fire')

    config = FilterConfig(**vars(parser.parse_args(args)))
    list_casts = {
        'iou_thresholds': ('--iou-threshold', float),
        'min_timesteps_list': ('--min-timesteps', int),
        'sensitivity_thresholds': ('--sensitivity-thresholds', float),
        'size_bins_acres': ('--size-bins-acres', float),
        'duration_bins_days': ('--duration-bins-days', float),
    }
    try:
        for attr, (option, cast) in list_casts.items():
            values = getattr(config, attr)
            setattr(config, attr, getattr(d, attr) if values is None else parse_number_list(values, cast, option))
        windows = config.start_windows_hours
        config.start_windows_hours = d.start_windows_hours if windows is None else parse_start_windows(windows)
    except ValueError as e:
        parser.error(str(e))
    return config


def print_table(title, df):
    print(f'\n{title}')
    print(df.to_string())


def run(config):
    """
    Run the full filtering workflow: compute per-fire statistics once, then for every combination of filter values
    apply the filters and save the run's report, decisions, and plots to its own folder.

    Args:
        config (FilterConfig): Filtering configuration.

    Returns:
        DataFrame: Runs index (one row per run, including runs from earlier invocations).
    """
    pd.set_option('display.width', 200)
    pd.set_option('display.max_columns', 40)
    os.makedirs(config.results_dir, exist_ok=True)
    run_settings = iter_run_settings(config)

    print('Configuration:')
    for key, value in vars(config).items():
        print(f'  {key}: {value}')
    print(f'  -> {len(run_settings)} run(s)')

    # Inputs
    firelist = load_firelist(config.firelist_paths)
    mtbs = load_mtbs(config.mtbs_path)
    fire_spread = load_fire_spread_times(config.fst_path)
    gpkg_index = index_gpkgs(config.feds_dir)
    cube_fids = list_cube_fids(config.cubes_dir)
    print(f'\n{len(cube_fids)} cubes found in {config.cubes_dir}; {len(gpkg_index)} FEDS GeoPackages; '
          f'{len(firelist)} fires in fire lists; {len(mtbs)} MTBS perimeters; {len(fire_spread)} fire spread times', flush=True)
    missing = {
        'MTBS perimeter': sum(fid not in mtbs.index for fid in cube_fids),
        'fire spread time': sum(fid not in fire_spread.index for fid in cube_fids),
        'FEDS GeoPackage': sum(fid not in gpkg_index for fid in cube_fids),
    }
    for what, n in missing.items():
        if n:
            print(f'Warning: {n} cube(s) have no {what}', flush=True)

    # Per-fire statistics (shared by all runs)
    fire_stats, _ = compute_fire_stats_all(config, firelist, gpkg_index, mtbs, cube_fids)
    print_table('Status', fire_stats['status'].value_counts().rename('fires'))
    if (fire_stats['error'].fillna('') != '').any():
        print_table('Fires with errors / warnings:',
                    fire_stats.loc[fire_stats['error'].fillna('') != '', ['Event_ID', 'status', 'error']])
    fires = prepare_fire_table(fire_stats, firelist, mtbs, fire_spread, config)

    # One run per combination of filter values
    rows = []
    for settings in run_settings:
        result = apply_filters(fires, settings)
        run_dir = os.path.join(config.results_dir, result.run_tag)
        os.makedirs(run_dir, exist_ok=True)

        tables = summary_tables(result)
        sensitivity = sensitivity_table(result, config.sensitivity_thresholds)
        report = build_run_report(result, tables, sensitivity)
        row = run_summary_row(result, settings, config, run_dir)
        saved = write_run_files(run_dir, settings, config, row, result, report)
        saved += make_all_plots(result, tables, sensitivity, settings, config, run_dir)
        saved += save_decisions(result, run_dir)
        rows.append(row)

        if len(run_settings) == 1:
            print('\n' + report)
            for path in saved:
                print(f'Saved {path}')
        else:
            counts = decision_counts(result)
            print(f'\n[{result.run_tag}] included {counts["n_included"]}, excluded {counts["n_excluded"]}, '
                  f'not evaluated {counts["n_not_evaluated"]} -> {run_dir}', flush=True)

    index_path, index = update_runs_index(config.results_dir, rows)
    run_tags = [row['run_tag'] for row in rows]
    print_table('Runs in this invocation',
                index[index['run_tag'].isin(run_tags)].drop(columns=['run_dir', 'cubes_dir', 'created']))
    print(f'\nSaved {index_path} ({len(index)} runs in total)')
    return index


def main():
    run(parse_args())


if __name__ == '__main__':
    main()
