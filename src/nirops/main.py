"""
How accurate are the FEDS steps of PyroStack? Each FEDS step of every cube in --cubes-dir is compared with the closest
NIROPS IR perimeter (fire area, 2020-2024, cube layer fire_spread/farea.tif) and the closest NIFC IR heat flight (active
fireline, 2018, fire_spread/fline.tif) of the same fire. Fire matching: crosswalk.py; metrics: compare.py.

Outputs, in --results-dir (default output/nirops/<name of the cubes dir>):
  fire_area_steps.csv          one row per FEDS step of each fire matched to NIROPS: fire_id, fire_name,
                               nirops_incident, match, feds_time_utc, feds_area_km2, nirops_time_utc, delta_hr,
                               nirops_area_km2, iou, feds_in_nirops, nirops_in_feds, area_ratio
  fire_area_fires.csv          one row per fire: number of FEDS steps and compared steps, median of each metric
  fire_area_summary.csv        overall counts and medians over all compared steps and over the fires, one column per
                               --summary-delta-hr window (within_2h, within_4h, within_6h)
  active_fireline_steps.csv    as above for the 2018 fires with heat flights: ..., feds_fireline_km, heat_time_utc,
  active_fireline_fires.csv    delta_hr, heat_area_km2, precision, recall, precision_chance
  active_fireline_summary.csv
delta_hr is the observation time minus the FEDS step time. The metrics are filled for steps within the widest window
(|delta_hr| <= 6 h by default); the per-fire tables use the compared steps with |delta_hr| <= --max-delta-hr.

Usage (from the repository root):
    python src/nirops/main.py --cubes-dir output/cubes --n-workers 4
"""
import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# Allow running as a script (python src/nirops/main.py) as well as a module (python -m nirops.main)
if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
from tqdm import tqdm

from nirops import compare, crosswalk, reference, sources
from nirops.compare import AREA_METRICS, FIRELINE_METRICS
from nirops.config import NiropsConfig
from nirops.reference import ID_COL, TIME_COL

AREA_COLUMNS = ['fire_id', 'fire_name', 'nirops_incident', 'match', 'feds_time_utc', 'feds_area_km2',
                'nirops_time_utc', 'delta_hr', 'nirops_area_km2'] + AREA_METRICS
FIRELINE_COLUMNS = ['fire_id', 'fire_name', 'heat_incident', 'match', 'feds_time_utc', 'feds_fireline_km',
                    'heat_time_utc', 'delta_hr', 'heat_area_km2'] + FIRELINE_METRICS


def parse_args(args=None):
    """
    Parse command-line arguments into a NiropsConfig. Unspecified arguments keep the NiropsConfig defaults.

    Args:
        args (list, optional): Arguments to parse. Defaults to None (sys.argv).

    Returns:
        NiropsConfig: Validation configuration.
    """
    d = NiropsConfig()
    parser = argparse.ArgumentParser(description='Compare the FEDS steps of PyroStack cubes with NIROPS perimeters and '
                                                 'NIFC IR heat polygons.',
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('--cubes-dir', default=d.cubes_dir, help='Directory with one cube folder per fire')
    parser.add_argument('--results-dir', default=d.results_dir,
                        help='Output directory (default: output/nirops/<name of the cubes dir>)')
    parser.add_argument('--max-delta-hr', type=float, default=d.max_delta_hr,
                        help='A FEDS step is compared when the closest observation is at most this many hours away '
                             '(per-fire tables)')
    parser.add_argument('--summary-delta-hr', type=float, nargs='+', default=d.summary_delta_hr,
                        help='Time windows (hours) reported side by side in the summary tables')
    parser.add_argument('--mtbs-perimeters', dest='mtbs_path', default=d.mtbs_path,
                        help='MTBS final perimeters with irwinID (used for matching)')
    parser.add_argument('--nirops-shp', default=d.nirops_shp, help='NIROPS perimeters shapefile')
    parser.add_argument('--heat-gdb', default=d.heat_gdb, help='NIFC event data archive (2018) file geodatabase')
    parser.add_argument('--fids', nargs='+', default=None, help='Only these fire event IDs')
    parser.add_argument('--n-workers', type=int, default=d.n_workers, help='Number of threads')
    return NiropsConfig(**vars(parser.parse_args(args)))


def cube_spans(config, fids):
    """
    First and last FEDS step of every cube.

    Returns:
        tuple: (DataFrame fire_id, start_utc, end_utc; list of (fire_id, problem))
    """
    def span(fid):
        try:
            t = sources.read_cube_steps(os.path.join(config.cubes_dir, fid))['time_utc']
            return (fid, t.min(), t.max()) if len(t) else (fid, 'no FEDS step in fire_times.csv')
        except Exception as e:
            return fid, f'cannot read fire_times.csv: {type(e).__name__}: {e}'

    with ThreadPoolExecutor(max_workers=config.n_workers) as ex:
        results = list(tqdm(ex.map(span, fids), total=len(fids), desc='Reading cube times'))
    spans = pd.DataFrame([r for r in results if len(r) == 3], columns=['fire_id', 'start_utc', 'end_utc'])
    return spans, [r for r in results if len(r) == 2]


def write_tables(out_dir, name, rows, columns, id_columns, metrics, config, counts):
    """Write the step, fire and summary tables of one comparison; returns the summary table."""
    steps = pd.DataFrame(rows, columns=columns)
    steps[['delta_hr'] + metrics] = steps[['delta_hr'] + metrics].astype(float)
    fires = compare.fire_table(steps, id_columns, metrics, config.max_delta_hr)
    summary = compare.summary_table(steps, metrics, config.summary_delta_hr, counts)
    with np.errstate(invalid='ignore'):   # pandas casts the empty metric cells (NaN) when writing them
        steps.round(4).to_csv(os.path.join(out_dir, f'{name}_steps.csv'), index=False)
        fires.round(4).to_csv(os.path.join(out_dir, f'{name}_fires.csv'), index=False)
    summary.to_csv(os.path.join(out_dir, f'{name}_summary.csv'), index=False)
    return summary


def run(config):
    """
    Run the validation: match fires, compare every FEDS step of each matched fire, and write the tables.

    Args:
        config (NiropsConfig): Validation configuration.
    """
    out_dir = config.resolved_results_dir()
    os.makedirs(out_dir, exist_ok=True)
    print('Configuration:\n' + '\n'.join(f'  {k}: {v}' for k, v in vars(config).items()), flush=True)

    mtbs = sources.load_mtbs(config.mtbs_path, config.crs)
    fids = sources.list_cube_fids(config.cubes_dir)
    if config.fids:
        wanted = set(config.fids)
        fids = [f for f in fids if f in wanted]
    spans, problems = cube_spans(config, fids)
    extents = crosswalk.fire_extents(spans, mtbs)
    no_mtbs = sorted(set(spans['fire_id']) - set(extents['fire_id']))
    problems += [(f, 'no MTBS perimeter: cannot be matched') for f in no_mtbs]
    if extents.empty:
        raise SystemExit(f'No cube in {config.cubes_dir} with an MTBS perimeter')
    print(f'{len(fids)} cubes, {len(extents)} with an MTBS perimeter', flush=True)

    matches, nirops, rejected, n_flagged = crosswalk.match_nirops(config.nirops_shp, extents, mtbs, config.crs,
                                                                  config.n_workers)
    stamps = crosswalk.match_heat_stamps(reference.load_heat(config.heat_gdb, config.crs), extents, mtbs)
    stamps = stamps[stamps['fire_id'].notna()]
    match_of = matches.set_index('fire_id')

    def process(fid):
        area, fireline, notes = [], [], []
        name = mtbs.at[fid, 'Incid_Name']
        try:
            cube = sources.open_cube(os.path.join(config.cubes_dir, fid))
            if fid in match_of.index:
                m = match_of.loc[fid]
                meta = {'fire_id': fid, 'fire_name': name, 'nirops_incident': m['nirops_incident'],
                        'match': m['match']}
                nir = nirops[nirops[ID_COL] == m['nirops_incident']]
                area = [{**meta, **r} for r in compare.area_rows(cube, nir, TIME_COL, config.widest_delta_hr())]
            st = stamps[stamps['fire_id'] == fid]
            if len(st) and cube.fline_path is None:
                notes.append('no fline.tif: left out of the fireline comparison')
            elif len(st):
                meta = {'fire_id': fid, 'fire_name': name, 'heat_incident': '/'.join(sorted(set(st['name']))),
                        'match': '/'.join(sorted(set(st['match'])))}
                flights = st[['flight_utc', 'geometry']].dissolve('flight_utc').reset_index()
                fireline = [{**meta, **r} for r in compare.fireline_rows(cube, flights, config.near_m,
                                                                          config.widest_delta_hr())]
        except Exception as e:
            notes.append(f'skipped: {type(e).__name__}: {e}')
        return area, fireline, [(fid, n) for n in notes]

    work = sorted(set(matches['fire_id']) | set(stamps['fire_id']))
    with ThreadPoolExecutor(max_workers=config.n_workers) as ex:
        results = list(tqdm(ex.map(process, work), total=len(work), desc='Comparing fires'))
    problems += [p for _, _, notes in results for p in notes]

    ids = ['fire_name', 'nirops_incident', 'match']
    area_counts = {'fires matched to NIROPS by IRWIN ID': int((matches['match'] == 'irwin').sum()),
                   'fires matched to NIROPS by location': int((matches['match'] == 'location').sum())}
    area_summary = write_tables(out_dir, 'fire_area', [r for a, _, _ in results for r in a], AREA_COLUMNS, ids,
                                AREA_METRICS, config, area_counts)
    ids = ['fire_name', 'heat_incident', 'match']
    heat_counts = {'fires matched to 2018 heat flights': stamps['fire_id'].nunique()}
    heat_summary = write_tables(out_dir, 'active_fireline', [r for _, f, _ in results for r in f], FIRELINE_COLUMNS,
                                ids, FIRELINE_METRICS, config, heat_counts)

    print(f'\nFire area vs NIROPS perimeters ({n_flagged} NIROPS perimeters dropped by the consistency check)')
    print(area_summary.to_string(index=False))
    print('\nActive fireline vs NIFC IR heat polygons (2018)')
    print(heat_summary.to_string(index=False))
    for r in rejected.itertuples(index=False):
        problems.append((r.fire_id, f'IRWIN ID match with {r.nirops_incident} rejected: {r.reason}'))
    if problems:
        print(f'\nProblems ({len(problems)}):\n' + '\n'.join(f'  {fid}: {note}' for fid, note in problems))
    print(f'\nSaved results in {out_dir}')


def main():
    run(parse_args())


if __name__ == '__main__':
    main()
