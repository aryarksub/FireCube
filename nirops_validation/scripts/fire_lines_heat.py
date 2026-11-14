#!/usr/bin/env python3
"""
Fire lines of a product against NIROPS infrared heat of the NIFC event data archive.

Heat polygons are cleaned and given a flight time (utils.heat), matched to the product
fire that holds most of their heat area and burns at the flight time
(utils.matching.match_heat), and paired with a perimeter of that fire by the window rule
and the nearest perimeter. Line shares near heat, precision and recall in utils.lines.

Writes into a new --out_dir: heat_stamps.csv (one row per incident and time stamp),
heat_incidents.csv, mappings.csv (line lengths per mapping, rule and zone),
summary.csv, intense_test.csv, precision_recall.csv, chance_levels.csv,
fig_heat_pr.png/.pdf and run_meta.json.

Usage::

    python scripts/fire_lines_heat.py --gdb Public_EventDataArchive_2018.gdb \
        --perims perimeters.gpkg --lines lines.gpkg --out_dir <new folder>
"""
import argparse
import os
import sys

import geopandas as gpd
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from utils import figures, heat, lines  # noqa: E402
from utils.common import (fire_extents, new_out_dir, read_perimeters,  # noqa: E402
                          to_crs_valid, write_run_meta)
from utils.matching import MIN_HEAT_SHARE, match_heat  # noqa: E402
from utils.pairing import PAIRING_CONFIG  # noqa: E402


def read_lines(path, fire_col, time_col, type_col):
    """Fire lines renamed to fire_id, time_utc and line_type, in EPSG:4326."""
    gdf = gpd.read_file(path)
    for c in (fire_col, time_col, type_col):
        if c not in gdf.columns:
            raise KeyError(f'{path} has no column {c!r}; columns: {list(gdf.columns)}')
    gdf = gdf.rename(columns={fire_col: 'fire_id', time_col: 'time_utc',
                              type_col: 'line_type'})
    gdf['fire_id'] = gdf['fire_id'].astype(str)
    gdf['time_utc'] = pd.to_datetime(gdf['time_utc'], utc=True)
    gdf['line_type'] = gdf['line_type'].astype(str)
    return gdf[['fire_id', 'time_utc', 'line_type', 'geometry']].to_crs(4326)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--gdb', required=True, help='NIFC event data archive of one year')
    ap.add_argument('--layer', help='polygon layer (default: the Event_Polygon layer)')
    ap.add_argument('--perims', required=True, help='timestamped perimeters of the product')
    ap.add_argument('--lines', required=True, help='fire lines of the product')
    ap.add_argument('--out_dir', required=True)
    ap.add_argument('--fire_col', default='fire_id')
    ap.add_argument('--time_col', default='time_utc')
    ap.add_argument('--type_col', default='line_type')
    ap.add_argument('--crs', default='EPSG:5070', help='equal-area CRS (metres)')
    ap.add_argument('--window_hr', type=float, nargs=2, default=PAIRING_CONFIG['window_hr'],
                    metavar=('START', 'END'))
    ap.add_argument('--min_heat_share', type=float, default=MIN_HEAT_SHARE)
    ap.add_argument('--near_m', type=float, default=lines.NEAR_M)
    ap.add_argument('--on_perimeter_m', type=float, default=lines.ON_PERIMETER_M)
    args = ap.parse_args(argv)
    new_out_dir(args.out_dir)
    pair_cfg = dict(PAIRING_CONFIG, window_hr=tuple(args.window_hr))

    polys, report = heat.read_heat(args.gdb, args.layer)
    stamps = heat.stamp_table(polys)
    incidents = heat.incident_table(stamps)
    perims = read_perimeters(args.perims, args.fire_col, args.time_col, args.crs)
    fires = fire_extents(perims)
    st = to_crs_valid(stamps, args.crs, 'heat stamps')
    table = stamps.drop(columns='geometry').join(match_heat(st, fires, args.min_heat_share))
    table = table.join(lines.pair_stamps(table, perims, pair_cfg))
    g = table.groupby('irwin_id')
    incidents['n_matched'] = g['fire_id'].count()
    incidents['fires'] = g['fire_id'].agg(lambda s: ' '.join(sorted(set(s.dropna()))))
    incidents['n_window'] = g['step_window'].count()
    incidents['n_nearest'] = g['step_nearest'].count()

    maps = lines.mapping_table(table, polys)
    if maps.empty:
        sys.exit('no heat mapping matched to a fire of the product')
    fl = read_lines(args.lines, args.fire_col, args.time_col, args.type_col)
    lengths = lines.mapping_lengths(maps, fires, perims.to_crs(4326), fl,
                                    args.near_m, args.on_perimeter_m)
    summary = lines.summarize(lengths)
    test = lines.intense_test(summary, lines.line_types_of(lengths))
    pr = lines.precision_recall(lengths)
    chance = lines.chance_levels(lengths)

    table.to_csv(os.path.join(args.out_dir, 'heat_stamps.csv'), index=False)
    incidents.to_csv(os.path.join(args.out_dir, 'heat_incidents.csv'))
    lengths.to_csv(os.path.join(args.out_dir, 'mappings.csv'), index=False)
    summary.to_csv(os.path.join(args.out_dir, 'summary.csv'), index=False)
    test.to_csv(os.path.join(args.out_dir, 'intense_test.csv'), index=False)
    pr.to_csv(os.path.join(args.out_dir, 'precision_recall.csv'), index=False)
    chance.to_csv(os.path.join(args.out_dir, 'chance_levels.csv'), index=False)
    figures.fig_heat_pr(pr, chance, lines.per_fire_values(lengths),
                        os.path.join(args.out_dir, 'fig_heat_pr'))
    write_run_meta(args.out_dir, __file__, [args.gdb, args.perims, args.lines],
                   dict(vars(args), pairing=pair_cfg, cleaning=report))
    print(report)
    print(pr.round(3).to_string())


if __name__ == '__main__':
    main()
