#!/usr/bin/env python3
"""
Timestamped perimeters of a product against NIROPS flights.

Each NIROPS fire is matched to the product fire with the highest IoU on the final
perimeters, kept at an IoU of at least 0.7 (utils.matching). Its flights pair with the
fire's perimeters by the window rule (utils.pairing); each fire's last NIROPS perimeter
and last product perimeter are left out. Scores in utils.perimeters.

Writes into a new --out_dir: fire_matches.csv (all NIROPS fires with a candidate),
pairs.csv (one row per flight), fires.csv (per NIROPS fire), ratio_classes.csv,
scores.csv, fig_ratio.png/.pdf and run_meta.json.

Usage::

    python scripts/perimeters_12h.py --perims perimeters.gpkg --nirops nirops_cleaned.gpkg \
        --out_dir <new folder> [--fire_col fire_id] [--time_col time_utc]
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from utils import figures, perimeters, stats  # noqa: E402
from utils.common import (fire_extents, new_out_dir, read_perimeters,  # noqa: E402
                          write_run_meta)
from utils.matching import MATCH_CONFIG, match_fires  # noqa: E402
from utils.nirops import NIROPS_ID_COL, read_cleaned  # noqa: E402
from utils.pairing import PAIRING_CONFIG  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--perims', required=True, help='timestamped perimeters of the product')
    ap.add_argument('--nirops', required=True, help='nirops_cleaned.gpkg of prep_nirops.py')
    ap.add_argument('--out_dir', required=True)
    ap.add_argument('--fire_col', default='fire_id')
    ap.add_argument('--time_col', default='time_utc')
    ap.add_argument('--crs', default='EPSG:5070', help='equal-area CRS (metres)')
    ap.add_argument('--window_hr', type=float, nargs=2, default=PAIRING_CONFIG['window_hr'],
                    metavar=('START', 'END'), help='window around a perimeter time (hours)')
    ap.add_argument('--iou_min', type=float, default=MATCH_CONFIG['iou_min'])
    ap.add_argument('--n_boot', type=int, default=stats.N_BOOT)
    args = ap.parse_args(argv)
    new_out_dir(args.out_dir)
    match_cfg = dict(MATCH_CONFIG, iou_min=args.iou_min)
    pair_cfg = dict(PAIRING_CONFIG, window_hr=tuple(args.window_hr))

    nirops = read_cleaned(args.nirops, args.crs)
    perims = read_perimeters(args.perims, args.fire_col, args.time_col, args.crs)
    matches = match_fires(nirops, fire_extents(perims), match_cfg)
    kept = matches[matches['kept']]
    pairs = perimeters.flight_pairs(nirops, kept, perims, pair_cfg)
    if pairs.empty:
        sys.exit('no flight paired with a perimeter')
    pairs = perimeters.add_ratio(pairs, kept, nirops)
    s = perimeters.scores(pairs, n_nirops_fires=int(nirops[NIROPS_ID_COL].nunique()),
                          n_kept=len(kept), n_boot=args.n_boot)
    classes = perimeters.ratio_classes(pairs)

    matches.to_csv(os.path.join(args.out_dir, 'fire_matches.csv'), index=False)
    pairs.to_csv(os.path.join(args.out_dir, 'pairs.csv'), index=False)
    perimeters.fire_table(pairs).to_csv(os.path.join(args.out_dir, 'fires.csv'))
    classes.to_csv(os.path.join(args.out_dir, 'ratio_classes.csv'), index=False)
    pd.DataFrame([s]).to_csv(os.path.join(args.out_dir, 'scores.csv'), index=False)
    figures.fig_ratio(pairs, classes, os.path.join(args.out_dir, 'fig_ratio'))
    write_run_meta(args.out_dir, __file__, [args.perims, args.nirops],
                   dict(vars(args), matching=match_cfg, pairing=pair_cfg, seed=stats.SEED))
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in s.items()})


if __name__ == '__main__':
    main()
