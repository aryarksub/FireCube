#!/usr/bin/env python3
"""
Consistency check of the raw NIROPS perimeters and the cleaned set.

Flags a perimeter when more than --tolerance_pct of its area lies outside the next
perimeter of the same fire buffered by --buffer_m, and drops the flagged perimeters
and the fires of utils.nirops.EXCLUDED_FIRES.

Writes into a new --out_dir: nirops_cleaned.gpkg, nirops_flagged.gpkg,
consistency_check.csv (one row per perimeter) and run_meta.json.

Usage::

    python scripts/prep_nirops.py --shapefile NIROPS_2020_2024_R1_R6.shp --out_dir <new folder>
"""
import argparse
import os
import sys

import geopandas as gpd
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from utils import nirops  # noqa: E402
from utils.common import new_out_dir, write_run_meta  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--shapefile', required=True, help='raw NIROPS perimeters')
    ap.add_argument('--out_dir', required=True)
    ap.add_argument('--crs', default='EPSG:5070', help='equal-area CRS (metres)')
    ap.add_argument('--tolerance_pct', type=float, default=nirops.TOLERANCE_PCT)
    ap.add_argument('--buffer_m', type=float, default=nirops.BUFFER_M)
    ap.add_argument('--no_exclusions', action='store_true',
                    help='keep the fires of EXCLUDED_FIRES')
    args = ap.parse_args(argv)
    new_out_dir(args.out_dir)
    gdf = gpd.read_file(args.shapefile).to_crs(args.crs)
    gdf['_dt'] = pd.to_datetime(gdf[nirops.NIROPS_DT_COL], errors='coerce', utc=True)
    check = nirops.consistency_check(gdf, args.tolerance_pct, args.buffer_m)
    excluded = () if args.no_exclusions else nirops.EXCLUDED_FIRES
    cleaned = nirops.clean(gdf, check, excluded)
    flagged = gdf.loc[check.loc[check['flagged'], 'orig_idx']]
    flagged.drop(columns='_dt').to_file(os.path.join(args.out_dir, 'nirops_flagged.gpkg'))
    cleaned.drop(columns='_dt').to_file(os.path.join(args.out_dir, 'nirops_cleaned.gpkg'))
    check.to_csv(os.path.join(args.out_dir, 'consistency_check.csv'), index=False)
    write_run_meta(args.out_dir, __file__, [args.shapefile],
                   dict(vars(args), excluded_fires=list(excluded)))
    print(f'fires {check[nirops.NIROPS_ID_COL].nunique()}, perimeters {len(check)}, '
          f'flagged {int(check["flagged"].sum())}; cleaned: {len(cleaned)} perimeters of '
          f'{cleaned[nirops.NIROPS_ID_COL].nunique()} fires')


if __name__ == '__main__':
    main()
