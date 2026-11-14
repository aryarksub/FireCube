#!/usr/bin/env python3
"""
Gridded time of arrival of a product against NIROPS.

Fires: the NIROPS fires matched to a product fire with an IoU of at least 0.7 on the
final perimeters (utils.matching, as perimeters_12h.py). Cells: the outline cells of
every NIROPS perimeter of a fire except its last, on the grid of the product's arrival
time raster, inside the matched fire's final perimeter (utils.toa).

Per fire: number of cells, median ΔTOA and the shares of cells within ±12 h and ±24 h.
Across fires: median and IQR of the fire medians with a bootstrap interval over fires,
and median and IQR of the shares.

The raster holds the arrival time in hours since --epoch (UTC), band 1, in a projected
CRS with square cells. Store it as float64, or pick an epoch near the fires: float32
hours since 1970 carry about two minutes of rounding.

Writes into a new --out_dir: cells.parquet, fires.csv, scores.csv, fig_toa.png/.pdf
and run_meta.json.

Usage::

    python scripts/toa.py --toa arrival_hours.tif --epoch 2020-01-01 \
        --perims perimeters.gpkg --nirops nirops_cleaned.gpkg --example_fire <NIROPS ID> \
        --out_dir <new folder>
"""
import argparse
import os
import sys

import pandas as pd
import rasterio

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from utils import figures, stats, toa  # noqa: E402
from utils.common import (fire_extents, new_out_dir, read_perimeters,  # noqa: E402
                          write_run_meta)
from utils.matching import MATCH_CONFIG, match_fires  # noqa: E402
from utils.nirops import NIROPS_DT_COL, NIROPS_ID_COL, drop_last, read_cleaned  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--toa', required=True, help='arrival time raster (GeoTIFF)')
    ap.add_argument('--epoch', required=True, help='UTC time of 0 in the raster')
    ap.add_argument('--perims', required=True, help='timestamped perimeters of the product')
    ap.add_argument('--nirops', required=True, help='nirops_cleaned.gpkg of prep_nirops.py')
    ap.add_argument('--out_dir', required=True)
    ap.add_argument('--example_fire', required=True, help='NIROPS fire of the map panels')
    ap.add_argument('--fire_col', default='fire_id')
    ap.add_argument('--time_col', default='time_utc')
    ap.add_argument('--crs', default='EPSG:5070', help='equal-area CRS of the matching')
    ap.add_argument('--iou_min', type=float, default=MATCH_CONFIG['iou_min'])
    ap.add_argument('--n_boot', type=int, default=stats.N_BOOT)
    args = ap.parse_args(argv)
    new_out_dir(args.out_dir)
    match_cfg = dict(MATCH_CONFIG, iou_min=args.iou_min)
    epoch = pd.Timestamp(args.epoch, tz='UTC')

    nirops = read_cleaned(args.nirops, args.crs)
    perims = read_perimeters(args.perims, args.fire_col, args.time_col, args.crs)
    fires = fire_extents(perims)
    matches = match_fires(nirops, fires, match_cfg)
    kept = matches[matches['kept']]
    if args.example_fire not in set(kept['nirops_id']):
        sys.exit(f'example fire {args.example_fire} is not among the kept fires')
    detail = drop_last(nirops)
    parts, example = [], None
    with rasterio.open(args.toa) as src:
        if src.crs is None or not src.crs.is_projected:
            sys.exit(f'{args.toa} needs a projected CRS')
        nir_r = detail.to_crs(src.crs)
        fin_r = fires.set_index('fire_id').geometry.to_crs(src.crs)
        for m in kept.itertuples(index=False):
            nf = nir_r[nir_r[NIROPS_ID_COL] == m.nirops_id]
            if nf.empty:
                continue
            cells, rasters = toa.fire_cells(src, nf, fin_r.loc[m.fire_id], epoch)
            cells.insert(0, 'fire_id', m.fire_id)
            cells.insert(0, 'nirops_id', m.nirops_id)
            parts.append(cells)
            if m.nirops_id == args.example_fire:
                nf_sorted = nf.sort_values(NIROPS_DT_COL)
                example = dict(rasters, perims=nf_sorted,
                               t0=toa.hours_since(nf_sorted[NIROPS_DT_COL], epoch)[0])
    cells = pd.concat(parts, ignore_index=True)
    per_fire = toa.fire_stats(cells)
    s = toa.scores(per_fire, n_boot=args.n_boot)

    cells.to_parquet(os.path.join(args.out_dir, 'cells.parquet'), index=False)
    per_fire.to_csv(os.path.join(args.out_dir, 'fires.csv'))
    pd.DataFrame([s]).to_csv(os.path.join(args.out_dir, 'scores.csv'), index=False)
    figures.fig_toa(cells, example, os.path.join(args.out_dir, 'fig_toa'))
    write_run_meta(args.out_dir, __file__, [args.toa, args.perims, args.nirops],
                   dict(vars(args), matching=match_cfg, within_hr=list(toa.WITHIN_HR),
                        seed=stats.SEED))
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in s.items()})


if __name__ == '__main__':
    main()
