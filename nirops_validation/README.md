# NIROPS comparisons of fire perimeters, fire lines and arrival times

Code to compare a fire spread product with airborne infrared observations of the
National Infrared Operations program (NIROPS). Three comparisons:

1. **Timestamped perimeters** against NIROPS perimeters, flight by flight.
2. **Fire lines** against NIROPS infrared heat polygons.
3. **Gridded time of arrival** against the outlines of the NIROPS perimeters.

The code comes from the validation of the GLOW fire perimeter product and takes generic
inputs.

## Layout

| Path | Content |
|---|---|
| `scripts/prep_nirops.py` | Consistency check of the raw NIROPS perimeters, cleaned set |
| `scripts/perimeters_12h.py` | Comparison 1, tables and figure |
| `scripts/fire_lines_heat.py` | Comparison 2, tables and figure |
| `scripts/toa.py` | Comparison 3, tables and figure |
| `utils/nirops.py` | NIROPS consistency check and reading |
| `utils/heat.py` | NIFC heat polygons: cleaning and flight time |
| `utils/matching.py` | Matching of NIROPS fires and heat mappings to the product's fires |
| `utils/pairing.py` | Pairing of flights with perimeters |
| `utils/perimeters.py` | IoU per flight, ratio to the final IoU, scores |
| `utils/lines.py` | Line length near heat, precision and recall |
| `utils/toa.py` | NIROPS outlines on the arrival time grid, cell differences |
| `utils/stats.py` | Bootstrap over whole fires |
| `utils/common.py` | Projection with geometry repair, reading of perimeters, run record |
| `utils/figures.py` | The three figures |

Each script writes into a new output folder and stops if the folder exists. Each writes a
`run_meta.json` with its arguments, inputs, time and, when the code lies in a git
checkout, its commit. Run
`python scripts/<script>.py --help` for all arguments.

## Installation

```bash
conda env create -f environment.yml
conda activate nirops_validation
```

## Data

- **NIROPS perimeters**, 2020 to 2024 (Magstadt et al.), as a shapefile with the columns
  `Incident_C` (fire ID) and `UTC` (flight time).
- **NIFC Public Event Data Archive** of the year of interest (file geodatabase
  `Public_EventDataArchive_<year>.gdb`), for the heat polygons. The comparison was run
  on 2018.

## Inputs from the compared product

Column names are arguments (`--fire_col`, `--time_col`, `--type_col`), so files need no
renaming. Any vector format geopandas reads works.

| Input | Used by | Content |
|---|---|---|
| Perimeters | all three comparisons | One row per perimeter: fire ID, time (UTC or with time zone), polygon |
| Fire lines | `fire_lines_heat.py` | One row per line: fire ID, time, line type (any labels), line geometry |
| Arrival time raster | `toa.py` | GeoTIFF, band 1: arrival time in hours since `--epoch` (UTC), NaN or nodata where unburned. Projected CRS with square cells |

A fire's last perimeter is taken as its final perimeter, and its first and last
perimeter times as its start and end.

Fire line times must equal the time of a perimeter of the same fire. Fire lines are
taken to lie on the outer line of that perimeter, within `--on_perimeter_m` (default
1 m). The part of the outer line outside a line type is that type's baseline.

The arrival time raster can hold several fires. For each matched fire, only the cells
inside its final perimeter are used. Float32 hours since 1970 round to about two
minutes. Store the raster as float64, or choose an epoch near the fires.

## Method

### NIROPS preprocessing (`prep_nirops.py`)

A perimeter is flagged when more than 5 % of its area lies outside the next perimeter of
the same fire, with the next perimeter buffered by 150 m. Flagged perimeters are
dropped. Fires listed in `utils/nirops.EXCLUDED_FIRES` were removed after a visual check
of the flagged perimeters and are dropped too (`--no_exclusions` keeps them).

### Matching

Each NIROPS fire is a reference with its last perimeter as geometry and its first
flight as start. Its candidates are the product's fires that overlap it by at least 1 %
of its area, start at most 10 days after its first flight, and end no earlier than 2 days
before it. The candidate with the highest IoU of the final perimeters is its match, kept at an
IoU of at least 0.7. The last NIROPS perimeter and the product's last perimeter of each
fire are left out of the flight comparisons, since the fires were matched on them.

### Pairing of flights and perimeters

A flight pairs with a perimeter of time t when the flight falls between t − 1 h and
t + 1.5 h. When several flights fall in one window, the earliest is kept. For 12-hourly
VIIRS perimeters at 13:30 and 01:30 local solar time, the windows are 12:30 to 15:00 and
00:30 to 03:00. Other schedules set the window with `--window_hr START END`. When
perimeters lie closer together than the window length, a flight can pair with two
perimeters.

### Comparison 1: perimeters (`perimeters_12h.py`)

Per flight: the IoU of the NIROPS perimeter and the paired perimeter, both areas and
their intersection. The ratio of the flight IoU to the fire's final IoU (the match IoU)
shows how much of the final agreement holds at the flight. The growth stage is the NIROPS
area at the flight over the final NIROPS area.

Scores (`scores.csv`):
- per fire the median IoU over its flights, then the median and IQR across fires;
- the IoU over flights weighted by the NIROPS area;
- commission error, omission error and relative bias, pooled over flights;
- the ratio, as median per fire, then median and IQR across fires.

Intervals are 95 % bootstrap intervals over whole fires (1000 draws, seed 0).

Figure `fig_ratio`: (a) median ratio per fire, (b) ratio per flight against the growth
stage, with the median and IQR per growth stage class.

### Comparison 2: fire lines against heat (`fire_lines_heat.py`)

Heat polygons: the categories `IR Intense Heat` and `IR Scattered Heat`. Polygons
without an `IRWINID` or a `PolygonDateTime` are dropped, and exact duplicates are kept
once.

`PolygonDateTime` holds two kinds of time stamp. A stamp with seconds is UTC. A stamp
without seconds is local clock time in the incident's time zone, unless that puts the
flight after the polygon's `CreateDate`, in which case it is read as UTC. The time zone
comes from the state of the polygon's `UnitID` (`utils/heat.STATE_TZ`, the states of
the 2018 incidents; add states for other years).

Each incident and time stamp is matched to the product's fire that burns at the flight
time and holds the largest share of the heat area in its final perimeter, kept when that
share is at least 0.5. It is paired with a perimeter of that fire by the window rule and,
separately, by the nearest perimeter in time. Stamps of one fire and flight form one
mapping.

Per mapping, in a local equal-area projection, the heat polygons are merged and buffered
by 375 m (one VIIRS pixel at nadir), and the length of each line inside that zone is
measured.
- Precision of a line type: the share of its length near heat.
- Recall: the share of the perimeter's outer line near heat that lies on the line.
- Chance levels are those of a line drawn at random on the perimeter: precision is the
  share of the whole outer line near heat, recall the line's length over the outer
  line's length.

Values are pooled over mappings and given per fire. Intense heat alone is scored the
same way (zone `intense` in `summary.csv`). `intense_test.csv` reports whether it changes
a pooled share by at least 0.1 or the order of the line types.

Figure `fig_heat_pr`: precision and recall per line type and pairing rule. Bars are
pooled values. Dots and whiskers are the median and IQR over fires, or each fire's value
when a rule has five fires or fewer. Dashed lines are the chance levels.

### Comparison 3: gridded time of arrival (`toa.py`)

For each kept fire, each NIROPS perimeter except the last contributes its one-cell
outline on the raster grid. The earliest perimeter wins where outlines overlap.
ΔTOA = product − NIROPS in hours on outline cells where the product has a time. Negative
means the product is earlier.

The spread rate of a cell is its distance to the previous NIROPS perimeter over the time
between the two flights. It is undefined on the first perimeter's outline. Three nested
cell sets are scored: all cells, cells spreading at least 31.25 m/h (one 375 m VIIRS
pixel per 12 h), and the fastest third of the cells with a spread rate.

Scores: per fire the median ΔTOA and the shares of cells within ±12 h and ±24 h. Across
fires: median and IQR of these, with a bootstrap interval of the median ΔTOA.

Figure `fig_toa`: (a to c) NIROPS arrival time, the product's arrival time and their
difference for `--example_fire`; (d) median ΔTOA per fire; (e) share of a fire's cells
within ±x h, median and IQR over fires, for the three cell sets.

## Example

```bash
python scripts/prep_nirops.py --shapefile NIROPS_2020_2024_R1_R6.shp --out_dir out/nirops
python scripts/perimeters_12h.py --perims perims.gpkg --nirops out/nirops/nirops_cleaned.gpkg \
    --fire_col fire --time_col time --out_dir out/perimeters
python scripts/fire_lines_heat.py --gdb Public_EventDataArchive_2018.gdb --perims perims.gpkg \
    --lines lines.gpkg --fire_col fire --time_col time --type_col kind --out_dir out/lines
python scripts/toa.py --toa arrival.tif --epoch 2020-01-01 --perims perims.gpkg \
    --nirops out/nirops/nirops_cleaned.gpkg --fire_col fire --time_col time \
    --example_fire <NIROPS fire ID> --out_dir out/toa
```

All areas, IoU and matching use the equal-area CRS of `--crs` (default EPSG:5070,
CONUS Albers).
