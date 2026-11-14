# fst_st / fst_ed: revised active fire-spread window for FEDS-MTBS

## Motivation

The FEDS-MTBS dataset (`fireslist2012-2024.csv`) reports `tst`/`ted`, the first
and last 12-hourly time steps at which each fire was tracked. `tst` is anchored
to the MTBS-reported ignition date, and `ted` is the last step before 5
consecutive days without any VIIRS active-fire detection. Two things make
these a poor proxy for the *active fire-spread* period:

1. **Sporadic static hotspots.** A handful of VIIRS detections near the
   MTBS-reported ignition point are sometimes non-vegetation, non-spreading
   sources (e.g. flares, industrial heat, agricultural test burns) that get
   attributed to the fire object but sit dormant for days to weeks before the
   real fire ignites and spreads.
2. **Long tails of negligible growth.** Many fires keep a few smoldering /
   residual detections for days to weeks after essentially all of the final
   burned area has already accumulated, inflating the nominal duration.

`fst_st` and `fst_ed` are a revised start/end computed directly from each
fire's `perimeter` time series (`t`, `farea`) in the per-fire geopackages,
designed so that:

- `fst_st` marks the last quiet time step immediately before real, sustained
  areal growth begins (excluding sporadic pre-ignition blips).
- `fst_ed` marks the time step at which the fire is judged to have
  effectively stopped growing (a sustained near-flat period once most of the
  final burned area has already accumulated), rather than the much later
  point at which VIIRS detections finally cease entirely.

Algorithm and code: [`fst_algorithm.py`](fst_algorithm.py). Full-dataset driver:
[`compute_fst_all.py`](compute_fst_all.py). Output:
`ProjectData/FEDS25MTBS/fireslist2012-2024_fst.csv`.

**Important data-quality note:** the algorithm works entirely off the
cumulative burned-area column (`farea`), never off the raw new-pixel count
(`n_newpixels`). Some time steps report new VIIRS pixel detections that add
*zero* actual area — duplicate or edge-pixel re-detections already inside the
mapped perimeter, and occasionally pure floating-point noise (recomputed
polygon areas are not always bit-identical across steps even with no real
pixel change, at the ~1e-10 absolute / ~1e-16 relative level). Using
`n_newpixels` as the "is this fire active" signal was tried first and produced
two classes of errors: a step could look "active" while contributing nothing
to real spread, or a genuinely flat run could look "broken up" by a stray
zero-area detection and never get recognized as flat at all. Both are fixed
by working from `farea` increments directly, with a tiny relative noise floor
(`AREA_NOISE_REL`, 1e-9) to reject the floating-point-noise case.

## Algorithm

### fst_st (start)

The key design goal is to **never discard real fire growth, however small or
slow**, and to only exclude detections that are truly isolated (a single
active time step, followed by a long silence, unrelated to the fire's actual
build-up).

A time step is "active" if it strictly increased cumulative area (above the
noise floor). The perimeter series is walked forward as a sequence of
"episodes" — runs of activity separated by gaps of `>= GAP_STEPS` (6 half-day
steps = 3 days) with no area increase. Short gaps (< 3 days) inside an episode
are tolerated, since VIIRS day/night overpass effects and brief lulls are
normal even in an actively spreading fire.

An episode is discarded as a **sporadic blip** — and the search continues past
it — only if **all** of the following hold:

- it consists of a **single** active time step (no sustained growth: real
  spread almost always shows up as 2+ consecutive/near-consecutive growth
  events, not one isolated jump);
- it is followed by a dead gap of `>= 3 days` with no further area increase;
- something real **resumes** after that gap (if the gap runs to the end of
  the record instead, this is simply the whole fire, not a false start, and is
  kept as-is);
- the blip alone accounts for **< 50%** of the fire's final burned area (a
  safety valve — if a single overpass already captured a large share of the
  final size, it is real growth, not a trivial artifact, regardless of the
  silence that follows).

Any episode with **2 or more active steps is never discarded**, no matter how
long a silence follows it — this is what protects genuine slow, small, or
paused fire growth from being misread as noise.

The first episode that is *not* discarded marks the real ignition. `fst_st` is
set to **one time step before** that episode begins (the last still-quiet
reading), i.e. the boundary right before real areal expansion starts, rather
than the reading at which growth is already underway. If the accepted episode
starts at the very first recorded time step, `fst_st = tst` (nothing to move
back into).

Multiple sporadic episodes in sequence (e.g. two unrelated blips before the
real ignition) are handled iteratively — each is tested and skipped in turn.

### fst_ed (end)

Primary rule: if cumulative burned area has already reached
`AREA_FRAC_STOP_GATE` (90%) of the final size and then grows by no more than
`AREA_FRAC_STEP_END` (1% of the final size) per step for `>= GAP_STEPS_END`
(6) consecutive steps, the fire is assumed to have effectively stopped, and
`fst_ed` is placed at **the beginning of that near-flat period** — the last
time step of real growth is still excluded, `fst_ed` sits one step later, at
the first reading that shows no further meaningful change (symmetric to how
`fst_st` sits one step before real growth begins). The 1%-per-step allowance
(rather than requiring exactly zero growth) absorbs both genuine slow
trickle-growth and any residual zero/near-zero noise, and was chosen over a
strict "== 0" rule specifically because a strict rule is fragile to the
zero-area-pixel artifact described above. If the fire stalls more than once
after crossing the 90% gate (rare), the **last** such qualifying period is
used, since an earlier one followed by renewed growth means the fire had not
actually stopped yet.

If no such near-flat run exists (e.g. a fire that keeps growing at a
meaningful rate right up to its last recorded step), `fst_ed` falls back to
the first time cumulative area reaches 99% of the final size — this is a
narrow fallback now, since the 90%-gate rule catches essentially every fire
with a materially flat tail.

Because `farea` is monotonic, both rules only ever look *forward* for the
earliest (or, for the near-flat-run rule, the last-starting) qualifying
point — no need to reconsider once a rule fires.

### Parameters

| Name | Value | Meaning |
|---|---|---|
| `GAP_STEPS` | 6 (3 days) | min. consecutive non-growing steps that ends a growth "episode" (start side) |
| `AREA_FRAC_GUARD` | 0.50 | a single-step episode is kept (not discarded) if it alone reaches >= 50% of final area |
| `AREA_FRAC_STOP_GATE` | 0.90 | a near-flat run only counts as "the fire has stopped" if it starts at >= 90% of final area |
| `GAP_STEPS_END` | 6 (3 days) | min. consecutive near-flat run to call the fire "stopped" |
| `AREA_FRAC_STEP_END` | 0.01 | a step counts as "near flat" if it grows by at most this fraction of the final area |
| `AREA_FRAC_END` | 0.01 | fallback only: first step reaching >= 99% of final area |
| `AREA_NOISE_REL` | 1e-9 | floor below which a `farea` increment is treated as floating-point noise, not real growth |

`AREA_FRAC_STOP_GATE` was checked against a case (KS 2015) whose sole
plateau sits at 87.3% of final area, just under the 90% gate; the gate was
kept at 90% deliberately — that fire has a single very large single-detection
jump followed by a long silence, and is exactly the kind of ambiguous case the
50%-guard on the start side is also designed to leave alone rather than trim
aggressively.

## Validation on example fires

Three figures in `figures_fst/` walk through cases against the burned-area
time series, with `tst`/`ted` (gray dashed) and `fst_st`/`fst_ed` (teal/orange
solid) marked:

- **`example_fires_fst.png`**: a single static blip weeks before real ignition
  (IL 2014, FL 2012); a fire with genuine multi-step early growth that must
  *not* be trimmed despite a week-long lull (OK 2017); a blip followed by an
  explosive run (OR 2020); a clean fire with a flat tail at the end (WA 2012).
- **`edge_case_fires_fst.png`**: sequential isolated blips before ignition
  (AK 2022, FL 2012); a degenerate fire that is a single 12-hour interval
  (WA 2012); an Alaska megafire whose real 2-step start is correctly kept
  despite a 12.5-day *mid-fire* lull well after ignition (AK 2013); and a
  guard-valve case where a single detection already captures 87% of the final
  size and is correctly kept as the real start rather than discarded (KS 2015).
- **`top10_no_growth_fires.png`**: the 10 fires (by raw count) with the most
  flat/no-growth time steps within their original `[tst, ted]` window —
  mostly long-duration, episodic western wildfires (Saddleridge, Silverado,
  Cascade, Lions, Columbus, ...) that grow in bursts separated by
  weather-driven lulls. This gallery is what surfaced the zero-area-pixel
  artifact described above: several of these fires have long, perfectly flat
  tails that were originally missed by a raw-pixel-count flatness check
  because a handful of zero-area "new pixel" detections were scattered through
  the tail. `fst_ed` now lands right where each curve visibly flattens.
  Reproduce with `plot_top_no_growth_fires.py`.

## Comparison with the original tst / ted (n = 7,739 fires)

Full numbers in [`figures_fst/fst_stats_summary.txt`](figures_fst/fst_stats_summary.txt);
distributions in [`figures_fst/fst_summary_stats.png`](figures_fst/fst_summary_stats.png).
Reproduce with `fst_stats.py`.

**Start (tst -> fst_st):**
- 364 fires (4.7%) had their start trimmed — i.e., had a genuine sporadic
  pre-ignition blip (24 of these had *two* separate blip episodes removed).
  This is intentionally a small fraction: the algorithm is conservative by
  design and only acts on unambiguous isolated detections.
- 6,463 time steps (12h; 5.2% of all 124,100 time steps in the dataset) and
  54,495 cumulative VIIRS "hotspot" pixel-steps (2.3% of all pixels) were
  excluded from the pre-ignition phase across all fires.
- Among trimmed fires: median start shift = 7.0 days (mean 8.9, max 31 days);
  median 14 time steps removed; at the moment of `fst_st` the excluded
  pre-phase had accumulated a median of 5.8% of the fire's final area (mean
  13.1%, reflecting the 50%-guard cases where a legitimately large chunk of
  area was kept rather than discarded).

**End (fst_ed -> ted):**
- 3,500 fires (45.2%) had their end trimmed — much more common than start
  trimming, since long low-activity tails near fire completion are the norm,
  not the exception.
- 26,281 time steps (21.2% of all time steps) and 92,053 cumulative
  pixel-steps (3.9% of all pixels) were excluded from the negligible-growth
  tail across all fires. Both figures rose substantially once the algorithm
  was switched from a raw-pixel-count to an area-based, 1%-per-step-relaxed
  flatness check (see the data-quality note above) — the earlier, stricter
  version was systematically under-trimming fires whose flat tail happened to
  contain a few zero-area "new pixel" detections.
- Among trimmed fires: median end shift = 1.0 day (mean 3.8, max 78.0 days);
  median 2 time steps removed.
- The 90%-gate near-flat-run rule fires for the large majority of these cases
  rather than the 99% fallback, which is *why* the maximum single-fire shift
  is smaller (78.0 days) than a naive "first crossing of 99%" rule would give
  for the most extreme fires: a rule that only requires exactly zero growth
  can be defeated by a fire that trickles out tiny amounts of real area
  indefinitely; requiring a genuine, sustained (>= 6-step) near-stoppage is a
  more robust definition of "the fire is done."

**Duration:**
- Original mean fire duration: 7.52 days (median 1.50).
- Revised mean fire duration: 5.40 days (median 1.50) — a 28.1% reduction in
  aggregate active-spread time across the dataset (the median is unchanged
  because more than half of all fires are untouched at both ends).

**Overlap:** 51.9% of fires are unchanged at both ends; 43.4% have only the
end trimmed; 2.9% only the start; 1.9% both.

**By `Incid_Type`:** Wildfires are far more likely to have their *end*
trimmed (62.7% vs 17.3% for Prescribed Fire) — consistent with wildfires
having longer residual/smoldering tails, while prescribed burns are typically
short, deliberately-timed, and end cleanly. Start-trimming rates are broadly
similar across types (3.7-7.6%), consistent with sporadic pre-ignition blips
being a satellite-detection artifact independent of fire management type.

## Output file

`ProjectData/FEDS25MTBS/fireslist2012-2024_fst.csv` contains all original
columns from `fireslist2012-2024.csv` plus:

| Column | Description |
|---|---|
| `fst_st`, `fst_ed` | revised start/end timestamps |
| `orig_duration_days`, `fst_duration_days` | `ted-tst` and `fst_ed-fst_st` in days |
| `start_shift_days`, `end_shift_days` | `fst_st-tst` and `ted-fst_ed` in days |
| `n_steps` | total 12-hourly steps in the fire's perimeter record |
| `n_skips_start` | number of sporadic blip episodes excluded before `fst_st` |
| `n_steps_removed_start`, `n_steps_removed_end` | steps trimmed at each end |
| `n_pixels_total` | final cumulative VIIRS pixel count |
| `n_pixels_excluded_start`, `n_pixels_excluded_end` | cumulative pixels excluded at each end |
| `farea_frac_at_fst_st`, `farea_frac_at_fst_ed` | fraction of final burned area present at `fst_st`/`fst_ed` |
