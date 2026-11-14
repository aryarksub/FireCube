import itertools
import os
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# Repository root (src/filter_v2/config.py -> repository root), used to anchor the default paths
REPO_ROOT = Path(__file__).resolve().parents[2]


@dataclass
class FilterConfig:
    """
    Configuration for filtering output cubes against MTBS. Each filter accepts a list of values; one run is made for
    every combination of the values of the enabled filters (see iter_run_settings).
    """
    # Paths
    cubes_dir: str = os.path.join(REPO_ROOT, 'output', 'cubes')
    feds_dir: str = os.path.join(REPO_ROOT, 'inputData', 'Full_FEDS')
    # Fire metadata; earlier files take precedence when a fire appears in more than one
    firelist_paths: list = field(default_factory=lambda: [
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024_withtype_no_fline_hawaii.csv'),
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024.csv'),
    ])
    # MTBS burned area boundaries (final perimeters and ignition dates) of the FEDS-MTBS fires. The file is a
    # GeoPackage despite its .geojson extension.
    mtbs_path: str = os.path.join(REPO_ROOT, 'inputData', 'fireslist_FEDS25MTBS_2012-2024.geojson')
    # FEDS fire spread start/end per fire (fst_st, fst_ed), used to refine the MTBS ignition date
    fst_path: str = os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024_fst.csv')
    results_dir: str = os.path.join(REPO_ROOT, 'output', 'filter_v2')

    # Filter 1: fires whose IoU between the cube's final fire area and the MTBS final perimeter is below the
    # threshold fail
    apply_iou_filter: bool = True
    iou_thresholds: list = field(default_factory=lambda: [0.5])
    # Filter 2: fires with fewer fire observations (FEDS timesteps) in the cube than the minimum fail
    apply_min_timesteps_filter: bool = True
    min_timesteps_list: list = field(default_factory=lambda: [2])
    # Filter 3: fires whose first cube fire observation is outside [ignition + lower, ignition + upper] (hours) fail,
    # where ignition is the MTBS ignition date refined with the FEDS spread start (see fire_data.estimate_ignition)
    apply_start_window_filter: bool = True
    start_windows_hours: list = field(default_factory=lambda: [(-12, 36)])

    # IoU thresholds reported in the sensitivity table/plot
    sensitivity_thresholds: list = field(default_factory=lambda: [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])

    # Number of threads used to process fires
    n_workers: int = 4
    # True: ignore cached per-fire results in results_dir and recompute every fire
    recompute: bool = False

    # Bins used for the summary statistics
    size_bins_acres: list = field(default_factory=lambda: [1000, 2500, 5000, 10000, 25000, 50000, 100000, np.inf])
    duration_bins_days: list = field(default_factory=lambda: [0, 1, 3, 7, 14, 30, np.inf])


@dataclass
class RunSettings:
    """
    Filter settings of a single run (one combination of filter values).
    """
    apply_iou_filter: bool
    iou_threshold: float
    apply_min_timesteps_filter: bool
    min_timesteps: int
    apply_start_window_filter: bool
    start_window_hours: tuple


def _unique(values):
    # Deduplicate while keeping the given order
    return list(dict.fromkeys(values))


def iter_run_settings(config):
    """
    Get the settings of every run: the Cartesian product of the values of the enabled filters. A disabled filter
    only contributes its first value (unused), so disabling a filter never multiplies the number of runs.

    Args:
        config (FilterConfig): Filtering configuration.

    Returns:
        list: List of RunSettings.
    """
    iou_values = _unique(config.iou_thresholds) if config.apply_iou_filter else config.iou_thresholds[:1]
    step_values = _unique(config.min_timesteps_list) if config.apply_min_timesteps_filter \
        else config.min_timesteps_list[:1]
    window_values = _unique(tuple(w) for w in config.start_windows_hours) if config.apply_start_window_filter \
        else [tuple(config.start_windows_hours[0])]
    return [
        RunSettings(
            apply_iou_filter=config.apply_iou_filter, iou_threshold=iou,
            apply_min_timesteps_filter=config.apply_min_timesteps_filter, min_timesteps=steps,
            apply_start_window_filter=config.apply_start_window_filter, start_window_hours=window,
        )
        for iou, steps, window in itertools.product(iou_values, step_values, window_values)
    ]
