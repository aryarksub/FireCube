import os
from dataclasses import dataclass, field
from pathlib import Path

# Repository root (src/filter_cubes/config.py -> repository root), used to anchor the default paths
REPO_ROOT = Path(__file__).resolve().parents[2]
OUTPUT_DIR = os.path.join(REPO_ROOT, 'output')

# How a kept cube is placed in the output directory: a full copy, hard links to the source files (no extra disk space;
# same file system only), or one symbolic link per cube folder
LINK_MODES = ('copy', 'hardlink', 'symlink')


@dataclass
class FilterCubesConfig:
    """
    Configuration for writing the cubes that pass the MTBS filters to a new cubes directory.
    """
    # Paths
    cubes_dir: str = os.path.join(OUTPUT_DIR, 'cubes_trimmed_yang')
    # Filtered cubes; None: output/<cubes dir name>_<filter tag> (see default_out_dir)
    out_dir: str = None
    # Per-fire filter values and decisions; None: <out_dir>_decisions.csv
    decisions_path: str = None
    # Per-fire statistics computed by filter_v2 (fire_stats.csv, cache_info.json). They are reused when computed from
    # the same inputs, and computed and saved there otherwise; output/filter_v2_trimmed holds them for
    # output/cubes_trimmed_yang.
    stats_dir: str = os.path.join(OUTPUT_DIR, 'filter_v2_trimmed')
    feds_dir: str = os.path.join(REPO_ROOT, 'inputData', 'Full_FEDS')
    # Fire metadata; earlier files take precedence when a fire appears in more than one
    firelist_paths: list = field(default_factory=lambda: [
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024_withtype_no_fline_hawaii.csv'),
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024.csv'),
    ])
    # MTBS burned area boundaries (final perimeters and ignition dates); a GeoPackage despite its .geojson extension
    mtbs_path: str = os.path.join(REPO_ROOT, 'inputData', 'fireslist_FEDS25MTBS_2012-2024.geojson')
    # FEDS fire spread start/end per fire (fst_st, fst_ed), used to refine the MTBS ignition date
    fst_path: str = os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024_fst.csv')

    # Filters: a cube is kept when its final fire area has an IoU with the MTBS final perimeter of at least mtbs_iou,
    # it has at least min_feds_steps FEDS timesteps, and its first FEDS timestep is within [ignition + window_start,
    # ignition + window_end] hours of the MTBS ignition
    mtbs_iou: float = 0.5
    min_feds_steps: int = 4
    window_start: float = -96
    window_end: float = 96

    # Execution
    link_mode: str = 'copy'
    # Number of threads used to compute missing statistics and to place cubes
    n_workers: int = 4
    # True: rewrite cubes already in out_dir and remove cubes there that the filters do not keep
    overwrite: bool = False
    # True: recompute the per-fire statistics in stats_dir instead of reusing them
    recompute: bool = False


def default_out_dir(cubes_dir, tag):
    """
    Get the default output directory: output/<cubes dir name>_<filter tag>, with a 'cubes_' prefix when the cubes
    directory's name has none, e.g. output/cubes_trimmed_yang_iou0.50_minsteps4_start-96h+96h.

    Args:
        cubes_dir (str): Directory of the cubes that are filtered.
        tag (str): Filter tag (see filter_v2.filters.make_run_tag).

    Returns:
        str: Output directory.
    """
    name = os.path.basename(os.path.normpath(cubes_dir))
    if not name.startswith('cubes'):
        name = f'cubes_{name}'
    return os.path.join(OUTPUT_DIR, f'{name}_{tag}')
