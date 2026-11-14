import os
from dataclasses import dataclass, field
from pathlib import Path

# Repository root (src/trim_cubes/config.py -> repository root), used to anchor the default paths
REPO_ROOT = Path(__file__).resolve().parents[2]


@dataclass
class TrimConfig:
    """
    Configuration for trimming output cubes to each fire's active spread window (fst_st to fst_ed).
    """
    # Paths
    cubes_dir: str = os.path.join(REPO_ROOT, 'output', 'cubes')
    output_dir: str = os.path.join(REPO_ROOT, 'output', 'cubes_trimmed')
    # Per-fire and whole-dataset counts before vs. after trimming
    summary_path: str = os.path.join(REPO_ROOT, 'output', 'cubes_trimmed_summary.csv')
    feds_dir: str = os.path.join(REPO_ROOT, 'inputData', 'Full_FEDS')
    # Fire metadata (lon0/lon1 give the LST -> UTC shift); earlier files take precedence when a fire appears in more
    # than one
    firelist_paths: list = field(default_factory=lambda: [
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024_withtype_no_fline_hawaii.csv'),
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024.csv'),
    ])
    # Directory with the trimming algorithm (fst_algorithm.py) and its fire list driver (compute_fst_all.py)
    fst_code_dir: str = os.path.join(REPO_ROOT, 'inputData')
    # fst_st/fst_ed precomputed by compute_fst_all.py; only used to cross-check the windows computed here (the check
    # is skipped when the file does not exist)
    fst_csv_path: str = os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024_fst.csv')

    # Number of threads used to process fires
    n_workers: int = 4
    # True: rewrite fires that already exist in output_dir; False: keep them (after checking they match the trim)
    overwrite: bool = False
