import os
from dataclasses import dataclass, field
from pathlib import Path

# Repository root (src/add_frpconf/config.py -> repository root), used to anchor the default paths
REPO_ROOT = Path(__file__).resolve().parents[2]


@dataclass
class AddFrpconfConfig:
    """
    Configuration for adding the fire pixel detection confidence layer (fire_spread/frpconf.tif) to existing cubes.
    """
    # Paths
    cubes_dir: str = os.path.join(REPO_ROOT, 'output', 'cubes_trimmed_yang')
    # Fire pixels per year (Firepix_<year>.csv), with their VIIRS detection confidence
    firepix_dir: str = os.path.join(REPO_ROOT, 'inputData', 'firepix')
    # Fire metadata (lon0/lon1 give the LST -> UTC shift); earlier files take precedence when a fire appears in more
    # than one
    firelist_paths: list = field(default_factory=lambda: [
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024_withtype_no_fline_hawaii.csv'),
        os.path.join(REPO_ROOT, 'inputData', 'fireslist2012-2024.csv'),
    ])

    # Number of threads used to process cubes
    n_workers: int = 4
    # True: rewrite frpconf.tif in cubes that already have it; False: keep it (after checking its band count)
    overwrite: bool = False
