import os
from dataclasses import dataclass
from pathlib import Path

# Repository root (src/nirops/config.py -> repository root), used to anchor the default paths
REPO_ROOT = Path(__file__).resolve().parents[2]


@dataclass
class NiropsConfig:
    """
    Configuration for validating the FEDS steps of PyroStack cubes against NIROPS perimeters (fire area) and NIFC IR
    heat polygons (active fireline).
    """
    cubes_dir: str = os.path.join(REPO_ROOT, 'output', 'cubes')
    # MTBS final perimeters and IRWIN IDs of the FEDS-MTBS fires (a GeoPackage despite its .geojson extension)
    mtbs_path: str = os.path.join(REPO_ROOT, 'inputData', 'fireslist_FEDS25MTBS_2012-2024.geojson')
    nirops_shp: str = os.path.join(REPO_ROOT, 'inputData', 'nirops', 'NIROPS_2020_2024_R1_R6',
                                   'NIROPS_2020_2024_R1_R6.shp')
    heat_gdb: str = os.path.join(REPO_ROOT, 'inputData', 'nirops', 'Public_EventDataArchive_2018.gdb')
    # Output directory; None means output/nirops/<name of cubes_dir>
    results_dir: str = None

    # A FEDS step is compared with the observation closest to it when that observation is at most max_delta_hr away
    # (per-fire table)
    max_delta_hr: float = 2.0
    # The summary tables report each of these windows (hours) in a column of their own
    summary_delta_hr: tuple = (2.0, 4.0, 6.0)
    # Heat polygons are buffered by near_m (one VIIRS pixel at nadir) for the fireline comparison
    near_m: float = 375.0
    # Equal-area CRS for areas and matching
    crs: str = 'EPSG:5070'
    # Restrict to these fire event IDs
    fids: list = None
    # Number of threads used to clean the NIROPS perimeters and to compare fires
    n_workers: int = 4

    def widest_delta_hr(self):
        """Agreement is measured for every step whose closest observation lies within any of the windows."""
        return max([self.max_delta_hr, *self.summary_delta_hr])

    def resolved_results_dir(self):
        if self.results_dir:
            return self.results_dir
        return os.path.join(REPO_ROOT, 'output', 'nirops', os.path.basename(os.path.normpath(self.cubes_dir)))
