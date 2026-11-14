"""
Access to the comparison code in <repository root>/nirops_validation. Its modules are imported as the package `utils`
(the name its own scripts use), so that directory is put on sys.path once here; the rest of src/nirops imports the
modules from this file, e.g. `from nirops import nv` and then `nv.nirops.consistency_check(...)`.
"""
import sys

from nirops.config import REPO_ROOT

NV_DIR = str(REPO_ROOT / 'nirops_validation')
if NV_DIR not in sys.path:
    sys.path.insert(0, NV_DIR)

from utils import common, heat, matching, nirops  # noqa: E402,F401
