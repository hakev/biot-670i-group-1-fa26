"""Where the crop data scripts read and write.

By default the project folder is 02_crop_data/ in this repo: config/, metadata/, and reports/
are committed there, and the large downloads (raw_data/, processed_data/, final_deliverables/)
are written next to them and ignored by git. Set CROP_DATA_DIR to use another folder, for
example a larger disk:

    CROP_DATA_DIR=/Volumes/data/crops python capstone.py download

CROP_DATA_OLD_DIR optionally points at an earlier project folder for `capstone.py recover`.
"""

import os
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
REPO_ROOT = SCRIPTS.parents[1]

ROOT = Path(os.environ.get("CROP_DATA_DIR") or SCRIPTS.parent).expanduser().resolve()
OLD = Path(os.environ.get("CROP_DATA_OLD_DIR") or ROOT / "old").expanduser().resolve()

# The nine allergen reference proteins as valid FASTA. Same sequences as Phase 1's
# allergens_protein.fasta, with its leading description line removed.
REFERENCE_FASTA = REPO_ROOT / "03_screening" / "data" / "allergens_protein_clean.fasta"


def display_path(path: Path) -> str:
    """Path relative to the project folder, or to the repo for files outside it."""
    path = Path(path).resolve()
    for base in (ROOT, REPO_ROOT):
        if path.is_relative_to(base):
            return path.relative_to(base).as_posix()
    return path.as_posix()
