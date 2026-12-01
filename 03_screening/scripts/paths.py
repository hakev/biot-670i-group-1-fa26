"""Where the screening scripts read and write.

Inputs come from the repo:

- Allergen reference proteins: 03_screening/data/allergens_protein_clean.fasta
- Homolog sets for the HMM profiles: 01_allergen_reference/homologs/
- Strict protein FASTAs, one per assembly as <Crop>/<assembly>_strict.faa: written by
  02_crop_data's scripts to 02_crop_data/final_deliverables/phase3_strict_proteins/. Set
  STRICT_PROTEINS_DIR to use a copy elsewhere, such as the team Drive's
  "03. Validated Protein FASTA" folder.

Intermediate files (BLAST databases and results, HMMER results, reports) go to
03_screening/work/, which git ignores. Set SCREENING_WORK_DIR, or pass --work-dir, to use
another folder.
"""

import os
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
SCREENING = SCRIPTS.parent
REPO_ROOT = SCREENING.parent

DATA = SCREENING / "data"
RESULTS = SCREENING / "results"
REFERENCE_FASTA = DATA / "allergens_protein_clean.fasta"
HOMOLOGS = REPO_ROOT / "01_allergen_reference" / "homologs"
# The eight HMM profiles, built from HOMOLOGS by build_hmm_profiles.py.
HMM_PROFILES = DATA / "hmm_profiles"

_crop_data = Path(os.environ.get("CROP_DATA_DIR") or REPO_ROOT / "02_crop_data")
STRICT_PROTEINS = Path(
    os.environ.get("STRICT_PROTEINS_DIR")
    or _crop_data / "final_deliverables" / "phase3_strict_proteins"
).expanduser().resolve()

WORK = Path(os.environ.get("SCREENING_WORK_DIR") or SCREENING / "work").expanduser().resolve()


def work_dir(override: Path | None = None) -> Path:
    """The --work-dir argument if given, else SCREENING_WORK_DIR or 03_screening/work/."""
    return override.expanduser().resolve() if override else WORK


def display_path(path: Path) -> str:
    """Path relative to the repo when it's inside it, for reports."""
    path = Path(path).resolve()
    return path.relative_to(REPO_ROOT).as_posix() if path.is_relative_to(REPO_ROOT) else str(path)
