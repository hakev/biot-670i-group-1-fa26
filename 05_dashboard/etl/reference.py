"""Reference data shared by the loader and the fake-data generator."""

import csv
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
# Sarah's Phase 1 table of curated allergens, exported from the team's "Allergen Metadata" sheet.
ALLERGEN_METADATA = REPO_ROOT / "01_allergen_reference" / "allergen_metadata.csv"

ALLERGEN_COLUMNS = [
    "iuis_name", "protein_name", "source_food", "source_species", "protein_accession",
    "nucleotide_accession", "allergen_evidence", "protein_family", "family_id",
]  # fmt: skip
# Phase 1 column for each of ALLERGEN_COLUMNS, in the same order.
_CSV_COLUMNS = [
    "IUIS Allergen", "Protein/Allergen Name", "Crop", "Species", "Protein Accession",
    "Nucleotide Accession", "Allergen Evidence", "Protein Family", "Family ID",
]  # fmt: skip


def _read_allergens(path: Path = ALLERGEN_METADATA) -> list[tuple[str, ...]]:
    with path.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    allergens = []
    for row in rows:
        values = [row[column].strip() for column in _CSV_COLUMNS]
        values[2] = values[2].lower()  # crops are lowercase throughout the database
        allergens.append(tuple(values))
    return allergens


ALLERGENS = _read_allergens()

CROP_SPECIES = {
    "soybean": "Glycine max",
    "peanut": "Arachis hypogaea",
    "wheat": "Triticum aestivum",
}
