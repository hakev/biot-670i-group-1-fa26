#!/usr/bin/env python3
"""Add quality-review flags to a protein variant report.

Applies the review rules described in docs/Protein_Variant_Methods_Results_2026-10-29.md:

- VERIFY_ALLERGEN_STATUS: the variant analysis already flagged the reference (eIF1, Tri a 45)
- PROVISIONAL_HMM_FAMILY_MATCH: the reference was assigned from the HMM family, not BLAST
- LOW_REFERENCE_IDENTITY: identity to the reference below 50%
- EXTENDED_SEQUENCE_REVIEW: the candidate is at least 2.5 times the reference length

Candidates with none get NONE. Reproduces results/Protein_Variants_Quality_Reviewed_2026-10-29.csv
from results/Protein_Variants_2026-10-29.csv exactly.
"""

import argparse
import csv
from pathlib import Path


def flags(row: dict) -> str:
    found = []
    if row["review_flag"]:
        found.append(row["review_flag"])
    if row["reference_assignment"] == "PROVISIONAL_HMM_FAMILY_REFERENCE":
        found.append("PROVISIONAL_HMM_FAMILY_MATCH")
    if float(row["identity_ref_pct"]) < 50:
        found.append("LOW_REFERENCE_IDENTITY")
    if int(row["candidate_length"]) >= 2.5 * int(row["reference_length"]):
        found.append("EXTENDED_SEQUENCE_REVIEW")
    return ";".join(found) or "NONE"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", type=Path, help="Protein variant report")
    parser.add_argument("output", type=Path, help="New CSV with a quality_flags column")
    args = parser.parse_args()

    with args.input.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    with args.output.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=[*rows[0], "quality_flags"])
        writer.writeheader()
        writer.writerows({**row, "quality_flags": flags(row)} for row in rows)
    print("FLAGGED:", sum(flags(row) != "NONE" for row in rows), "of", len(rows))


if __name__ == "__main__":
    main()
