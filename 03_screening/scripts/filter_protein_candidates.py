import argparse
import csv
from pathlib import Path
from collections import Counter

def parse_paths():
    parser = argparse.ArgumentParser(description="Filter integrated allergen protein candidates")
    parser.add_argument("--input", type=Path, required=True, help="Integrated candidate CSV")
    parser.add_argument("--output", type=Path, required=True, help="New filtered candidate CSV")
    args = parser.parse_args()
    source = args.input.expanduser().resolve()
    destination = args.output.expanduser().resolve()
    if not source.is_file():
        parser.error(f"Input report not found: {source}")
    if destination.exists():
        parser.error(f"STOP: Output already exists: {destination}")
    if source == destination:
        parser.error("STOP: Input and output must differ.")
    if not destination.parent.is_dir():
        parser.error(f"Output directory does not exist: {destination.parent}")
    return source, destination


source, destination = parse_paths()

# Load the integrated report without changing the source file.
with source.open(newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    columns = list(reader.fieldnames)
    rows = list(reader)

required = {"crop", "assembly", "protein_id", "detection_method", "blast_identity_pct", "blast_query_coverage_pct", "blast_evalue", "best_hmmer_full_sequence_evalue", "best_profile_domain_coverage_pct"}
missing = required - set(columns or [])
if missing:
    raise RuntimeError(f"STOP: Missing required columns: {sorted(missing)}")
keys = [(r["crop"], r["assembly"], r["protein_id"]) for r in rows]
if any(not all(k) for k in keys):
    raise RuntimeError("STOP: Empty crop, assembly, or protein identifier.")
if len(keys) != len(set(keys)):
    raise RuntimeError("STOP: Duplicate crop/assembly/protein identifiers.")

output = []
counts = Counter()

# Apply the screening rules to each candidate using the existing thresholds.
for row in rows:
    category = None

    if row["blast_identity_pct"]:
        identity = float(row["blast_identity_pct"])
        coverage = float(row["blast_query_coverage_pct"])
        evalue = float(row["blast_evalue"])

        if coverage >= 80 and evalue <= 1e-5:
            if identity >= 90:
                category = "HIGH_BLAST_SIMILARITY"
            elif identity >= 70:
                category = "MODERATE_BLAST_SIMILARITY"

    elif row["detection_method"] == "hmmer_only":
        evalue = float(row["best_hmmer_full_sequence_evalue"])
        coverage = float(row["best_profile_domain_coverage_pct"])

        if evalue <= 1e-5 and coverage >= 80:
            category = "HMMER_ONLY_SCREEN_PASS"

    if category:
        new_row = dict(row)
        new_row["screening_category"] = category
        output.append(new_row)
        counts[(row["crop"], category)] += 1

# Validate the dynamically selected records before writing the report.
if not rows:
    raise RuntimeError("STOP: Integrated candidate report is empty.")
if len(output) > len(rows):
    raise RuntimeError("STOP: Selected count exceeds input count.")
if len(output) != sum(counts.values()):
    raise RuntimeError("STOP: Category counts do not match selected records.")

# Create a new report and stop rather than overwrite an existing one.
with destination.open("x", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f, fieldnames=columns + ["screening_category"]
    )
    writer.writeheader()
    writer.writerows(output)

# Summarize the selection to review the results by crop and category.
print("FILTERED REPORT CREATED:", destination)
print("INPUT RECORDS:", len(rows))
print("SELECTED RECORDS:", len(output))
print("EXCLUDED FROM REPORT:", len(rows) - len(output))

print("\nSELECTED BY CROP AND CATEGORY:")
for key, count in sorted(counts.items()):
    print(key[0], "|", key[1], "|", count)

print("\nSOURCE FILE UNCHANGED")
