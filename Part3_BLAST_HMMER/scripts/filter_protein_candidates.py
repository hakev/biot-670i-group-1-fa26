import csv
from pathlib import Path
from collections import Counter

def find_project_root():
    script = Path(__file__).resolve()

    for candidate in [Path.cwd(), *script.parents]:
        if (
            candidate / "Reports/Integrated_Protein_Candidates_2026-10-23.csv"
        ).is_file():
            return candidate

    raise SystemExit("STOP: Project root not found.")


ROOT = find_project_root()

source = ROOT / "Reports/Integrated_Protein_Candidates_2026-10-23.csv"
destination = ROOT / "Reports/Filtered_Protein_Candidates_2026-10-24.csv"

# I load the integrated report without changing the source file.
with source.open(newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f)
    columns = list(reader.fieldnames)
    rows = list(reader)

output = []
counts = Counter()

# I apply the screening rules to each candidate using the existing thresholds.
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

# I check the baseline counts before creating the filtered report.
if len(rows) != 3643 or len(output) != 351:
    raise RuntimeError(
        f"Unexpected counts: input={len(rows)}, selected={len(output)}"
    )

# I create a new report and stop rather than overwrite an existing one.
with destination.open("x", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f, fieldnames=columns + ["screening_category"]
    )
    writer.writeheader()
    writer.writerows(output)

# I summarize the selection so I can review the results by crop and category.
print("FILTERED REPORT CREATED:", destination)
print("INPUT RECORDS:", len(rows))
print("SELECTED RECORDS:", len(output))
print("EXCLUDED FROM REPORT:", len(rows) - len(output))

print("\nSELECTED BY CROP AND CATEGORY:")
for key, count in sorted(counts.items()):
    print(key[0], "|", key[1], "|", count)

print("\nSOURCE FILE UNCHANGED")
