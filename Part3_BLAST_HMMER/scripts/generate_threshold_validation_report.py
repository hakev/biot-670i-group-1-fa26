#!/usr/bin/env python3
"""
BIOT 670I CAPSTONE — ALLERGEN GENE TRACKER
==========================================
Script: generate_threshold_validation_report.py
Team: Group 1
Purpose:
    Generate a reproducible Markdown report comparing the original
    70% BLASTP identity threshold with the exploratory 55% threshold.

Input files:
    Reports/Integrated_Protein_Candidates_2026-10-23.csv
    Reports/Filtered_Protein_Candidates_2026-10-24.csv
    Reports/Functional_Validation/New_Candidate_Annotations_55pct.csv

Output:
    Reports/Functional_Validation/Threshold_Validation_55pct_2026-11-09.md

Usage:
    python3 Scripts/generate_threshold_validation_report.py

Safety:
    - Reads existing input files without modifying them.
    - Creates the report using exclusive file creation ("x").
    - Refuses to overwrite an existing report.

Scientific limitations:
    - BLASTP and HMMER establish sequence homology, not clinical allergenicity.
    - Candidate records are not necessarily unique genes.
    - Hypothetical protein annotations require further validation.
"""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

# ============================================================
# SECTION 1 — PROJECT FILE LOCATIONS
# ============================================================

# Accept an explicit data-project directory for reproducible execution.
# This allows the GitHub script to use the validated Final_Project data.
parser = argparse.ArgumentParser(
    description="Generate the BIOT 670I threshold validation report."
)
parser.add_argument(
    "--project-root",
    type=Path,
    default=None,
    help="Directory containing the Reports folder (for example, Final_Project)."
)
args = parser.parse_args()

# Preserve the original behavior when no directory is supplied.
ROOT = (
    args.project_root.expanduser().resolve()
    if args.project_root is not None
    else Path(__file__).resolve().parent.parent
)

# Validate the data directory before reading any input files.
if not (ROOT / "Reports").is_dir():
    parser.error(f"Reports directory not found under: {ROOT}")

INTEGRATED = ROOT / "Reports/Integrated_Protein_Candidates_2026-10-23.csv"
BASELINE = ROOT / "Reports/Filtered_Protein_Candidates_2026-10-24.csv"
ADDITIONAL = ROOT / "Reports/Functional_Validation/New_Candidate_Annotations_55pct.csv"
OUTPUT = ROOT / "Reports/Functional_Validation/Threshold_Validation_55pct_2026-11-09.md"

# ============================================================
# SECTION 2 — THRESHOLD DEFINITIONS
# ============================================================

# Original identity requirement used in the baseline pipeline.
BASELINE_IDENTITY = 70.0

# Exploratory identity requirement proposed by the team.
EXPLORATORY_IDENTITY = 55.0

# Query coverage and E-value remain unchanged in this comparison.
MIN_QUERY_COVERAGE = 80.0
MAX_EVALUE = 1e-5

# HMMER full-sequence significance and best-domain coverage.
MIN_HMMER_COVERAGE = 80.0
MAX_HMMER_EVALUE = 1e-5


# ============================================================
# SECTION 3 — INPUT AND VALIDATION FUNCTIONS
# ============================================================

def read_csv(path):
    """Read a CSV file as a list of dictionaries."""
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def numeric(value):
    """Convert a CSV numeric field to float; return None if invalid."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def blast_pass(row, minimum_identity):
    """Check BLASTP identity, query coverage, and E-value criteria."""
    identity = numeric(row.get("blast_identity_pct"))
    coverage = numeric(row.get("blast_query_coverage_pct"))
    evalue = numeric(row.get("blast_evalue"))

    return (
        identity is not None
        and coverage is not None
        and evalue is not None
        and identity >= minimum_identity
        and coverage >= MIN_QUERY_COVERAGE
        and evalue <= MAX_EVALUE
    )


def hmmer_pass(row):
    """Check HMMER full-sequence E-value and domain coverage."""
    evalue = numeric(row.get("best_hmmer_full_sequence_evalue"))
    coverage = numeric(row.get("best_profile_domain_coverage_pct"))

    return (
        evalue is not None
        and coverage is not None
        and evalue <= MAX_HMMER_EVALUE
        and coverage >= MIN_HMMER_COVERAGE
    )


# ============================================================
# SECTION 4 — LOAD EXISTING ANALYSIS RESULTS
# ============================================================

# All input files are read-only. No original results are changed.
integrated = read_csv(INTEGRATED)
baseline = read_csv(BASELINE)
additional = read_csv(ADDITIONAL)

# Apply both BLASTP identity thresholds to the same integrated data.
baseline_blast = [
    row for row in integrated
    if blast_pass(row, BASELINE_IDENTITY)
]

exploratory_blast = [
    row for row in integrated
    if blast_pass(row, EXPLORATORY_IDENTITY)
]

# ============================================================
# SECTION 5 — IDENTIFY ADDITIONAL CANDIDATES
# ============================================================

# These candidates pass 55% identity but fail the original 70%
# identity threshold, while satisfying the unchanged BLASTP criteria.
extra = [
    row for row in additional
    if numeric(row["blast_identity_pct"]) is not None
    and EXPLORATORY_IDENTITY <= numeric(row["blast_identity_pct"]) < BASELINE_IDENTITY
    and blast_pass(row, EXPLORATORY_IDENTITY)
]

# Verify that all annotated additional candidates meet our definition.
if len(extra) != len(additional):
    raise ValueError("Additional candidate records failed validation.")

# Verify that the threshold comparison reconciles.
if len(baseline_blast) + len(extra) != len(exploratory_blast):
    raise ValueError("BLASTP threshold counts do not reconcile.")

# The existing baseline must remain unchanged.
if len(baseline) != 351:
    raise ValueError("Unexpected baseline count. Investigate before reporting.")

# ============================================================
# SECTION 6 — SUMMARIZE ANNOTATIONS AND HMMER EVIDENCE
# ============================================================

family = defaultdict(list)

for row in additional:
    family[row["best_hmm_profile"]].append(row)

# Hypothetical and uncharacterized annotations do not establish
# a specific biological function.
uncertain_terms = ("hypothetical", "uncharacterized")

uncertain = [
    row for row in additional
    if any(term in row["annotation_product"].lower()
           for term in uncertain_terms)
]

# Identify additional BLASTP candidates that fail the specified
# HMMER significance or best-domain coverage requirements.
exceptions = [
    row for row in additional
    if not hmmer_pass(row)
]

matched = sum(
    row["annotation_status"] == "MATCHED"
    for row in additional
)

baseline_crops = Counter(row["crop"] for row in baseline)
additional_crops = Counter(row["crop"] for row in additional)

# ============================================================
# SECTION 7 — BUILD MARKDOWN REPORT
# ============================================================

lines = [
    "# Exploratory 55% BLASTP Identity Threshold Validation",
    "",
    "**BIOT 670I — Real-Time Allergen Gene Tracker in Imported and Local Foods**",
    "",
    "**Date:** November 9, 2026",
    "**Status:** Exploratory functional validation",
    "",
    "## 1. Objective",
    "",
    "Evaluate lowering BLASTP identity from 70% to 55%, while retaining",
    "80% query coverage and E-value <= 1e-5.",
    "",
    "## 2. Threshold comparison",
    "",
    "| Metric | 70% baseline | 55% exploratory |",
    "|---|---:|---:|",
    f"| BLASTP passing records | {len(baseline_blast)} | {len(exploratory_blast)} |",
    f"| Combined filtered records | {len(baseline)} | {len(baseline) + len(extra)} |",
    f"| Additional candidate records | 0 | {len(extra)} |",
    "",
    "The exploratory combined total retains the original HMMER-only",
    "selection criteria. Counts represent records, not unique genes.",
    "",
    "## 3. Crop distribution",
    "",
    "| Crop | Baseline | Additional | Exploratory total |",
    "|---|---:|---:|---:|",
]

for crop in sorted(set(baseline_crops) | set(additional_crops)):
    old = baseline_crops[crop]
    new = additional_crops[crop]
    lines.append(f"| {crop} | {old} | {new} | {old + new} |")

lines += [
    "",
    "## 4. Functional annotation results",
    "",
    f"- Additional candidates: **{len(additional)}**",
    f"- GFF3 annotation matches: **{matched}**",
    f"- Hypothetical/uncharacterized descriptions: **{len(uncertain)}**",
    f"- Passing specified HMMER criteria: **{len(additional) - len(exceptions)}**",
    f"- HMMER exceptions: **{len(exceptions)}**",
    "",
    "| HMMER family | Candidates | Uncertain annotations |",
    "|---|---:|---:|",
]

for name, rows in sorted(family.items()):
    count = sum(
        any(term in row["annotation_product"].lower()
            for term in uncertain_terms)
        for row in rows
    )
    lines.append(f"| {name} | {len(rows)} | {count} |")

# ============================================================
# SECTION 8 — DOCUMENT HMMER COVERAGE EXCEPTIONS
# ============================================================

lines += [
    "",
    "## 5. HMMER validation exceptions",
    "",
    "These proteins pass the exploratory BLASTP criteria but do not",
    "meet both HMMER significance and domain coverage thresholds.",
    "",
    "| Protein accession | Family | HMMER E-value | Coverage (%) | Annotation |",
    "|---|---|---:|---:|---|",
]

for row in exceptions:
    accession = row["protein_id"].split("|")[0]
    annotation = row["annotation_product"].replace("|", "/")

    lines.append(
        f'| {accession} | {row["best_hmm_profile"]} | '
        f'{row["best_hmmer_full_sequence_evalue"]} | '
        f'{row["best_profile_domain_coverage_pct"]} | '
        f'{annotation} |'
    )

# ============================================================
# SECTION 9 — SCIENTIFIC INTERPRETATION AND RECOMMENDATIONS
# ============================================================

lines += [
    "",
    "## 6. Interpretation",
    "",
    "All additional candidates have BLASTP and HMMER detection evidence.",
    "Original GFF3 annotations provide supporting functional context.",
    "",
    "However, sequence homology does not prove clinical allergenicity.",
    "Hypothetical proteins remain functionally uncertain.",
    "",
    "The Bet v 1/PR-10 family relationship requires confirmation,",
    "especially for proteins annotated as pathogenesis-related protein 2.",
    "",
    "The ElF1 reference and transcription elongation factor homologs",
    "also require precise functional classification.",
    "",
    "Multiple protein isoforms may originate from the same gene.",
    "",
    "## 7. Recommendations",
    "",
    "1. Preserve the original 70% baseline.",
    "2. Retain 55% candidates as an exploratory dataset.",
    "3. Prioritize uncertain annotations for targeted functional validation.",
    "4. Consider HHblits or independent domain annotation only where needed.",
    "5. Obtain team agreement before modifying production thresholds.",
    "",
    "## 8. Source files",
    "",
    f"- `{INTEGRATED.relative_to(ROOT)}`",
    f"- `{BASELINE.relative_to(ROOT)}`",
    f"- `{ADDITIONAL.relative_to(ROOT)}`",
    "- `Working_Files/Cleaned_FASTA/allergens_protein_clean.fasta`",
    "- `Original_Files/Sara/`",
    "",
]

# ============================================================
# SECTION 10 — SAFELY WRITE THE FINAL REPORT
# ============================================================

# Create the destination directory if necessary.
OUTPUT.parent.mkdir(parents=True, exist_ok=True)

# Exclusive creation prevents overwriting an existing report.
with OUTPUT.open("x", encoding="utf-8") as handle:
    handle.write("\n".join(lines) + "\n")

# Display a short completion summary for reproducibility.
print("REPORT CREATED:", OUTPUT)
print("BASELINE:", len(baseline))
print("ADDITIONAL:", len(extra))
print("EXPLORATORY TOTAL:", len(baseline) + len(extra))
print("GFF3 MATCHED:", matched)
print("HMMER EXCEPTIONS:", len(exceptions))
