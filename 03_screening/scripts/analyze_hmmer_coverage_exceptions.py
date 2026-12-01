#!/usr/bin/env python3
"""
HMMER Coverage Exception Analysis
BIOT 670I - Part 3: BLASTP and HMMER

Purpose:
    Reproduce and document the five HMMER domain-coverage
    exceptions identified during the exploratory 55% BLASTP
    identity threshold validation.

Data sources:
    Original candidate annotation CSV and protein FASTA files
    located in ~/Documents/Final_Project.

Scientific limitations:
    Sequence similarity and HMMER significance do not establish
    clinical allergenicity.

This script does not modify original screening results.
"""

import argparse
import csv
from collections import Counter
from pathlib import Path

# Original screening thresholds.
MIN_BLAST_IDENTITY = 55.0
MIN_BLAST_QUERY_COVERAGE = 80.0
MIN_HMM_DOMAIN_COVERAGE = 80.0
MAX_EVALUE = 1e-5

# Protein accessions identified during the exception investigation.
EXCEPTION_IDS = {
    "XP_025638341.1",
    "XP_025638342.1",
    "XP_025638343.1",
    "XP_072086259.1",
    "RYR30829.1",
}

# Default location of the original project evidence.
DEFAULT_PROJECT = Path.home() / "Documents" / "Final_Project"

# Report location within the Git repository.
REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_REPORT = (
    REPO_ROOT
    / "docs"
    / "HMMER_Coverage_Exception_Analysis_2026-11-11.md"
)

# Required fields from the original functional-annotation dataset.
REQUIRED_COLUMNS = {
    "crop", "protein_id", "blast_identity_pct",
    "blast_query_coverage_pct", "blast_evalue",
    "best_hmmer_full_sequence_evalue",
    "best_profile_domain_coverage_pct",
    "annotation_product", "annotation_gene", "annotation_status",
}


def load_candidates(csv_path):
    """Load candidate records and validate the expected CSV structure."""
    with csv_path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = REQUIRED_COLUMNS - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing CSV columns: {sorted(missing)}")
        return list(reader)


def protein_accession(record):
    """Extract the accession from a composite protein identifier."""
    return record["protein_id"].split("|")[0]


def find_exceptions(records):
    """Find and verify records below the 80% HMMER domain threshold."""
    exceptions = [
        record for record in records
        if float(record["best_profile_domain_coverage_pct"])
        < MIN_HMM_DOMAIN_COVERAGE
    ]

    found_ids = {protein_accession(record) for record in exceptions}
    if found_ids != EXCEPTION_IDS:
        raise ValueError(
            f"Unexpected exception IDs. Missing: "
            f"{sorted(EXCEPTION_IDS - found_ids)}; "
            f"Extra: {sorted(found_ids - EXCEPTION_IDS)}"
        )

    for record in exceptions:
        accession = protein_accession(record)

        if float(record["blast_identity_pct"]) < MIN_BLAST_IDENTITY:
            raise ValueError(f"{accession}: BLASTP identity below threshold")

        if float(record["blast_query_coverage_pct"]) < MIN_BLAST_QUERY_COVERAGE:
            raise ValueError(f"{accession}: BLASTP coverage below threshold")

        if float(record["blast_evalue"]) > MAX_EVALUE:
            raise ValueError(f"{accession}: BLASTP E-value exceeds threshold")

        if float(record["best_hmmer_full_sequence_evalue"]) > MAX_EVALUE:
            raise ValueError(f"{accession}: HMMER E-value exceeds threshold")

        if record["annotation_status"] != "MATCHED":
            raise ValueError(f"{accession}: GFF3 annotation not matched")

    return sorted(exceptions, key=protein_accession)

# Original protein datasets used for sequence verification.
PEANUT_FASTA_FILES = {
    "SAMN08051159": (
        "Original_Files/Kevin/03. Validated Protein FASTA/Peanut/"
        "SAMN08051159__GCF_003086295.3_strict.faa"
    ),
    "SAMN10345426": (
        "Original_Files/Kevin/03. Validated Protein FASTA/Peanut/"
        "SAMN10345426__GCA_004170445.1_strict.faa"
    ),
}

# Verified 31-amino-acid repeat in the Betv1 exception.
BETV1_REPEAT = "SVEIVEGNGGPGTIKKLTIVEDGETKFILHK"


def read_selected_fasta(fasta_path, target_ids):
    """Read only requested proteins from an original FASTA file."""
    sequences = {}
    current_id = None

    with fasta_path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if line.startswith(">"):
                current_id = line[1:].split("|")[0].split()[0]

                if current_id in target_ids:
                    if current_id in sequences:
                        raise ValueError(
                            f"Duplicate FASTA accession: {current_id}"
                        )
                    sequences[current_id] = ""

            elif current_id in target_ids:
                sequences[current_id] += line

    missing = set(target_ids) - set(sequences)
    if missing:
        raise ValueError(
            f"Missing proteins in {fasta_path}: {sorted(missing)}"
        )

    return sequences


def verify_protein_sequences(project_dir):
    """Verify ElF1 sequence patterns and the Betv1 tandem duplication."""
    elf1_ids = {
        "XP_025638341.1",
        "XP_025638342.1",
        "XP_025638343.1",
        "XP_072086259.1",
    }

    elf1_path = project_dir / PEANUT_FASTA_FILES["SAMN08051159"]
    elf1 = read_selected_fasta(elf1_path, elf1_ids)

    # Three X1 records must contain the same 94-amino-acid sequence.
    x1_ids = sorted(elf1_ids - {"XP_072086259.1"})
    x1_sequences = {elf1[accession] for accession in x1_ids}

    if len(x1_sequences) != 1:
        raise ValueError("ElF1 X1 protein sequences are not identical")

    if any(len(elf1[accession]) != 94 for accession in x1_ids):
        raise ValueError("Unexpected ElF1 X1 protein length")

    x2_sequence = elf1["XP_072086259.1"]

    if len(x2_sequence) != 80:
        raise ValueError("Unexpected ElF1 X2 protein length")

    if x2_sequence in x1_sequences:
        raise ValueError("ElF1 X2 unexpectedly matches X1 sequence")

    # Verify the previously observed Betv1 tandem duplication.
    betv1_path = project_dir / PEANUT_FASTA_FILES["SAMN10345426"]
    betv1 = read_selected_fasta(betv1_path, {"RYR30829.1"})
    betv1_sequence = betv1["RYR30829.1"]

    if len(betv1_sequence) != 188:
        raise ValueError("Unexpected Betv1 exception protein length")

    if BETV1_REPEAT * 2 not in betv1_sequence:
        raise ValueError("Expected tandem duplication not found")

    return {
        "elf1": elf1,
        "elf1_unique_sequences": len(set(elf1.values())),
        "betv1": betv1_sequence,
        "betv1_repeat": BETV1_REPEAT,
    }

def generate_report(records, exceptions, sequence_results):
    """Build a reproducible Markdown report from verified source evidence."""
    crop_counts = Counter(record["crop"] for record in records)
    annotation_counts = Counter(
        record["annotation_status"] for record in records
    )
    passing = sum(
        float(record["best_profile_domain_coverage_pct"])
        >= MIN_HMM_DOMAIN_COVERAGE
        for record in records
    )

    lines = [
        "# HMMER Coverage Exception Analysis",
        "",
        "BIOT 670I — Part 3: BLASTP and HMMER",
        "",
        "## 1. Objective",
        "",
        "Investigate five candidate protein records with best single-domain "
        "HMMER profile coverage below 80%, identified during the exploratory "
        "55% BLASTP identity threshold analysis.",
        "",
        "## 2. Screening and annotation summary",
        "",
        f"- Newly detected candidate records: **{len(records)}**",
        f"- Peanut: **{crop_counts['Peanut']}**",
        f"- Soybean: **{crop_counts['Soybean']}**",
        f"- Wheat: **{crop_counts['Wheat']}**",
        f"- Matched GFF3 annotations: **{annotation_counts['MATCHED']}**",
        f"- HMMER domain coverage >=80%: **{passing}**",
        f"- HMMER domain coverage <80%: **{len(exceptions)}**",
        "",
        "The 98 records are additional candidates detected when the BLASTP "
        "identity threshold was lowered from 70% to 55%. The full "
        "candidate screening set contains 449 records.",
        "",
        "## 3. Screening criteria",
        "",
        "- BLASTP identity: >=55%",
        "- BLASTP query coverage: >=80%",
        "- BLASTP E-value: <=1e-5",
        "- HMMER full-sequence E-value: <=1e-5",
        "- HMMER best single-domain profile coverage: >=80%",
        "",
        "The five exceptions satisfy the listed BLASTP criteria and "
        "HMMER full-sequence E-value criterion, but do not satisfy "
        "the HMMER best single-domain coverage criterion.",
        "",
        "## 4. HMMER coverage exceptions",
        "",
        "| Protein accession | BLASTP identity (%) | "
        "BLASTP query coverage (%) | BLASTP E-value | "
        "HMMER full-sequence E-value | HMMER domain coverage (%) | "
        "GFF3 product |",
        "|---|---:|---:|---:|---:|---:|---|",
    ]

    for record in exceptions:
        lines.append(
            f"| {protein_accession(record)} "
            f"| {record['blast_identity_pct']} "
            f"| {record['blast_query_coverage_pct']} "
            f"| {record['blast_evalue']} "
            f"| {record['best_hmmer_full_sequence_evalue']} "
            f"| {record['best_profile_domain_coverage_pct']} "
            f"| {record['annotation_product']} |"
        )

    lines.extend([
        "",
        "All five protein records have GFF3 annotation status MATCHED.",
        "",
        "## 5. ElF1 sequence investigation",
        "",
        "Four peanut ElF1 exception records were examined using the "
        "original protein FASTA dataset.",
        "",
        "- XP_025638341.1, XP_025638342.1, and XP_025638343.1 "
        "encode identical 94-amino-acid sequences.",
        "- These three records are annotated as transcription elongation "
        "factor 1 homolog isoform X1, gene LOC112733558.",
        "- XP_072086259.1 encodes a distinct 80-amino-acid sequence "
        "annotated as isoform X2, gene LOC112786152.",
        f"- Unique ElF1 exception sequences: "
        f"**{sequence_results['elf1_unique_sequences']}**.",
        "",
        "A MAFFT v7.526 alignment compared representative exception "
        "sequences XP_025638341.1 and XP_072086259.1 against "
        "higher-coverage homolog XP_025638337.1.",
        "",
        "The alignment showed substantial N-terminal conservation "
        "and divergent C-terminal regions. This is consistent with "
        "the original HMMER alignments covering only positions "
        "1–67 or 1–64 of the 89-position ElF1 profile.",
        "",
        "The biological origin of these differences remains unresolved.",
        "",
        "## 6. Betv1 sequence investigation",
        "",
        "Protein RYR30829.1 contains 188 amino acids and has a "
        "31-amino-acid sequence repeated consecutively twice:",
        "",
        f"`{sequence_results['betv1_repeat']}`",
        "",
        "The original HMMER output identifies two significant domain "
        "alignments to the 155-position Betv1 profile. The best "
        "single-domain coverage is 74.84%. The tandem duplication "
        "is consistent with the split-domain alignment pattern.",
        "",
        "The protein is annotated as hypothetical protein isoform B, "
        "gene Ahy_B01g055598.",
        "",
        "The two overlapping HMM profile alignments must not be "
        "combined and reported as one continuous domain-coverage score.",
        "",
        "## 7. Interpretation and limitations",
        "",
        "The five exception records represent three distinct "
        "amino-acid sequences: two ElF1 sequences and one Betv1 sequence.",
        "",
        "Sequence comparisons provide plausible explanations for the "
        "reduced HMMER single-domain coverage. They do not establish "
        "whether the observed differences are genuine biological "
        "variants, alternative isoforms, or annotation artifacts.",
        "",
        "BLASTP similarity, HMMER significance, and GFF3 annotations "
        "do not independently demonstrate clinical allergenicity.",
        "",
        "The original 55% identity and 80% coverage thresholds "
        "remain unchanged. All five exceptions remain below "
        "the HMMER single-domain coverage criterion.",
        "",
        "## 8. Source data and reproducibility",
        "",
        "- New_Candidate_Annotations_55pct.csv",
        "- Original peanut protein FASTA datasets from Kevin",
        "- Original HMMER domain tables and alignment logs",
        "- MAFFT v7.526 sequence alignment",
        "- analyze_hmmer_coverage_exceptions.py",
        "",
        "The analysis script validates the CSV and original FASTA "
        "sequences. The MAFFT alignment and HMMER domain-coordinate "
        "findings documented here were independently inspected "
        "during the investigation; they are not recalculated "
        "by this report generator.",
        "",
    ])

    return "\n".join(lines)

def main():
    """Run evidence validation and generate the exception-analysis report."""
    parser = argparse.ArgumentParser(
        description="Analyze five HMMER coverage exceptions."
    )
    parser.add_argument(
        "--project-dir",
        type=Path,
        default=DEFAULT_PROJECT,
        help="Path to the original Final_Project directory.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_REPORT,
        help="Path for the generated Markdown report.",
    )
    args = parser.parse_args()

    # Read the original annotation table without modifying it.
    csv_path = (
        args.project_dir
        / "Reports/Functional_Validation/New_Candidate_Annotations_55pct.csv"
    )
    records = load_candidates(csv_path)
    exceptions = find_exceptions(records)

    # Verify the candidate and annotation counts.
    if len(records) != 98:
        raise ValueError(f"Expected 98 candidate records, found {len(records)}")

    if len({record["protein_id"] for record in records}) != 98:
        raise ValueError("Candidate protein identifiers are not unique")

    if sum(record["annotation_status"] == "MATCHED" for record in records) != 98:
        raise ValueError("Not all candidate annotations are matched")

    # Verify the original protein sequences.
    sequence_results = verify_protein_sequences(args.project_dir)

    if sequence_results["elf1_unique_sequences"] != 2:
        raise ValueError("Unexpected number of unique ElF1 sequences")

    if sequence_results["betv1"].count(BETV1_REPEAT) != 2:
        raise ValueError("Unexpected Betv1 repeat count")

    # Generate the report only after all validation checks succeed.
    report = generate_report(records, exceptions, sequence_results)

    if "## 7. Recommendations" in report:
        raise ValueError("Unexpected Recommendations section")

    # Avoid silently overwriting an existing report.
    if args.output.exists():
        raise FileExistsError(f"Report already exists: {args.output}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(report, encoding="utf-8")

    print("PASS: Functional-validation analysis completed")
    print(f"Candidate records: {len(records)}")
    print(f"HMMER coverage exceptions: {len(exceptions)}")
    print(f"Unique ElF1 exception sequences: {sequence_results['elf1_unique_sequences']}")
    print(f"Betv1 tandem repeat copies: {sequence_results['betv1'].count(BETV1_REPEAT)}")
    print(f"Report created: {args.output}")


if __name__ == "__main__":
    main()
