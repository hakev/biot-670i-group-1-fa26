import argparse
import csv
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Summarize HMMER domain-table matches"
    )
    parser.add_argument("input", type=Path)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None
    )
    args = parser.parse_args()

    # I validate the input and choose where to save the summary.
    source = args.input.resolve()
    if not source.is_file():
        parser.error(f"Input file not found: {source}")

    output_dir = (
        args.output_dir.resolve()
        if args.output_dir
        else source.parent
    )
    destination = output_dir / (
        source.stem + "_summary.csv"
    )

    if destination.exists():
        raise SystemExit(
            f"STOP: Output already exists: {destination}"
        )

    # I collect domain matches by protein and HMM profile for review.
    hits = defaultdict(list)

    with source.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue

            # I read each HMMER domain record and check its coordinates below.
            fields = line.split(maxsplit=22)

            if len(fields) < 22:
                raise ValueError(
                    f"Invalid domain record at line {line_number}"
                )

            protein = fields[0]
            model = fields[3]
            model_length = int(fields[5])
            hmm_start = int(fields[15])
            hmm_end = int(fields[16])

            if not 1 <= hmm_start <= hmm_end <= model_length:
                raise ValueError(
                    f"Invalid HMM coordinates at line {line_number}"
                )

            hits[(protein, model)].append({
                "model_length": model_length,
                "full_evalue": float(fields[6]),
                "full_score": float(fields[7]),
                "independent_evalue": float(fields[12]),
                "domain_score": float(fields[13]),
                "start": hmm_start,
                "end": hmm_end,
            })

    rows = []

    # I summarize each protein-profile combination separately.
    for (protein, model), domains in sorted(hits.items()):
        lengths = {d["model_length"] for d in domains}

        if len(lengths) != 1:
            raise ValueError(
                f"Inconsistent model lengths: {protein}, {model}"
            )

        length = lengths.pop()

        # I track unique profile positions so overlapping domains are not counted twice.
        covered_positions = set()
        single_coverages = []

        for domain in domains:
            covered_positions.update(
                range(domain["start"], domain["end"] + 1)
            )
            single_coverages.append(
                (domain["end"] - domain["start"] + 1)
                / length * 100
            )

        largest = max(single_coverages)
        combined = len(covered_positions) / length * 100

        rows.append({
            "protein_accession": protein,
            "hmm_profile": model,
            "full_sequence_evalue": domains[0]["full_evalue"],
            "full_sequence_bit_score": domains[0]["full_score"],
            "hmm_model_length": length,
            "largest_single_domain_coverage_pct": round(largest, 2),
            "combined_unique_hmm_positions_coverage_pct": round(
                combined, 2
            ),
            "domain_count": len(domains),
            "domain_independent_evalues": ";".join(
                f"{d['independent_evalue']:.3g}"
                for d in domains
            ),
            "domain_hmm_ranges": ";".join(
                f"{d['start']}-{d['end']}"
                for d in domains
            ),
        })

    if not rows:
        print("WARNING: No domain hits found.")

    # I keep the report fields explicit so the results are easy to interpret.
    columns = [
        "protein_accession",
        "hmm_profile",
        "full_sequence_evalue",
        "full_sequence_bit_score",
        "hmm_model_length",
        "largest_single_domain_coverage_pct",
        "combined_unique_hmm_positions_coverage_pct",
        "domain_count",
        "domain_independent_evalues",
        "domain_hmm_ranges",
    ]

    output_dir.mkdir(parents=True, exist_ok=True)

    with destination.open(
        "x", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    print("HMMER domain summary:", destination)
    print("Protein-profile combinations:", len(rows))
    print(
        "NOTE: Combined coverage is exploratory and does not "
        "imply a continuous alignment or confirmed allergenicity."
    )


if __name__ == "__main__":
    main()
