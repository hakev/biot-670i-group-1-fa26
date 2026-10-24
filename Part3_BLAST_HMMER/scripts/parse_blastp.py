import argparse
import os
import tempfile
from pathlib import Path

import pandas as pd


# I keep the input columns in the same order as the BLASTP output format.
COLUMNS = [
    "qseqid", "sseqid", "pident", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovhsp", "stitle"
]


def main():
    parser = argparse.ArgumentParser(
        description="Parse BLASTP allergen screening results"
    )
    parser.add_argument("input", type=Path)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory for CSV reports (default: input directory)"
    )
    args = parser.parse_args()

    # I check the input and choose where to save the reports.
    source = args.input.absolute()
    if not source.is_file():
        parser.error(f"Input file not found: {source}")

    output_dir = (
        args.output_dir.resolve()
        if args.output_dir
        else source.parent
    )

    parsed = output_dir / (source.stem + "_parsed.csv")
    unique = output_dir / (source.stem + "_unique_proteins.csv")

    if parsed.exists() or unique.exists():
        raise SystemExit("STOP: One or more output files already exist.")

    # I load the alignments and stop if there are no matches to review.
    df = pd.read_csv(source, sep="\t", names=COLUMNS)

    if df.empty:
        raise SystemExit("STOP: BLASTP input has no alignment rows.")

    # I calculate query coverage and group matches by the screening thresholds.
    df["query_coverage_calculated"] = (
        (df["qend"] - df["qstart"] + 1)
        / df["qlen"] * 100
    ).round(2)

    df["screening_category"] = "Other significant similarity"

    df.loc[
        (df["pident"] >= 70) & (df["qcovhsp"] >= 80),
        "screening_category"
    ] = "Moderate similarity"

    df.loc[
        (df["pident"] >= 90) & (df["qcovhsp"] >= 80),
        "screening_category"
    ] = "High similarity"

    # I summarize which allergen references match each crop protein.
    reference_summary = (
        df.groupby("sseqid")["qseqid"]
        .agg(
            reference_count="nunique",
            all_matching_references=lambda x: "; ".join(
                sorted(set(x))
            )
        )
        .reset_index()
    )

    unique_proteins = (
        df.sort_values(
            ["bitscore", "evalue"],
            ascending=[False, True],
            kind="stable"
        )
        .drop_duplicates("sseqid")
        .merge(
            reference_summary,
            on="sseqid",
            validate="one_to_one"
        )
    )

    assert len(unique_proteins) == df["sseqid"].nunique()

    output_dir.mkdir(parents=True, exist_ok=True)

    # I prepare both reports temporarily so incomplete files are not left behind.
    temporary = []
    completed = []

    try:
        for destination, dataframe in [
            (parsed, df),
            (unique, unique_proteins)
        ]:
            with tempfile.NamedTemporaryFile(
                mode="w",
                suffix=".tmp",
                prefix=".blastp_",
                dir=output_dir,
                delete=False,
                newline="",
                encoding="utf-8"
            ) as handle:
                temporary.append(Path(handle.name))
                dataframe.to_csv(handle, index=False)

        for temp, destination in zip(
            temporary, [parsed, unique]
        ):
            with temp.open("rb") as temporary_handle:
                with destination.open("xb") as output_handle:
                    completed.append(destination)
                    while True:
                        chunk = temporary_handle.read(1024 * 1024)
                        if not chunk:
                            break
                        output_handle.write(chunk)

    except Exception:
        for destination in completed:
            destination.unlink(missing_ok=True)
        raise

    finally:
        for temp in temporary:
            temp.unlink(missing_ok=True)

    print("Parsed results:", parsed)
    print("Alignment rows:", len(df))
    print("Unique-protein report:", unique)
    print("Unique proteins:", len(unique_proteins))
    print("Similarity categories:")
    print(df["screening_category"].value_counts().to_string())


if __name__ == "__main__":
    main()
