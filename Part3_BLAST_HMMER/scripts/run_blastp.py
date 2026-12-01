#!/usr/bin/env python3
"""Search one crop protein database using allergen BLASTP."""

import argparse
from pathlib import Path
import subprocess


OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore qlen slen qcovhsp stitle"
)


def find_project_root():
    script = Path(__file__).resolve()

    for candidate in [Path.cwd(), *script.parents]:
        if (
            candidate / "Working_Files/Cleaned_FASTA/"
            "allergens_protein_clean.fasta"
        ).is_file():
            return candidate

    raise SystemExit(
        "STOP: Project root not found. Specify --project-root."
    )


def main():
    parser = argparse.ArgumentParser(
        description="Run allergen BLASTP against one crop protein database."
    )
    parser.add_argument(
        "crop",
        choices=["Peanut", "Soybean", "Wheat"],
    )
    parser.add_argument("assembly")
    parser.add_argument("--project-root", type=Path)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate inputs and display the BLASTP command.",
    )
    args = parser.parse_args()

    project = (
        args.project_root.expanduser().resolve()
        if args.project_root
        else find_project_root()
    )

    query = (
        project
        / "Working_Files/Cleaned_FASTA/allergens_protein_clean.fasta"
    )
    database = (
        project
        / "Working_Files/BLAST/Databases"
        / args.crop
        / args.assembly
    )
    output_dir = project / "Working_Files/BLAST/Results" / args.crop
    output = output_dir / (args.assembly + "_blastp.tsv")

    if not query.is_file():
        raise SystemExit(f"STOP: Missing allergen reference: {query}")

    db_files = list(database.parent.glob(database.name + ".*"))
    if not db_files:
        raise SystemExit(f"STOP: Missing BLAST database: {database}")

    if output.exists() or output.is_symlink():
        raise SystemExit(f"STOP: Output already exists: {output}")

    command = [
        "blastp",
        "-query", str(query),
        "-db", str(database),
        "-evalue", "1e-5",
        "-outfmt", OUTFMT,
        "-max_target_seqs", "1000",
        "-num_threads", "4",
        "-out", str(output),
    ]

    print("CROP:", args.crop, flush=True)
    print("ASSEMBLY:", args.assembly, flush=True)
    print("OUTPUT:", output, flush=True)

    if args.dry_run:
        print("DRY RUN:", " ".join(command), flush=True)
        print("NO FILES MODIFIED")
        return

    import tempfile

    output_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix=".blastp_pending_",
        dir=output_dir
    ) as temporary_dir:
        temporary_output = Path(temporary_dir) / output.name

        safe_command = command.copy()
        safe_command[-1] = str(temporary_output)

        subprocess.run(safe_command, check=True)

        if not temporary_output.is_file():
            raise RuntimeError(
                "BLASTP completed without creating its output file."
            )

        if output.exists() or output.is_symlink():
            raise FileExistsError(
                f"Final output already exists: {output}"
            )

        import os
        import shutil

        with temporary_output.open("rb") as source_handle:
            with output.open("xb") as destination_handle:
                try:
                    shutil.copyfileobj(
                        source_handle,
                        destination_handle
                    )
                except Exception:
                    destination_handle.close()
                    output.unlink(missing_ok=True)
                    raise

    print("BLASTP SEARCH COMPLETED")


if __name__ == "__main__":
    main()
