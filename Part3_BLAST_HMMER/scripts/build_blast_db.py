#!/usr/bin/env python3
"""Build a BLAST protein database from a validated crop FASTA."""

import argparse
from pathlib import Path
import subprocess


# I locate the project folder so the script can find its data.
def find_project_root():
    script = Path(__file__).resolve()

    for candidate in [Path.cwd(), *script.parents]:
        if (candidate / "Working_Files").is_dir():
            return candidate

    raise SystemExit(
        "Project root not found. Specify --project-root."
    )


# I collect the input FASTA and options from the command line.
def main():
    parser = argparse.ArgumentParser(
        description="Build a BLAST database for one validated protein FASTA."
    )
    parser.add_argument("fasta", type=Path)
    parser.add_argument("--project-root", type=Path)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show the database command without executing it.",
    )
    args = parser.parse_args()

    # I validate the input before attempting to build a database.
    source = args.fasta.expanduser().resolve()

    if not source.is_file():
        raise SystemExit(f"STOP: FASTA not found: {source}")

    if not source.name.endswith("_strict.faa"):
        raise SystemExit("STOP: Expected validated strict protein FASTA.")

    crop = source.parent.name

    if crop not in {"Peanut", "Soybean", "Wheat"}:
        raise SystemExit(f"STOP: Unexpected crop: {crop}")

    # I use the supplied project root, or locate it automatically.
    project = (
        args.project_root.expanduser().resolve()
        if args.project_root
        else find_project_root()
    )

    # I keep each crop database in its own results folder.
    output_dir = project / "Working_Files/BLAST/Databases" / crop
    prefix = output_dir / source.stem

    # I protect existing database files from accidental overwriting.
    if any(output_dir.glob(prefix.name + ".*")):
        raise SystemExit(f"STOP: Database already exists: {prefix}")

    command = [
        "makeblastdb",
        "-in", str(source),
        "-dbtype", "prot",
        "-out", str(prefix),
    ]

    print("SOURCE:", source, flush=True)
    print("DATABASE PREFIX:", prefix, flush=True)

    # I can preview the command without running BLAST or changing files.
    if args.dry_run:
        print("DRY RUN:", " ".join(command), flush=True)
        print("NO FILES MODIFIED")
        return

    import tempfile
    import os

    output_dir.mkdir(parents=True, exist_ok=True)

    # I build in a temporary folder first to avoid publishing partial results.
    with tempfile.TemporaryDirectory(
        prefix=".makeblastdb_pending_",
        dir=output_dir
    ) as temporary_dir:
        staging = Path(temporary_dir)
        staged_prefix = staging / prefix.name

        safe_command = command.copy()
        safe_command[-1] = str(staged_prefix)

        subprocess.run(safe_command, check=True)

        generated = sorted(staging.glob(prefix.name + ".*"))

        if not generated:
            raise RuntimeError(
                "makeblastdb completed without database files."
            )

        # I check for the essential protein database files before publishing.
        required = {".pin", ".phr", ".psq"}
        present = {path.suffix for path in generated}

        if not required.issubset(present):
            raise RuntimeError(
                "BLAST database missing required files: "
                + str(sorted(required - present))
            )

        # I check again before publishing in case a database appeared during the build.
        if any(output_dir.glob(prefix.name + ".*")):
            raise FileExistsError(
                f"Database already exists: {prefix}"
            )

        # I track published files so I can remove them if copying fails.
        published = []

        try:
            for path in generated:
                destination = output_dir / path.name

                with path.open("rb") as input_handle:
                    with destination.open("xb") as output_handle:
                        published.append(destination)
                        while True:
                            chunk = input_handle.read(1024 * 1024)
                            if not chunk:
                                break
                            output_handle.write(chunk)
        except Exception:
            for destination in published:
                destination.unlink(missing_ok=True)
            raise

    print("DATABASE BUILD COMPLETED")


if __name__ == "__main__":
    main()
