#!/usr/bin/env python3
"""Run allergen BLASTP searches across fourteen crop assemblies."""

import argparse
from pathlib import Path
import subprocess
import sys


def find_project_root():
    script = Path(__file__).resolve()

    for candidate in [Path.cwd(), *script.parents]:
        if (
            candidate / "Original_Files/Kevin/03. Validated Protein FASTA"
        ).is_dir():
            return candidate

    raise SystemExit(
        "STOP: Project root not found. Specify --project-root."
    )


def main():
    parser = argparse.ArgumentParser(
        description="Run BLASTP across validated crop assemblies."
    )
    parser.add_argument("--project-root", type=Path)
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show planned searches without executing BLASTP.",
    )
    args = parser.parse_args()

    project = (
        args.project_root.expanduser().resolve()
        if args.project_root
        else find_project_root()
    )

    data = project / "Original_Files/Kevin/03. Validated Protein FASTA"
    files = sorted(data.glob("*/*_strict.faa"))
    runner = Path(__file__).resolve().with_name("run_blastp.py")

    if not runner.is_file():
        raise SystemExit("STOP: BLASTP preparation runner missing.")

    if len(files) != 14:
        raise SystemExit(
            f"STOP: Expected 14 assemblies, found {len(files)}."
        )

    completed = 0
    skipped = 0
    planned = 0

    print("PROJECT ROOT:", project, flush=True)
    print("PROTEIN ASSEMBLIES:", len(files), flush=True)

    for index, fasta in enumerate(files, 1):
        crop = fasta.parent.name
        assembly = fasta.stem

        output = (
            project
            / "Working_Files/BLAST/Results"
            / crop
            / (assembly + "_blastp.tsv")
        )

        print(
            f"ASSEMBLY {index}/{len(files)}: {crop} / {assembly}",
            flush=True,
        )

        if output.exists() or output.is_symlink():
            if not output.is_file():
                raise SystemExit(
                    f"STOP: Invalid BLASTP result path: {output}"
                )

            if output.is_symlink():
                allowed_parent = output.parent.resolve()
                resolved = output.resolve()

                if resolved.parent != allowed_parent:
                    raise SystemExit(
                        f"STOP: BLASTP link outside crop results: {output}"
                    )

            with output.open(encoding="utf-8") as handle:
                for line_number, line in enumerate(handle, 1):
                    if not line.strip():
                        continue

                    columns = line.rstrip("\r\n").split("\t")

                    if len(columns) != 16:
                        raise SystemExit(
                            f"STOP: Invalid BLASTP row in {output.name}, "
                            f"line {line_number}: {len(columns)} columns"
                        )

            print("SKIP VALIDATED FORMAT:", output.name, flush=True)
            skipped += 1
            continue

        command = [
            sys.executable,
            str(runner),
            crop,
            assembly,
            "--project-root",
            str(project),
        ]

        if args.dry_run:
            print("DRY RUN:", " ".join(command), flush=True)
            planned += 1
        else:
            subprocess.run(command, check=True)
            completed += 1

    print("NEW SEARCHES:", completed)
    print("PLANNED SEARCHES:", planned)
    print("EXISTING RESULTS SKIPPED:", skipped)
    print("TOTAL ASSEMBLIES:", len(files))

    if args.dry_run:
        print("DRY RUN COMPLETE — NO BLASTP EXECUTED")


if __name__ == "__main__":
    main()
