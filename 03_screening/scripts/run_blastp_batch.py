#!/usr/bin/env python3
"""Run allergen BLASTP searches across validated crop assemblies."""

import argparse
from pathlib import Path
import subprocess
import sys

from paths import STRICT_PROTEINS, work_dir


def main():
    parser = argparse.ArgumentParser(
        description="Run BLASTP across validated crop assemblies."
    )
    parser.add_argument("--work-dir", type=Path, help="Folder for intermediate files")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show planned searches without executing BLASTP.",
    )
    args = parser.parse_args()

    project = work_dir(args.work_dir)

    data = STRICT_PROTEINS
    files = sorted(data.glob("*/*_strict.faa"))
    runner = Path(__file__).resolve().with_name("run_blastp.py")

    if not runner.is_file():
        raise SystemExit("STOP: BLASTP preparation runner missing.")

    if not files:
        raise SystemExit(f"STOP: No validated protein assemblies found in {data}")

    completed = 0
    skipped = 0
    planned = 0

    print("STRICT PROTEINS:", data, flush=True)
    print("WORK DIR:", project, flush=True)
    print("PROTEIN ASSEMBLIES:", len(files), flush=True)

    for index, fasta in enumerate(files, 1):
        crop = fasta.parent.name
        assembly = fasta.stem

        output = (
            project
            / "BLAST/Results"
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
            "--work-dir",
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
