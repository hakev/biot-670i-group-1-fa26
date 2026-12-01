#!/usr/bin/env python3
"""Run eight validated HMM profiles across available crop protein assemblies."""

import argparse
from pathlib import Path
import subprocess
import sys

from paths import HMM_PROFILES, STRICT_PROTEINS, work_dir


def main():
    parser = argparse.ArgumentParser(
        description="Run HMMER across validated crop assemblies."
    )
    parser.add_argument("--work-dir", type=Path, help="Folder for intermediate files")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print commands without running HMMER",
    )
    args = parser.parse_args()

    root = work_dir(args.work_dir)

    # Gather the validated protein assemblies and profiles for this batch.
    data = STRICT_PROTEINS
    profiles = sorted(
        HMM_PROFILES.glob("*.hmm")
    )
    files = sorted(data.glob("*/*_strict.faa"))
    runner = Path(__file__).resolve().with_name("run_hmmer.py")

    # Stop early if the expected inputs or search runner are missing.
    if not runner.is_file():
        raise SystemExit("STOP: HMMER runner missing.")
    if len(profiles) != 8:
        raise SystemExit("STOP: Expected eight HMM profiles.")
    if not files:
        raise SystemExit(f"STOP: No validated protein assemblies found in {data}")

    print("STRICT PROTEINS:", data, flush=True)
    print("WORK DIR:", root, flush=True)
    print("HMM PROFILES:", len(profiles), flush=True)
    print("PROTEIN ASSEMBLIES:", len(files), flush=True)

    completed = 0
    skipped = 0
    planned = 0

    # Handle each crop assembly separately so existing results stay identifiable.
    for index, fasta in enumerate(files, 1):
        crop = fasta.parent.name
        assembly = fasta.stem
        output = root / "HMMER/Results" / crop / assembly

        command = [
            sys.executable,
            str(runner),
            str(fasta),
            "--work-dir",
            str(root),
        ]

        print(
            f"ASSEMBLY {index}/{len(files)}: "
            f"{crop} / {fasta.name}",
            flush=True,
        )

        # Verify previous results before skipping an assembly.
        if output.exists() or output.is_symlink():
            if not output.is_dir():
                raise SystemExit(
                    f"STOP: Unexpected HMMER output path: {output}"
                )

            if output.is_symlink():
                allowed_parent = (
                    root / "HMMER/Results" / crop
                ).resolve()
                resolved = output.resolve()

                if resolved.parent != allowed_parent:
                    raise SystemExit(
                        f"STOP: HMMER link points outside crop results: {output}"
                    )

                print(
                    "VERIFIED LINK TARGET:",
                    resolved,
                    flush=True,
                )

            for profile in profiles:
                for suffix in ("tblout", "domtblout", "log"):
                    path = output / f"{profile.stem}.{suffix}"
                    if not path.is_file():
                        raise SystemExit(
                            f"STOP: Incomplete HMMER results: {path}"
                        )

                log = output / f"{profile.stem}.log"
                lines = [
                    line.strip()
                    for line in log.read_text(
                        encoding="utf-8", errors="replace"
                    ).splitlines()
                    if line.strip()
                ]

                if not lines or lines[-1] != "[ok]":
                    raise SystemExit(
                        f"STOP: HMMER completion marker missing: {log}"
                    )

            print("SKIP VERIFIED RESULTS:", output, flush=True)
            skipped += 1
            continue

        # Can preview a new search without running HMMER or changing results.
        if args.dry_run:
            print("DRY RUN:", " ".join(command), flush=True)
            planned += 1
        else:
            subprocess.run(command, check=True)
            completed += 1

    # Summarize new work, planned searches, and verified results that were skipped.
    print("NEW ASSEMBLIES PROCESSED:", completed)
    print("PLANNED ASSEMBLIES:", planned)
    print("VERIFIED RESULTS SKIPPED:", skipped)
    print("TOTAL ASSEMBLIES:", len(files))

    if args.dry_run:
        print("DRY RUN COMPLETE — NO HMMER EXECUTED")


if __name__ == "__main__":
    main()
