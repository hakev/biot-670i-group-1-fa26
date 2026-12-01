#!/usr/bin/env python3
"""Build the eight allergen-family HMM profiles from the Phase 1 homolog sets.

Each 01_allergen_reference/homologs/*.fasta is aligned with MAFFT (--auto) and turned into a
profile with hmmbuild. Profile names follow the original screening, so
"Allergen3,4_seedstorage.fasta" becomes "Allergen3_4_seedstorage". The original alignment
options weren't recorded, so a rebuilt profile can differ slightly from the one used for
the committed results.
"""

import argparse
import subprocess
import tempfile
from pathlib import Path

from paths import HOMOLOGS, work_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--work-dir", type=Path, help="Folder for intermediate files")
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show the commands without running them.",
    )
    args = parser.parse_args()

    sources = sorted(HOMOLOGS.glob("*.fasta"))
    if len(sources) != 8:
        raise SystemExit(f"STOP: Expected 8 homolog sets in {HOMOLOGS}, found {len(sources)}")

    output_dir = work_dir(args.work_dir) / "HMMER/Profiles"
    existing = sorted(output_dir.glob("*.hmm"))
    if existing:
        raise SystemExit(f"STOP: Profiles already exist in {output_dir}")

    print("HOMOLOG SETS:", HOMOLOGS, flush=True)
    print("PROFILES:", output_dir, flush=True)

    if not args.dry_run:
        output_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as temporary_dir:
        for source in sources:
            name = source.stem.replace(",", "_")
            alignment = Path(temporary_dir) / f"{name}.aln.fasta"
            profile = output_dir / f"{name}.hmm"
            align = ["mafft", "--auto", "--quiet", str(source)]
            build = ["hmmbuild", "-n", name, str(profile), str(alignment)]

            if args.dry_run:
                print("DRY RUN:", " ".join(align), ">", alignment.name, flush=True)
                print("DRY RUN:", " ".join(build), flush=True)
                continue

            with alignment.open("x") as handle:
                subprocess.run(align, stdout=handle, check=True)
            subprocess.run(build, stdout=subprocess.DEVNULL, check=True)
            print("BUILT:", profile.name, flush=True)


if __name__ == "__main__":
    main()
