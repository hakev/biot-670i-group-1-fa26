#!/usr/bin/env python3
"""Build the eight allergen-family HMM profiles from the Phase 1 homolog sets.

Each 01_allergen_reference/homologs/*.fasta is deduplicated (identical sequences kept once),
aligned with MAFFT (--auto), and turned into a profile with hmmbuild. Profile names follow
the original screening, so "Allergen3,4_seedstorage.fasta" becomes "Allergen3_4_seedstorage".

With MAFFT 7.526 and HMMER 3.4, the profiles reproduce the original screening: rescoring
the 351 filtered candidates gives the same best profile, domain coverage, and E-value for
every one.
"""

import argparse
import subprocess
import tempfile
from pathlib import Path

from paths import HMM_PROFILES, HOMOLOGS


def unique_sequences(fasta: Path) -> str:
    """The FASTA text with repeated sequences removed, keeping the first record of each."""
    records, seen = [], set()
    for block in fasta.read_text().split(">")[1:]:
        header, *lines = block.splitlines()
        sequence = "".join(line.strip() for line in lines).upper()
        if sequence and sequence not in seen:
            seen.add(sequence)
            records.append(f">{header}\n{sequence}\n")
    return "".join(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--output-dir", type=Path, default=HMM_PROFILES, help="Where to write the profiles"
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show the commands without running them.",
    )
    args = parser.parse_args()

    sources = sorted(HOMOLOGS.glob("*.fasta"))
    if len(sources) != 8:
        raise SystemExit(f"STOP: Expected 8 homolog sets in {HOMOLOGS}, found {len(sources)}")

    output_dir = args.output_dir.expanduser().resolve()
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
            unique = Path(temporary_dir) / f"{name}.fasta"
            alignment = Path(temporary_dir) / f"{name}.aln.fasta"
            profile = output_dir / f"{name}.hmm"
            align = ["mafft", "--auto", "--quiet", str(unique)]
            build = ["hmmbuild", "-n", name, str(profile), str(alignment)]

            if args.dry_run:
                print("DRY RUN:", " ".join(align), ">", alignment.name, flush=True)
                print("DRY RUN:", " ".join(build), flush=True)
                continue

            unique.write_text(unique_sequences(source))
            with alignment.open("x") as handle:
                subprocess.run(align, stdout=handle, check=True)
            subprocess.run(build, stdout=subprocess.DEVNULL, check=True)
            print("BUILT:", profile.name, flush=True)


if __name__ == "__main__":
    main()
