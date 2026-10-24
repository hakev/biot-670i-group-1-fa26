#!/usr/bin/env python3
"""Run eight custom allergen HMM profiles against one crop protein FASTA."""

import argparse
import subprocess
from pathlib import Path


# I collect the input FASTA and options needed for this search.
def main():
    parser = argparse.ArgumentParser(
        description="Run custom HMMER profiles against a crop protein FASTA"
    )
    parser.add_argument("fasta", type=Path)
    parser.add_argument(
        "--project-root",
        type=Path,
        default=None,
        help="Project directory containing Working_Files",
    )
    args = parser.parse_args()

    # I locate the project folders before accessing profiles or results.
    if args.project_root is not None:
        project = args.project_root.resolve()
    else:
        candidates = [Path.cwd(), *Path(__file__).resolve().parents]
        project = next(
            (
                p for p in candidates
                if (p / "Working_Files/HMMER/Profiles").is_dir()
            ),
            None,
        )
        if project is None:
            parser.error(
                "Cannot locate project root. Supply --project-root."
            )

    # I validate the input and confirm it belongs to a supported crop.
    fasta = args.fasta.resolve()

    if not fasta.is_file():
        parser.error(f"Input FASTA not found: {fasta}")

    crop = fasta.parent.name
    if crop not in {"Peanut", "Soybean", "Wheat"}:
        parser.error(f"Unexpected crop directory: {crop}")

    # I require all eight profiles so every assembly is screened consistently.
    profiles_dir = project / "Working_Files/HMMER/Profiles"
    profiles = sorted(profiles_dir.glob("*.hmm"))

    if len(profiles) != 8:
        raise RuntimeError(
            f"Expected 8 HMM profiles, found {len(profiles)}"
        )

    output = (
        project / "Working_Files/HMMER/Results"
        / crop / fasta.stem
    )

    # I avoid replacing results from an earlier search.
    if output.exists():
        raise FileExistsError(
            f"Output directory already exists: {output}"
        )

    import tempfile

    output.parent.mkdir(parents=True, exist_ok=True)

    # I keep new search outputs separate until all profiles finish successfully.
    with tempfile.TemporaryDirectory(
        prefix=".hmmer_pending_",
        dir=output.parent
    ) as temporary_dir:
        staging = Path(temporary_dir)

        for profile in profiles:
            tbl = staging / f"{profile.stem}.tblout"
            dom = staging / f"{profile.stem}.domtblout"
            log = staging / f"{profile.stem}.log"

            command = [
                "hmmsearch",
                "--cpu", "4",
                "--tblout", str(tbl),
                "--domtblout", str(dom),
                str(profile),
                str(fasta),
            ]

            print("RUN:", crop, fasta.stem, profile.stem, flush=True)

            with log.open("x") as handle:
                subprocess.run(
                    command,
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    check=True,
                )

        # I check that each profile produced its tables and log before publishing.
        expected = {
            f"{profile.stem}.{suffix}"
            for profile in profiles
            for suffix in ("tblout", "domtblout", "log")
        }

        actual = {
            path.name for path in staging.iterdir()
            if path.is_file()
        }

        if not expected.issubset(actual):
            raise RuntimeError(
                "Incomplete HMMER output files: "
                + str(sorted(expected - actual))
            )

        if output.exists() or output.is_symlink():
            raise FileExistsError(
                f"Output directory already exists: {output}"
            )

        staging.rename(output)

    print("HMMER SAMPLE COMPLETED:", crop, fasta.stem)


if __name__ == "__main__":
    main()
