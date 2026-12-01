#!/usr/bin/env python3
"""Draw a sequence logo for each HMM profile, for the dashboard's Methods tab.

Each logo shows the profile's match-state emission probabilities as information content
(bits) against HMMER's default amino-acid background, wrapped onto several rows for long
profiles. Letters under 0.03 bits are left out. Writes one PNG per profile plus index.csv, which names the allergens each profile
represents and how many distinct homologs built it.

    pixi run -e screening python 03_screening/scripts/plot_hmm_logos.py
"""

import argparse
import csv
import math
import re
from pathlib import Path

import logomaker
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from build_hmm_profiles import unique_sequences  # noqa: E402
from paths import HMM_PROFILES, HOMOLOGS, REPO_ROOT, RESULTS  # noqa: E402

ALLERGEN_METADATA = REPO_ROOT / "01_allergen_reference" / "allergen_metadata.csv"
OUTPUT = RESULTS / "hmm_logos"
PER_ROW = 70
MIN_BITS = 0.03

# HMMER's default background (Easel's BLOSUM62 composition), in HMMER's alphabet order.
BACKGROUND = dict(zip(
    "ACDEFGHIKLMNPQRSTVWY",
    [0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198,
     0.0590092, 0.0594422, 0.0963728, 0.0237718, 0.0414386, 0.0482904, 0.0395639,
     0.0540978, 0.0683364, 0.0540687, 0.0673417, 0.0114135, 0.0304133],
))  # fmt: skip


def match_emissions(profile: Path) -> pd.DataFrame:
    """Match-state emission probabilities, one row per profile position."""
    lines = profile.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("HMM "))
    alphabet = lines[start].split()[1:]
    rows = []
    for line in lines[start + 2 :]:
        fields = line.split()
        if fields and fields[0].isdigit():
            rows.append([math.exp(-float(x)) for x in fields[1 : 1 + len(alphabet)]])
    probs = pd.DataFrame(rows, columns=alphabet, index=range(1, len(rows) + 1))
    return probs.div(probs.sum(axis=1), axis=0)


def draw(probs: pd.DataFrame, path: Path) -> None:
    info = logomaker.transform_matrix(
        probs, from_type="probability", to_type="information",
        background=[BACKGROUND[c] for c in probs.columns],
    )
    # Drop letters too small to read, so each column shows only what the profile favors.
    info = info.where(info >= MIN_BITS, 0.0)
    n_rows = math.ceil(len(info) / PER_ROW)
    fig, axes = plt.subplots(n_rows, 1, figsize=(11, 1.5 * n_rows), squeeze=False)
    top = max(info.sum(axis=1).max(), 1.0)
    for row, ax in enumerate(axes[:, 0]):
        chunk = info.iloc[row * PER_ROW : (row + 1) * PER_ROW]
        logomaker.Logo(chunk, ax=ax, color_scheme="chemistry", vpad=0.05, width=0.9)
        ax.set_xlim(chunk.index[0] - 0.5, chunk.index[0] + PER_ROW - 0.5)
        ax.set_ylim(0, top)
        ax.set_ylabel("bits", fontsize=8)
        ax.set_xticks([p for p in chunk.index if p % 10 == 0 or p == 1])
        ax.tick_params(labelsize=7)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=110, facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Sarah's table numbers the allergens 1-9; homolog files are named after those numbers.
    with ALLERGEN_METADATA.open(newline="", encoding="utf-8-sig") as f:
        by_number = {row["Allergen"].strip(): row["IUIS Allergen"].strip() for row in csv.DictReader(f)}

    index = []
    for homologs in sorted(HOMOLOGS.glob("*.fasta")):
        name = homologs.stem.replace(",", "_")
        numbers = re.match(r"Allergen([\d,]+)_", homologs.stem).group(1).split(",")
        probs = match_emissions(HMM_PROFILES / f"{name}.hmm")
        draw(probs, args.output_dir / f"{name}.png")
        index.append({
            "profile": name,
            "allergens": "; ".join(by_number[n] for n in numbers),
            "homologs": unique_sequences(homologs).count(">"),
            "length": len(probs),
        })  # fmt: skip
        print("DREW:", name, len(probs), "positions", flush=True)

    pd.DataFrame(index).to_csv(args.output_dir / "index.csv", index=False)


if __name__ == "__main__":
    main()
