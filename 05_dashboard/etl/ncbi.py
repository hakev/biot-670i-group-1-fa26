"""Save NCBI details (cultivar, submitter, study) for each genome assembly.

    python -m etl.ncbi --part3-dir ../03_screening      # rewrites etl/ncbi_assemblies.tsv

The output is committed, so loading the database doesn't need network access.
"""

import argparse
import json
import urllib.request
from pathlib import Path
from typing import cast

import pandas as pd
from etl.db import REPO_ROOT
from etl.part3 import _read_csvs, _sources

OUT_PATH = Path(__file__).with_name("ncbi_assemblies.tsv")
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/dataset_report"


def fetch(accessions: list[str]) -> pd.DataFrame:
    with urllib.request.urlopen(API.format(",".join(accessions)), timeout=60) as resp:
        reports = json.load(resp)["reports"]
    rows = []
    for r in reports:
        info = r["assembly_info"]
        attrs = {a["name"]: a.get("value") for a in info["biosample"].get("attributes", [])}
        rows.append(
            {
                "accession": r["accession"],
                "cultivar": r["organism"].get("infraspecific_names", {}).get("cultivar")
                or attrs.get("cultivar"),
                "assembly_name": info["assembly_name"],
                "submitter": info["submitter"],
                "bioproject": info["bioproject_accession"],
                "release_date": info["release_date"],
            }
        )
    out = pd.DataFrame(rows).sort_values("accession")
    missing = set(accessions) - set(out["accession"])
    if missing:
        raise RuntimeError(f"NCBI returned no report for {sorted(missing)}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=cast(str, __doc__).splitlines()[0])
    parser.add_argument("--part3-dir", type=Path, default=REPO_ROOT / "03_screening")
    args = parser.parse_args()
    geo = _read_csvs(_sources(args.part3_dir, "results", "Geographic_Candidate_Summary_*.csv"))
    out = fetch(sorted(geo["assembly_accession"]))
    out.to_csv(OUT_PATH, sep="\t", index=False)
    print(f"Wrote {len(out)} assemblies to {OUT_PATH}")


if __name__ == "__main__":
    main()
