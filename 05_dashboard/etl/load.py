"""Load the phase handoff files into the dashboard database.

    pixi run init-db   # create tables/views in an empty database (DATABASE_URL)
    pixi run load-db   # load the handoff TSVs (not implemented yet)

The handoff files and their columns are described in db/README.md.
"""

import argparse
from typing import cast

from etl.db import REPO_ROOT, apply_schema, get_engine

HANDOFF_FILES = {
    "allergens": REPO_ROOT / "01_allergen_reference" / "allergens.tsv",
    "samples": REPO_ROOT / "02_crop_data" / "samples.tsv",
    "hits": REPO_ROOT / "03_screening" / "hits.tsv",
    "variants": REPO_ROOT / "04_variants" / "variants.tsv",
}


def load_all(engine) -> None:
    # TODO(Rohan): once the handoff formats are agreed, read each TSV, assign IDs, map
    # accession/iuis_name/hit_key to foreign keys, and insert in dependency order
    # (allergens, samples, hits, variants).
    missing = [str(p.relative_to(REPO_ROOT)) for p in HANDOFF_FILES.values() if not p.exists()]
    raise NotImplementedError(
        "Loading real results isn't implemented yet. Missing handoff files: " + ", ".join(missing)
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=cast(str, __doc__).splitlines()[0])
    parser.add_argument("--init-only", action="store_true", help="only create the schema")
    args = parser.parse_args()

    engine = get_engine()
    print(f"Database: {engine.url.render_as_string(hide_password=True)}")
    if args.init_only:
        apply_schema(engine)
        print("Schema created.")
        return
    load_all(engine)


if __name__ == "__main__":
    main()
