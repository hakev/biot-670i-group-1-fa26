"""Load the team's real results into the dashboard database.

    pixi run init-db                          # create tables/views in an empty DATABASE_URL
    pixi run load-db                          # replace all rows in DATABASE_URL
    python -m etl.load --sqlite data/real.sqlite  # write a fresh local SQLite file instead

Phase 3/4 results are read straight from Bash's Part3_BLAST_HMMER/ folder (see etl/part3.py).
Allergens come from the Phase 1 metadata in etl/reference.py.
"""

import argparse
from pathlib import Path
from typing import cast

import pandas as pd
from etl.db import REPO_ROOT, apply_schema, get_engine
from etl.part3 import read_part3
from sqlalchemy import Engine, text

PART3_DIR = REPO_ROOT / "Part3_BLAST_HMMER"
LOAD_ORDER = ["allergens", "samples", "hits", "variants"]


def load_tables(engine: Engine, tables: dict[str, pd.DataFrame]) -> None:
    """Replace every row in one transaction, so a failed load leaves the old data in place."""
    with engine.begin() as conn:
        for name in reversed(LOAD_ORDER):
            conn.execute(text(f"DELETE FROM {name}"))
        for name in LOAD_ORDER:
            tables[name].to_sql(name, conn, if_exists="append", index=False, chunksize=1000)


def main() -> None:
    parser = argparse.ArgumentParser(description=cast(str, __doc__).splitlines()[0])
    parser.add_argument("--init-only", action="store_true", help="only create the schema")
    parser.add_argument("--part3-dir", type=Path, default=PART3_DIR, help="Bash's Part 3 folder")
    parser.add_argument("--sqlite", type=Path, help="write a fresh SQLite file at this path")
    args = parser.parse_args()

    if args.sqlite:
        args.sqlite.parent.mkdir(parents=True, exist_ok=True)
        args.sqlite.unlink(missing_ok=True)
        engine = get_engine(f"sqlite:///{args.sqlite}")
        apply_schema(engine)
    else:
        engine = get_engine()
    print(f"Database: {engine.url.render_as_string(hide_password=True)}")
    if args.init_only:
        if not args.sqlite:
            apply_schema(engine)
        print("Schema created.")
        return

    tables = read_part3(args.part3_dir)
    load_tables(engine, tables)
    print("Loaded " + ", ".join(f"{len(df)} {name}" for name, df in tables.items()))


if __name__ == "__main__":
    main()
