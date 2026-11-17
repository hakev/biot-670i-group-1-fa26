"""Shared database helpers for the loader and the fake-data generator."""

import os
import re
from pathlib import Path

from sqlalchemy import Engine, create_engine, text

REPO_ROOT = Path(__file__).resolve().parents[2]
SCHEMA_PATH = REPO_ROOT / "db" / "schema.sql"
DEV_DB_PATH = REPO_ROOT / "05_dashboard" / "data" / "dev.sqlite"


def database_url() -> str:
    """`DATABASE_URL` if set (production Postgres), else the local SQLite dev database."""
    return os.environ.get("DATABASE_URL") or f"sqlite:///{DEV_DB_PATH}"


def get_engine(url: str | None = None) -> Engine:
    return create_engine(url or database_url())


def schema_statements() -> list[str]:
    sql = re.sub(r"--.*$", "", SCHEMA_PATH.read_text(), flags=re.MULTILINE)
    return [stmt.strip() for stmt in sql.split(";") if stmt.strip()]


def drop_schema(engine: Engine) -> None:
    """Drop the dashboard's views and tables (and their data) if they exist."""
    with engine.begin() as conn:
        for view in ["v_variants", "v_hits"]:
            conn.execute(text(f"DROP VIEW IF EXISTS {view}"))
        for table in ["variants", "hits", "samples", "allergens"]:
            conn.execute(text(f"DROP TABLE IF EXISTS {table}"))


def apply_schema(engine: Engine) -> None:
    """Create all tables and views. Expects an empty database."""
    with engine.begin() as conn:
        for stmt in schema_statements():
            conn.execute(text(stmt))
