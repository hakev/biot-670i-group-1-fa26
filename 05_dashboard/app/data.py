"""Data access, sidebar filters, and page chrome for the dashboard."""

import os
from datetime import timedelta
from pathlib import Path

import pandas as pd
import streamlit as st

DEV_DB_PATH = Path(__file__).resolve().parents[1] / "data" / "dev.sqlite"
CACHE_TTL = timedelta(minutes=10)

# Fixed colors so an origin keeps its color no matter what's filtered.
ORIGIN_COLORS = {"local": "#2a78d6", "imported": "#eb6834", "unknown": "#898781"}
ORIGIN_ORDER = ["local", "imported", "unknown"]
SEQUENTIAL_ORANGE = ["#fde4d8", "#f8bd9f", "#f19166", "#eb6834", "#c4501f", "#8c3511"]

DISCLAIMER = (
    "Matches are **potential sequence-based allergen signals**, not evidence that a food "
    "causes an allergic reaction."
)


def database_url() -> str:
    return os.environ.get("DATABASE_URL") or f"sqlite:///{DEV_DB_PATH}"


def using_dev_db() -> bool:
    return database_url() == f"sqlite:///{DEV_DB_PATH}"


def setup_page() -> None:
    st.set_page_config(page_title="Allergen Gene Tracker", layout="wide")
    st.title("Allergen Gene Tracker: local vs. imported")
    # The fake-data generator gives every sample a "FAKE..." accession.
    if load_samples()["accession"].str.startswith("FAKE").any():
        st.warning("Showing **fake data** from the dev database.", icon="🧪")


def footer() -> None:
    st.divider()
    st.caption(DISCLAIMER)


def _query(sql: str) -> pd.DataFrame:
    if using_dev_db() and not DEV_DB_PATH.exists():
        st.error("No dev database found. Run `pixi run fake-db` first.")
        st.stop()
    conn = st.connection("allergen_db", type="sql", url=database_url())
    return conn.query(sql, ttl=CACHE_TTL)


def load_hits() -> pd.DataFrame:
    df = _query("SELECT * FROM v_hits")
    return df.astype({"passes_threshold": bool})


def load_samples() -> pd.DataFrame:
    return _query("SELECT * FROM samples")


def sidebar_filters(hits: pd.DataFrame) -> dict:
    """Render the sidebar filters and return the selections."""
    with st.sidebar:
        st.header("Filters")
        filters = {
            "crop": st.multiselect("Crop", sorted(hits["crop"].unique()), key="f_crop"),
            "origin": st.multiselect(
                "Origin",
                [o for o in ORIGIN_ORDER if o in set(hits["origin"])],
                key="f_origin",
                help="U.S. samples are local; samples from other countries are imported.",
            ),
            "iuis_name": st.multiselect(
                "Allergen", sorted(hits["iuis_name"].unique()), key="f_allergen"
            ),
            "method": st.multiselect("Method", sorted(hits["method"].unique()), key="f_method"),
            "passes_threshold": st.toggle(
                "Only matches passing thresholds", value=True, key="f_pass"
            ),
        }
        st.caption("Leave a filter empty to include everything.")
    return filters


def apply_filters(df: pd.DataFrame, filters: dict) -> pd.DataFrame:
    """Apply whichever filters this frame has columns for. Empty selections mean 'all'."""
    mask = pd.Series(True, index=df.index)
    for col, value in filters.items():
        if col not in df.columns:
            continue
        if col == "passes_threshold":
            if value:
                mask &= df[col].astype(bool)
        elif value:
            mask &= df[col].isin(value)
    return df[mask]


def detection_rate(hits: pd.DataFrame, samples: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """Share of samples in each group with at least one matching hit.

    `by` can include sample columns and `iuis_name`. Denominators come from `samples`, so a
    group with zero matches still shows up as 0%.
    """
    sample_cols = [c for c in by if c in samples.columns]
    totals = samples.groupby(sample_cols).size().rename("n_samples").reset_index()
    detected = hits.groupby(by)["sample_id"].nunique().rename("n_detected").reset_index()
    if "iuis_name" in by:
        allergens = pd.DataFrame({"iuis_name": sorted(hits["iuis_name"].unique())})
        totals = totals.merge(allergens, how="cross")
    out = totals.merge(detected, on=by, how="left").fillna({"n_detected": 0})
    out["rate"] = out["n_detected"] / out["n_samples"]
    return out
