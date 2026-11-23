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


def load_allergens() -> pd.DataFrame:
    return _query("SELECT * FROM allergens")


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
        st.caption(
            "Empty means everything. Filters apply to Overview, Related allergens, and Closeness."
        )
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


# "help" explains the metric in the sidebar. "country" and "allergen" are the map and bar
# chart tooltips.
METRICS = {
    "relative": {
        "label": "Allergen gene abundance",
        "axis": "Allergen genes (× crop average)",
        "help": "Allergen-like genes in a sample, compared with a typical sample of its crop.",
        "country": "How many allergen-like genes a sample has, compared with a typical sample "
        "of the same crop. 1.0 = typical, 2.0 = twice as many. Mean per country.",
        "allergen": "How many genes like this allergen a sample has, compared with a typical "
        "sample of the same crop. 1.0 = typical, 2.0 = twice as many.",
        "format": ".2f",
    },
    "copies": {
        "label": "Allergen gene count",
        "axis": "Allergen-like genes per sample",
        "help": "How many allergen-like genes a sample has.",
        "country": "Allergen-like genes per sample, for the crop's allergens. Mean per country.",
        "allergen": "Genes like this allergen per sample.",
        "format": ".1f",
    },
    "identity": {
        "label": "Similarity",
        "axis": "Similarity to the allergen (%)",
        "help": "How closely a sample's best match resembles the known allergen.",
        "country": "Percent identity of each sample's closest match to the known allergens. "
        "Mean per country.",
        "allergen": "Percent identity of each sample's closest match to this allergen.",
        "format": ".1f",
    },
}


def metric_picker() -> str:
    """Control for the metric shown on the Overview map and bar chart."""
    return st.radio(
        "Metric",
        list(METRICS),
        format_func=lambda m: METRICS[m]["label"],
        key="f_metric",
        horizontal=True,
        help="\n\n".join(f"**{m['label']}:** {m['help']}" for m in METRICS.values()),
    )


def with_protein_key(hits: pd.DataFrame) -> pd.DataFrame:
    """Add a `protein` key for counting. Identical sequences in one sample, usually isoform
    records of the same gene, share one key so they count once."""
    return hits.assign(protein=hits["sequence_hash"].fillna(hits["query_id"]))


def own_crop_hits(hits: pd.DataFrame) -> pd.DataFrame:
    """Hits to allergens of the sample's own crop, with a `protein` key for counting.

    Matches to another crop's allergen (e.g. a peanut protein in the same family as a soybean
    allergen) are dropped. Those are shown on the Related allergens tab instead.
    """
    return with_protein_key(hits[hits["crop"] == hits["source_food"]])


def allergen_labels(hits: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Axis labels with the allergen's crop underneath, and their order (grouped by crop)."""
    allergens = hits[["iuis_name", "source_food"]].drop_duplicates()
    allergens["allergen"] = allergens["iuis_name"] + "<br>" + allergens["source_food"]
    order = allergens.sort_values(["source_food", "iuis_name"])["allergen"].tolist()
    return allergens, order


def sample_allergen_metrics(hits: pd.DataFrame) -> pd.DataFrame:
    """One row per (sample, allergen) with copy number, relative copy number, and best identity.

    Only counts allergens from the sample's own crop, so a wheat sample's matches to a
    soybean allergen's protein family don't count toward soybean. Relative copy numbers compare
    each sample with every sample in `hits` of the same crop, so pass hits that haven't been
    filtered by origin or the local/imported comparison loses its baseline.
    """
    own = own_crop_hits(hits)
    keys = ["sample_id", "accession", "crop", "country", "country_iso3", "origin", "iuis_name"]
    out = (
        own.groupby(keys)
        .agg(copies=("protein", "nunique"), identity=("pct_identity", "max"))
        .reset_index()
    )
    out["relative"] = out["copies"] / out.groupby(["crop", "iuis_name"])["copies"].transform("mean")
    return out


def summarize(metrics: pd.DataFrame, metric: str, by: list[str]) -> pd.DataFrame:
    """Mean of `metric` per group, over samples, with the sample count behind it.

    When `iuis_name` isn't in `by`, each sample is first reduced to one value: total copies,
    total copies relative to its crop's average total, or mean identity over its allergens.
    """
    if "iuis_name" not in by:
        keys = ["sample_id", "crop", *[c for c in by if c != "crop"]]
        if metric == "identity":
            metrics = metrics.groupby(keys)["identity"].mean().reset_index()
        else:
            metrics = metrics.groupby(keys)["copies"].sum().reset_index()
            if metric == "relative":
                crop_mean = metrics.groupby("crop")["copies"].transform("mean")
                metrics["relative"] = metrics["copies"] / crop_mean
    return (
        metrics.dropna(subset=[metric])
        .groupby(by)
        .agg(value=(metric, "mean"), n_samples=("sample_id", "nunique"))
        .reset_index()
    )
