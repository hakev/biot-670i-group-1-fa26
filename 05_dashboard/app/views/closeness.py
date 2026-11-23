"""Closeness tab: how near each matching protein is to the known allergen."""

import pandas as pd
import plotly.express as px
import streamlit as st
from data import ORIGIN_ORDER, allergen_labels, apply_filters, own_crop_hits

BINS = ["Near-identical (≥90%)", "Similar (70–90%)", "Distant (<70%)", "Family only (HMMER)"]
BIN_COLORS = dict(zip(BINS, ["#3f2a7a", "#7b62c2", "#c3b5ea", "#d4d4d4"], strict=True))


def render(hits_all: pd.DataFrame, filters: dict) -> None:
    hits = own_crop_hits(apply_filters(hits_all, filters))
    if hits.empty:
        st.info("No matches for the current filters.")
        return

    st.subheader(
        "How close are matches to the known allergen?",
        help="Each distinct protein is binned by its best BLAST identity to the allergen. "
        "Family only: matched the allergen's HMMER profile but not BLAST.",
    )

    keys = ["sample_id", "origin", "iuis_name", "source_food", "protein"]
    proteins = hits.groupby(keys)["pct_identity"].max().reset_index()
    proteins["closeness"] = pd.cut(
        proteins["pct_identity"], [0, 70, 90, 100.01], right=False, labels=BINS[2::-1]
    ).astype(object)
    proteins["closeness"] = proteins["closeness"].fillna(BINS[3])

    allergens, order = allergen_labels(hits)
    counts = (
        proteins.merge(allergens, on=["iuis_name", "source_food"])
        .groupby(["allergen", "origin", "closeness"])
        .size()
        .rename("n")
        .reset_index()
    )
    counts["share"] = counts["n"] / counts.groupby(["allergen", "origin"])["n"].transform("sum")

    origins = [o for o in ORIGIN_ORDER if o in set(counts["origin"])]
    fig = px.bar(
        counts,
        x="allergen",
        y="share",
        color="closeness",
        facet_row="origin",
        color_discrete_map=BIN_COLORS,
        category_orders={"closeness": BINS, "allergen": order, "origin": origins},
        custom_data=["n", "closeness"],
        labels={"allergen": "", "share": "Share of proteins", "closeness": ""},
    )
    fig.update_traces(
        hovertemplate="%{customdata[1]}: %{y:.0%} (%{customdata[0]} proteins)<extra></extra>",
        marker_line_width=0,
    )
    fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1].capitalize()))
    fig.update_yaxes(tickformat=".0%", range=[0, 1])
    fig.update_layout(
        height=220 * len(origins) + 80,
        xaxis_tickangle=0,
        bargap=0.3,
        legend={"orientation": "h", "y": 1.08, "x": 0},
    )
    st.plotly_chart(fig, width="stretch")
