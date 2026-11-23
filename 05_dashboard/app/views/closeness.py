"""Closeness tab: how near each matching protein is to the known allergen."""

import pandas as pd
import plotly.express as px
import streamlit as st
from data import ORIGIN_ORDER, allergen_labels, apply_filters, own_crop_hits

BINS = ["Near-identical (≥90%)", "Similar (70–90%)", "Distant (<70%)", "Family only"]
# Each origin keeps its usual hue, darker for closer matches. Family-only is grey in both.
BIN_COLORS = {
    "local": ["#174a8c", "#2a78d6", "#a9c9f0", "#d4d4d4"],
    "imported": ["#8c3511", "#eb6834", "#f8bd9f", "#d4d4d4"],
    "unknown": ["#4a4948", "#898781", "#cfcecb", "#e8e8e8"],
}
TITLES = {"local": "Local (U.S.)", "imported": "Imported", "unknown": "Unknown origin"}


def render(hits_all: pd.DataFrame, filters: dict) -> None:
    hits = own_crop_hits(apply_filters(hits_all, filters))
    if hits.empty:
        st.info("No matches for the current filters.")
        return

    st.subheader(
        "How close are matches to the known allergen?",
        help="Each allergen-like gene, by its percent identity to the known allergen. Family "
        "only: shares the allergen's protein family but isn't a close sequence match.",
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

    for origin in [o for o in ORIGIN_ORDER if o in set(counts["origin"])]:
        st.markdown(f"**{TITLES[origin]}**")
        fig = px.bar(
            counts[counts["origin"] == origin],
            x="allergen",
            y="share",
            color="closeness",
            color_discrete_map=dict(zip(BINS, BIN_COLORS[origin], strict=True)),
            category_orders={"closeness": BINS, "allergen": order},
            custom_data=["n", "closeness"],
            labels={"allergen": "", "share": "Share of genes", "closeness": ""},
        )
        fig.update_traces(
            hovertemplate="%{customdata[1]}: %{y:.0%} (%{customdata[0]} genes)<extra></extra>",
            marker_line_width=0,
        )
        fig.update_yaxes(tickformat=".0%", range=[0, 1])
        fig.update_layout(
            height=320,
            xaxis_tickangle=0,
            bargap=0.3,
            margin={"t": 10},
            legend={"orientation": "h", "y": 1.12, "x": 0},
        )
        st.plotly_chart(fig, width="stretch", key=f"closeness_{origin}")
