"""Related allergens tab: where each allergen's protein family shows up in every crop."""

import pandas as pd
import plotly.express as px
import streamlit as st
from data import SEQUENTIAL_ORANGE, apply_filters, with_protein_key


def render(hits_all: pd.DataFrame, samples_all: pd.DataFrame, filters: dict) -> None:
    hits = with_protein_key(apply_filters(hits_all, filters))
    samples = apply_filters(samples_all, filters)
    if hits.empty or samples.empty:
        st.info("No matches for the current filters.")
        return

    st.subheader(
        "Where each allergen's relatives show up",
        help="Distinct proteins per sample matching each allergen, by the crop they were found "
        "in. Off-crop matches share a protein family, which can mean cross-reactivity but "
        "doesn't prove it.",
    )

    per_sample = (
        hits.groupby(["iuis_name", "source_food", "protein_family", "sample_id", "crop"])
        ["protein"].nunique()
        .rename("proteins")
        .reset_index()
    )  # fmt: skip
    # Average over every sample of the crop, so crops where the allergen never matched count
    # as zero instead of being left out.
    grid = (
        per_sample.groupby(["iuis_name", "source_food", "protein_family", "crop"])["proteins"]
        .sum()
        .reset_index()
    )
    grid["per_sample"] = grid["proteins"] / grid["crop"].map(samples.groupby("crop").size())
    grid["row"] = grid["iuis_name"] + " (" + grid["source_food"] + ")"
    rows = grid.sort_values(["source_food", "iuis_name"])["row"].unique()
    crops = sorted(samples["crop"].unique())
    z = grid.pivot(index="row", columns="crop", values="per_sample").reindex(
        index=rows, columns=crops
    )
    family = grid.drop_duplicates("row").set_index("row")["protein_family"].reindex(rows)

    # Own-crop cells can be far larger (e.g. wheat's own Tri tu 14), so cap the colors at the
    # largest off-crop value to keep the off-crop cells, the point of this chart, readable.
    off_crop = grid.loc[grid["crop"] != grid["source_food"], "per_sample"]
    fig = px.imshow(
        z.fillna(0),
        text_auto=".1f",
        aspect="auto",
        zmin=0,
        zmax=off_crop.max() if not off_crop.empty else None,
        color_continuous_scale=["#ffffff", *SEQUENTIAL_ORANGE],
        labels={"x": "Found in", "y": "Allergen (source crop)", "color": "Proteins per sample"},
    )
    fig.update_traces(
        customdata=[[f] * len(crops) for f in family],
        hovertemplate="%{y} in %{x}: %{z:.1f} proteins per sample<br>"
        "Family: %{customdata}<extra></extra>",
    )
    fig.update_xaxes(side="top", title=None)
    fig.update_layout(height=60 + 40 * len(rows), margin={"t": 40})
    st.plotly_chart(fig, width="stretch")
