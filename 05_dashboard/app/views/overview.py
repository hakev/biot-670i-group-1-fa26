"""Overview tab: map, metric by allergen, and identity of BLAST matches."""

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from data import (
    METRICS,
    ORIGIN_COLORS,
    ORIGIN_ORDER,
    SEQUENTIAL_ORANGE,
    allergen_labels,
    apply_filters,
    metric_picker,
    own_crop_hits,
    sample_allergen_metrics,
    summarize,
)


def render(hits_all: pd.DataFrame, filters: dict) -> None:
    hits = apply_filters(hits_all, filters)
    if hits.empty:
        st.info("No matches for the current filters.")
        return

    metric = metric_picker()
    m = METRICS[metric]
    # Relative copy numbers need every origin in the baseline, so filter origin afterwards.
    metrics = sample_allergen_metrics(apply_filters(hits_all, filters | {"origin": []}))
    if filters["origin"]:
        metrics = metrics[metrics["origin"].isin(filters["origin"])]
    if metrics[metric].isna().all():
        st.info(f"No {m['label'].lower()} values for the current filters (HMMER has no identity).")
        return

    _map(metrics, metric, m)
    allergens, order = allergen_labels(hits)
    _by_allergen(metrics, metric, m, allergens, order)
    _identity_box(hits.merge(allergens[["iuis_name", "allergen"]], on="iuis_name"), order)


def _map(metrics: pd.DataFrame, metric: str, m: dict) -> None:
    st.subheader(f"{m['label']} by country", help=m["country"])
    by_country = summarize(metrics, metric, ["country", "country_iso3"])
    is_us = by_country["country_iso3"] == "USA"
    hover = (
        f"<b>%{{hovertext}}</b><br>%{{z:{m['format']}}} (mean of %{{customdata[0]}} samples)"
        "<extra></extra>"
    )
    fig = px.choropleth(
        by_country[~is_us],
        locations="country_iso3",
        color="value",
        hover_name="country",
        custom_data=["n_samples"],
        color_continuous_scale=SEQUENTIAL_ORANGE,
        # Copy number starts at zero so small differences don't look large.
        range_color=[0, by_country["value"].max()] if metric != "identity" else None,
        labels={"value": m["axis"]},
    )
    fig.update_traces(hovertemplate=hover)
    us = by_country[is_us]
    if not us.empty:
        # Solid "local" fill for the U.S., outside the color scale.
        fig.add_trace(
            go.Choropleth(
                locations=us["country_iso3"],
                z=us["value"],
                hovertext=us["country"],
                customdata=us[["n_samples"]],
                colorscale=[[0, ORIGIN_COLORS["local"]], [1, ORIGIN_COLORS["local"]]],
                showscale=False,
                hovertemplate=hover,
            )
        )
    fig.update_geos(
        showframe=False,
        showcountries=True,
        projection_type="natural earth",
        projection_rotation_lon=0,
        lonaxis_range=[-180, 180],
        lataxis_range=[-60, 85],
    )
    fig.update_layout(height=480, margin={"l": 0, "r": 0, "t": 0, "b": 0})
    st.plotly_chart(fig, width="stretch")


def _by_allergen(
    metrics: pd.DataFrame, metric: str, m: dict, allergens: pd.DataFrame, order: list[str]
) -> None:
    st.subheader(f"{m['label']} by allergen", help=m["allergen"])
    by_allergen = summarize(metrics, metric, ["crop", "origin", "iuis_name"]).merge(
        allergens, on="iuis_name"
    )
    fig = px.bar(
        by_allergen,
        x="allergen",
        y="value",
        color="origin",
        barmode="group",
        color_discrete_map=ORIGIN_COLORS,
        category_orders={"origin": ORIGIN_ORDER, "allergen": order},
        custom_data=["n_samples", "crop", "iuis_name"],
        labels={"allergen": "Allergen", "value": m["axis"], "origin": "Origin"},
    )
    fig.update_traces(
        hovertemplate=f"%{{customdata[2]}}: %{{y:{m['format']}}} "
        "(mean of %{customdata[0]} %{customdata[1]} samples)<extra></extra>",
        marker_line_width=0,
    )
    fig.update_layout(xaxis_tickangle=0, bargap=0.3, bargroupgap=0.05)
    st.plotly_chart(fig, width="stretch")


def _identity_box(hits: pd.DataFrame, order: list[str]) -> None:
    st.subheader(
        "Sequence identity of BLAST matches",
        help="Each point is a distinct protein matching an allergen from its sample's own crop.",
    )
    box_hits = (
        own_crop_hits(hits)
        .dropna(subset=["pct_identity"])
        .drop_duplicates(["sample_id", "iuis_name", "protein"])
    )
    fig = px.box(
        box_hits,
        x="allergen",
        y="pct_identity",
        color="origin",
        color_discrete_map=ORIGIN_COLORS,
        category_orders={"origin": ORIGIN_ORDER, "allergen": order},
        points="all",
        custom_data=["accession", "country"],
        labels={"allergen": "Allergen", "pct_identity": "Identity (%)", "origin": "Origin"},
    )
    fig.update_layout(xaxis_tickangle=0)
    fig.update_traces(
        hoveron="points",
        hovertemplate="%{customdata[0]} (%{customdata[1]})<br>%{y:.1f}% identity<extra></extra>",
    )
    st.plotly_chart(fig, width="stretch")
