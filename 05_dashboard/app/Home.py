import plotly.express as px
import streamlit as st
from data import (
    ORIGIN_COLORS,
    ORIGIN_ORDER,
    SEQUENTIAL_BLUE,
    apply_filters,
    detection_rate,
    footer,
    load_hits,
    load_samples,
    setup_page,
    sidebar_filters,
)

setup_page()
st.markdown("U.S. samples are **local**; samples from any other country are **imported**.")

hits_all = load_hits()
filters = sidebar_filters(hits_all)
hits = apply_filters(hits_all, filters)
samples = apply_filters(load_samples(), filters)

if hits.empty:
    st.info("No matches for the current filters.")
    st.stop()

st.subheader("Samples by country")
by_country = detection_rate(hits, samples, ["country", "country_iso3"])
fig = px.choropleth(
    by_country,
    locations="country_iso3",
    color="rate",
    hover_name="country",
    custom_data=["n_detected", "n_samples"],
    color_continuous_scale=SEQUENTIAL_BLUE,
    range_color=[0, 1],
    labels={"rate": "Samples with a match"},
)
fig.update_traces(
    hovertemplate="<b>%{hovertext}</b><br>%{z:.0%} "
    "(%{customdata[0]} of %{customdata[1]} samples)<extra></extra>"
)
fig.update_coloraxes(colorbar_tickformat=".0%")
fig.update_geos(showframe=False, showcountries=True, projection_type="natural earth")
fig.update_layout(height=480, margin={"l": 0, "r": 0, "t": 0, "b": 0})
st.plotly_chart(fig, use_container_width=True)

st.subheader("Detection rate by allergen")
st.caption("Share of samples of each allergen's source food (e.g. peanut samples for Ara h 1).")
source_food = hits[["iuis_name", "source_food"]].drop_duplicates()
rates = (
    detection_rate(hits, samples, ["crop", "origin", "iuis_name"])
    .merge(source_food, on="iuis_name")
    .query("crop == source_food")
)
fig = px.bar(
    rates,
    x="iuis_name",
    y="rate",
    color="origin",
    barmode="group",
    color_discrete_map=ORIGIN_COLORS,
    category_orders={"origin": ORIGIN_ORDER},
    custom_data=["n_detected", "n_samples", "crop"],
    labels={"iuis_name": "Allergen", "rate": "Samples with a match", "origin": "Origin"},
)
fig.update_traces(
    hovertemplate="%{x}: %{y:.0%} "
    "(%{customdata[0]} of %{customdata[1]} %{customdata[2]} samples)<extra></extra>",
    marker_line_width=0,
)
fig.update_layout(yaxis_tickformat=".0%", yaxis_range=[0, 1], bargap=0.3, bargroupgap=0.05)
st.plotly_chart(fig, use_container_width=True)

st.subheader("Sequence identity of BLAST matches")
fig = px.box(
    hits.dropna(subset=["pct_identity"]),
    x="iuis_name",
    y="pct_identity",
    color="origin",
    color_discrete_map=ORIGIN_COLORS,
    category_orders={"origin": ORIGIN_ORDER},
    points="all",
    custom_data=["accession", "country"],
    labels={"iuis_name": "Allergen", "pct_identity": "Identity (%)", "origin": "Origin"},
)
fig.update_traces(
    hoveron="points",
    hovertemplate="%{customdata[0]} (%{customdata[1]})<br>%{y:.1f}% identity<extra></extra>",
)
st.plotly_chart(fig, use_container_width=True)

footer()
