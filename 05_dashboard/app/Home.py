import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from data import (
    ORIGIN_COLORS,
    ORIGIN_ORDER,
    SEQUENTIAL_ORANGE,
    apply_filters,
    detection_rate,
    footer,
    load_hits,
    load_samples,
    setup_page,
    sidebar_filters,
)

setup_page()
st.markdown("U.S. samples are local; samples from any other country are imported.")

hits_all = load_hits()
filters = sidebar_filters(hits_all)
hits = apply_filters(hits_all, filters)
samples = apply_filters(load_samples(), filters)

if hits.empty:
    st.info("No matches for the current filters.")
    st.stop()

st.subheader("Samples by country")
by_country = detection_rate(hits, samples, ["country", "country_iso3"])
is_us = by_country["country_iso3"] == "USA"
hover = (
    "<b>%{hovertext}</b><br>%{z:.0%} (%{customdata[0]} of %{customdata[1]} samples)<extra></extra>"
)
fig = px.choropleth(
    by_country[~is_us],
    locations="country_iso3",
    color="rate",
    hover_name="country",
    custom_data=["n_detected", "n_samples"],
    color_continuous_scale=SEQUENTIAL_ORANGE,
    range_color=[0, 1],
    labels={"rate": "Samples with a match"},
)
fig.update_traces(hovertemplate=hover)
us = by_country[is_us]
if not us.empty:
    # Solid "local" fill for the U.S., outside the color scale.
    fig.add_trace(
        go.Choropleth(
            locations=us["country_iso3"],
            z=us["rate"],
            hovertext=us["country"],
            customdata=us[["n_detected", "n_samples"]],
            colorscale=[[0, ORIGIN_COLORS["local"]], [1, ORIGIN_COLORS["local"]]],
            showscale=False,
            hovertemplate=hover,
        )
    )
fig.update_coloraxes(colorbar_tickformat=".0%")
fig.update_geos(
    showframe=False,
    showcountries=True,
    projection_type="natural earth",
    projection_rotation_lon=0,
    lonaxis_range=[-180, 180],
    lataxis_range=[-60, 85],
)
fig.update_layout(height=480, margin={"l": 0, "r": 0, "t": 0, "b": 0})
st.plotly_chart(fig, use_container_width=True)

# Allergen axis labels show the allergen's crop underneath, grouped by crop.
allergens = hits[["iuis_name", "source_food"]].drop_duplicates()
allergens["allergen"] = allergens["iuis_name"] + "<br>" + allergens["source_food"]
allergen_order = allergens.sort_values(["source_food", "iuis_name"])["allergen"].tolist()
hits = hits.merge(allergens[["iuis_name", "allergen"]], on="iuis_name")

st.subheader("Detection rate by allergen")
st.caption("Share of samples of each allergen's source food (e.g. peanut samples for Ara h 1).")
rates = (
    detection_rate(hits, samples, ["crop", "origin", "iuis_name"])
    .merge(allergens, on="iuis_name")
    .query("crop == source_food")
)
fig = px.bar(
    rates,
    x="allergen",
    y="rate",
    color="origin",
    barmode="group",
    color_discrete_map=ORIGIN_COLORS,
    category_orders={"origin": ORIGIN_ORDER, "allergen": allergen_order},
    custom_data=["n_detected", "n_samples", "crop", "iuis_name"],
    labels={"allergen": "Allergen", "rate": "Samples with a match", "origin": "Origin"},
)
fig.update_traces(
    hovertemplate="%{customdata[3]}: %{y:.0%} "
    "(%{customdata[0]} of %{customdata[1]} %{customdata[2]} samples)<extra></extra>",
    marker_line_width=0,
)
fig.update_layout(
    yaxis_tickformat=".0%", yaxis_range=[0, 1], xaxis_tickangle=0, bargap=0.3, bargroupgap=0.05
)
st.plotly_chart(fig, use_container_width=True)

st.subheader("Sequence identity of BLAST matches")
fig = px.box(
    hits.dropna(subset=["pct_identity"]),
    x="allergen",
    y="pct_identity",
    color="origin",
    color_discrete_map=ORIGIN_COLORS,
    category_orders={"origin": ORIGIN_ORDER, "allergen": allergen_order},
    points="all",
    custom_data=["accession", "country"],
    labels={"allergen": "Allergen", "pct_identity": "Identity (%)", "origin": "Origin"},
)
fig.update_layout(xaxis_tickangle=0)
fig.update_traces(
    hoveron="points",
    hovertemplate="%{customdata[0]} (%{customdata[1]})<br>%{y:.1f}% identity<extra></extra>",
)
st.plotly_chart(fig, use_container_width=True)

footer()
