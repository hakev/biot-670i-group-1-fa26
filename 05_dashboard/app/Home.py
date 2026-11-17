import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from data import (
    METRICS,
    ORIGIN_COLORS,
    ORIGIN_ORDER,
    SEQUENTIAL_ORANGE,
    apply_filters,
    footer,
    load_hits,
    metric_picker,
    sample_allergen_metrics,
    setup_page,
    sidebar_filters,
    summarize,
)

setup_page()
st.markdown("U.S. samples are local; samples from any other country are imported.")

hits_all = load_hits()
filters = sidebar_filters(hits_all)
metric = metric_picker()
hits = apply_filters(hits_all, filters)
# Relative copies need every origin in the baseline, so filter origin after computing them.
metrics = sample_allergen_metrics(apply_filters(hits_all, filters | {"origin": []}))
if filters["origin"]:
    metrics = metrics[metrics["origin"].isin(filters["origin"])]
m = METRICS[metric]

if hits.empty:
    st.info("No matches for the current filters.")
    st.stop()

if metrics[metric].isna().all():
    st.info(f"No {m['label'].lower()} values for the current filters (HMMER has no identity).")
    st.stop()

st.subheader(f"{m['label']} by country")
st.caption(
    m["help"]
    + {
        "relative": " Uses each sample's total over its crop's allergens, averaged over the"
        " country's samples.",
        "copies": " Summed over the crop's allergens and averaged over the country's samples."
        " Wheat carries more copies than other crops, so pick one crop or use relative copies"
        " to compare countries fairly.",
        "identity": " Averaged over the crop's allergens and the country's samples.",
    }[metric]
)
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
st.plotly_chart(fig, use_container_width=True)

# Allergen axis labels show the allergen's crop underneath, grouped by crop.
allergens = hits[["iuis_name", "source_food"]].drop_duplicates()
allergens["allergen"] = allergens["iuis_name"] + "<br>" + allergens["source_food"]
allergen_order = allergens.sort_values(["source_food", "iuis_name"])["allergen"].tolist()
hits = hits.merge(allergens[["iuis_name", "allergen"]], on="iuis_name")

st.subheader(f"{m['label']} by allergen")
st.caption(m["help"] + " Averaged over samples of the allergen's own crop.")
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
    category_orders={"origin": ORIGIN_ORDER, "allergen": allergen_order},
    custom_data=["n_samples", "crop", "iuis_name"],
    labels={"allergen": "Allergen", "value": m["axis"], "origin": "Origin"},
)
fig.update_traces(
    hovertemplate=f"%{{customdata[2]}}: %{{y:{m['format']}}} "
    "(mean of %{customdata[0]} %{customdata[1]} samples)<extra></extra>",
    marker_line_width=0,
)
fig.update_layout(xaxis_tickangle=0, bargap=0.3, bargroupgap=0.05)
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
