import streamlit as st
from data import footer, load_allergens, load_hits, load_samples, setup_page, sidebar_filters
from views import closeness, methods, overview, provenance, related

setup_page()

hits = load_hits()
samples = load_samples()
filters = sidebar_filters(hits)

tabs = st.tabs(["Overview", "Related allergens", "Closeness", "Allergens", "Samples", "Methods"])
with tabs[0]:
    overview.render(hits, filters)
with tabs[1]:
    related.render(hits, samples, filters)
with tabs[2]:
    closeness.render(hits, filters)
with tabs[3]:
    provenance.allergens(load_allergens())
with tabs[4]:
    provenance.samples(samples)
with tabs[5]:
    methods.render(hits, len(samples))

footer()
