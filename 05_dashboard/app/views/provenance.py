"""Allergens, Samples, and Methods tabs: where the data came from and how it was screened."""

import pandas as pd
import streamlit as st
from data import with_protein_key

# From Part3_BLAST_HMMER/METHODOLOGY.md. Later steps are counted from the database.
PROTEINS_SEARCHED = 1_238_108
CANDIDATES_FOUND = 3_643

# AllergenOnline evidence categories, shortened for the table.
EVIDENCE = {
    "IgE plus basophil+ or SPT+": "IgE + skin or blood test",
    "IgE but no biological test": "IgE only",
}


def _fit(n_rows: int) -> int:
    """Table height that shows every row without scrolling."""
    return 35 * (n_rows + 1) + 3


def _family_link(family_id: str | None) -> str | None:
    if not family_id:
        return None
    if family_id.startswith("IPR"):
        return f"https://www.ebi.ac.uk/interpro/entry/InterPro/{family_id}/"
    if family_id.startswith("PANTHER "):
        return f"https://www.pantherdb.org/panther/family.do?clsAccession={family_id.split()[1]}"
    return None


def allergens(allergens: pd.DataFrame) -> None:
    st.caption(
        "The allergens we screened for: known allergenic proteins from WHO/IUIS and "
        "AllergenOnline, three per crop."
    )
    table = pd.DataFrame(
        {
            "Allergen": allergens["iuis_name"],
            "Crop": allergens["source_food"],
            "Family": allergens["protein_family"],
            "Evidence": allergens["allergen_evidence"].replace(EVIDENCE),
            "Protein record": "https://www.ncbi.nlm.nih.gov/protein/"
            + allergens["protein_accession"],
            "Family record": allergens["family_id"].map(_family_link),
        }
    ).sort_values(["Crop", "Allergen"])
    st.dataframe(
        table,
        hide_index=True,
        width="stretch",
        height=_fit(len(table)),
        column_config={
            "Family": st.column_config.TextColumn(width="large"),
            "Evidence": st.column_config.TextColumn(
                help="From AllergenOnline: whether patients' IgE antibodies bind the protein, "
                "and whether a skin-prick or basophil test confirmed it."
            ),
            "Protein record": st.column_config.LinkColumn(display_text=r".*/protein/(.*)"),
            "Family record": st.column_config.LinkColumn(display_text=r".*[=/](\w+)/?$"),
        },
    )


def samples(samples: pd.DataFrame) -> None:
    st.caption(
        "Published crop genomes from NCBI. Country is as reported to NCBI, often where the "
        "genome was sequenced, which isn't always where the variety is grown."
    )
    table = pd.DataFrame(
        {
            "Crop": samples["crop"],
            "Variety": samples["cultivar"].fillna("—"),
            "Country": samples["location"].fillna(samples["country"]),
            "Origin": samples["origin"],
            "Sequenced by": samples["submitter"],
            "Genome": "https://www.ncbi.nlm.nih.gov/datasets/genome/" + samples["accession"],
        }
    ).sort_values(["Crop", "Origin", "Country"])
    st.dataframe(
        table,
        hide_index=True,
        width="stretch",
        height=_fit(len(table)),
        column_config={
            "Genome": st.column_config.LinkColumn(display_text=r".*/genome/(.*)"),
        },
    )


def methods(hits: pd.DataFrame, n_samples: int) -> None:
    hits = with_protein_key(hits[hits["passes_threshold"]])
    candidates = hits[["sample_id", "query_id"]].drop_duplicates()
    distinct = hits[["sample_id", "protein"]].drop_duplicates()

    st.subheader("From genomes to matches")
    cols = st.columns(4)
    cols[0].metric("Crop proteins searched", f"{PROTEINS_SEARCHED:,}", help=f"{n_samples} genomes")
    cols[1].metric(
        "Matched an allergen",
        f"{CANDIDATES_FOUND:,}",
        help="BLAST against the allergen proteins, and HMMER against profiles of their families.",
    )
    cols[2].metric("Passed thresholds", f"{len(candidates):,}", help="See the table below.")
    cols[3].metric(
        "Distinct proteins",
        f"{len(distinct):,}",
        help="Identical sequences in a genome, usually alternate records of one gene, count once.",
    )

    st.subheader("Thresholds")
    st.markdown(
        "| Match | Identity | Coverage | E-value |\n"
        "| --- | --- | --- | --- |\n"
        "| BLAST, near-identical | ≥90% | ≥80% of the allergen | ≤10⁻⁵ |\n"
        "| BLAST, similar | 70–90% | ≥80% of the allergen | ≤10⁻⁵ |\n"
        "| HMMER only | — | ≥80% of the family profile | ≤10⁻⁵ |"
    )

    st.subheader("How the charts count")
    st.markdown(
        "- Overview and Closeness count only matches to the sample's own crop.\n"
        "- Related allergens shows matches in every crop.\n"
        "- Local means sequenced in the U.S.; imported means anywhere else."
    )
