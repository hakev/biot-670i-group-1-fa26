"""Methods tab: how the genomes were screened, the HMM profiles, and how to rerun it."""

import io
import zipfile
from pathlib import Path

import pandas as pd
import streamlit as st
from data import with_protein_key

REPO_ROOT = Path(__file__).resolve().parents[3]
SCREENING = REPO_ROOT / "03_screening"
REFERENCE_FASTA = SCREENING / "data" / "allergens_protein_clean.fasta"
HMM_PROFILES = SCREENING / "data" / "hmm_profiles"
CANDIDATES = SCREENING / "data" / "Filtered_Protein_Candidates_2026-10-24.csv"
HMM_LOGOS = SCREENING / "results" / "hmm_logos"
HOMOLOGS = REPO_ROOT / "01_allergen_reference" / "homologs"
DEFAULT_PROFILE = "Allergen2_Betv1"
GITHUB_URL = "https://github.com/hakev/biot-670i-group-1-fa26/"

# Proteins searched and initial matches per screening run (the original run and each
# supplement), from 03_screening/METHODOLOGY.md and the supplements' own runs. Later steps
# are counted from the database.
FUNNEL_FILES = [
    *SCREENING.glob("results/Screening_Funnel_*.csv"),
    *SCREENING.glob("supplements/*/results/Screening_Funnel_*.csv"),
]

THRESHOLDS = pd.DataFrame(
    [
        ("BLAST, near-identical", "≥90%", "≥80% of the allergen", "≤1e-5"),
        ("BLAST, similar", "70–90%", "≥80% of the allergen", "≤1e-5"),
        ("HMMER only", "—", "≥80% of the family profile", "≤1e-5"),
    ],
    columns=["Match", "Identity", "Coverage", "E-value"],
)


def render(hits: pd.DataFrame) -> None:
    _funnel(hits)
    st.subheader("Thresholds")
    st.dataframe(THRESHOLDS, hide_index=True, width="stretch")
    _profiles()
    _reproduce()
    _github_link(GITHUB_URL)


def _funnel(hits: pd.DataFrame) -> None:
    hits = with_protein_key(hits[hits["passes_threshold"]])
    candidates = hits[["sample_id", "query_id"]].drop_duplicates()
    distinct = hits[["sample_id", "protein"]].drop_duplicates()

    funnel = pd.concat([pd.read_csv(path) for path in FUNNEL_FILES]).sum()

    st.subheader("From genomes to matches")
    cols = st.columns(4)
    cols[0].metric(
        "Crop proteins searched",
        f"{funnel['proteins_searched']:,}",
        help=f"{funnel['genomes']} genomes",
    )
    cols[1].metric(
        "Matched an allergen",
        f"{funnel['initial_candidates']:,}",
        help="BLAST against the allergen proteins, and HMMER against profiles of their families.",
    )
    cols[2].metric("Passed thresholds", f"{len(candidates):,}", help="See the table below.")
    cols[3].metric(
        "Distinct proteins",
        f"{len(distinct):,}",
        help="Identical sequences in a genome, usually alternate records of one gene, count once.",
    )


def _profiles() -> None:
    index_path = HMM_LOGOS / "index.csv"
    if not index_path.is_file():
        return
    index = pd.read_csv(index_path)
    st.subheader(
        "Allergen family profiles",
        help="HMMER searches with one profile per protein family, built from related proteins. "
        "Taller letters are amino acids the family keeps at that position.",
    )
    labels = {
        row.profile: f"{row.allergens.replace('; ', ' and ')} ({row.homologs} proteins)"
        for row in index.itertuples()
    }
    options = list(labels)
    # Bet v 1-type Gly m 4 is short, well defined, and discussed in the report.
    default = options.index(DEFAULT_PROFILE) if DEFAULT_PROFILE in options else 0
    profile = st.selectbox("Profile", options, index=default, format_func=labels.get)
    st.image(str(HMM_LOGOS / f"{profile}.png"), width="stretch")


@st.cache_data
def _zip(folder: Path, pattern: str) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(folder.glob(pattern)):
            archive.write(path, f"{folder.name}/{path.name}")
    return buffer.getvalue()


def _reproduce() -> None:
    st.subheader("Run it yourself")
    st.markdown(
        "1. Download the genomes in the Samples tab from NCBI, and keep proteins that match "
        "their own coding sequence.\n"
        "2. Search them with BLASTP against the allergen proteins, and with HMMER `hmmsearch` "
        "against the family profiles.\n"
        "3. Keep matches that pass the thresholds. A BLAST match decides when there is one; "
        "HMMER counts only for proteins with no BLAST match.\n\n"
        "Tools: BLAST+ 2.17, HMMER 3.4, and MAFFT 7.526 to align each family."
    )
    downloads = [
        ("Thresholds", THRESHOLDS.to_csv(index=False), "thresholds.csv", "text/csv"),
        (
            "Allergen proteins",
            REFERENCE_FASTA.read_bytes(),
            "allergen_proteins.fasta",
            "text/plain",
        ),
        ("Family profiles", _zip(HMM_PROFILES, "*.hmm"), "hmm_profiles.zip", "application/zip"),
        ("Family members", _zip(HOMOLOGS, "*.fasta"), "family_members.zip", "application/zip"),
        ("Matches", CANDIDATES.read_bytes(), "filtered_matches.csv", "text/csv"),
    ]
    cols = st.columns(len(downloads))
    for col, (label, data, name, mime) in zip(cols, downloads, strict=True):
        col.download_button(label, data, file_name=name, mime=mime, width="stretch")


def _github_link(url: str) -> None:
   st.caption(f"Visit the [GitHub repository]({url}) to download the necessary code.")
