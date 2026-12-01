# Allergen Gene Tracker in Imported and Local Foods

BIOT 670I Group 1, Fall 2026: Sarah Lima, Kevin Ha, Basheer Harb, and Rohan Grover.

This project screens published peanut, soybean, and wheat genomes for genes resembling nine known food allergens. It compares genomes registered in the United States ("local") with genomes from other countries ("imported"), and shows the results in a dashboard at [biot-670i-group-1-fa26.cloud.run](https://biot-670i-group-1-fa26.cloud.run/).

Matches are computational screening results. A protein that resembles an allergen is not shown to cause an allergic reaction.

## How the phases fit together

```
01_allergen_reference ──▶ 02_crop_data ──▶ 03_screening ──▶ 05_dashboard
  9 curated allergens     14 genome          BLASTP + HMMER,    database loader
  and homolog sets        assemblies,        filtering, and     and Streamlit app
                          strict proteins    protein variants
```

| Folder | Phase | Author |
| --- | --- | --- |
| [`01_allergen_reference/`](01_allergen_reference) | Allergen reference set from AllergenOnline, WHO/IUIS, NCBI, and InterPro | Sarah Lima |
| [`02_crop_data/`](02_crop_data) | Genome acquisition, metadata verification, and sequence QC | Kevin Ha |
| [`03_screening/`](03_screening) | BLASTP and HMMER screening, candidate filtering, and protein variant analysis | Basheer Harb |
| [`05_dashboard/`](05_dashboard) | Integrated database, loader, and dashboard | Rohan Grover |
| [`db/`](db) | Database schema shared by the loader and the dashboard | Rohan Grover |

There is no `04_` folder. The project outline planned variant analysis as a separate phase, but it was done as part of screening.

## Data that isn't in the repo

The 14 strict protein FASTAs (about 400 MB) and the raw NCBI assembly downloads are too large for git. They live in the team's Google Drive, under *Files › Part 2 - Handoff*, and the scripts in [`02_crop_data/`](02_crop_data) can rebuild them from NCBI. Everything the dashboard reads is committed.

## Setup

1. Install [pixi](https://pixi.sh): `curl -fsSL https://pixi.sh/install.sh | sh`
2. Each phase with code has its own environment, defined in [`pyproject.toml`](pyproject.toml): `crops`, `screening`, and `dashboard`. Open a shell in one with `pixi shell -e <environment>`.

## Running the dashboard

```bash
pixi run fake-db   # one-time: build a local database of fake demo data
pixi run app       # open http://localhost:8501
```

See [`05_dashboard/README.md`](05_dashboard/README.md) for loading the real results and for deployment.
