# Real-Time Allergen Gene Tracker in Imported and Local Foods

BIOT 670I Group 1, Fall 2026

A pipeline that screens public crop sequencing data for known allergen genes and proteins, with a dashboard for exploring the results by crop, region, and allergen.

## Layout

| Folder | Phase | Owner |
| --- | --- | --- |
| [`01_allergen_reference/`](01_allergen_reference) | Allergen reference database (AllergenOnline, WHO/IUIS) | Sarah |
| [`02_crop_data/`](02_crop_data) | Crop data acquisition and preprocessing | Kevin |
| [`03_screening/`](03_screening) | BLAST/HMMER screening | Bash |
| [`04_variants/`](04_variants) | Variant and regional analysis | Bash |
| [`05_dashboard/`](05_dashboard) | Integrated dataset and dashboard | Rohan |
| [`db/`](db) | Shared database schema (Postgres in production, SQLite locally) | — |

## Setup

1. Install [pixi](https://pixi.sh): `curl -fsSL https://pixi.sh/install.sh | sh`
2. Each phase has its own environment, defined in [`pyproject.toml`](pyproject.toml). Open a shell in one with `pixi shell -e <environment>` (`reference`, `crops`, `screening`, `variants`, `dashboard`).
3. To add a package to your phase: `pixi add --feature <environment> <package>` (add `--pypi` for PyPI-only packages).

## Running the dashboard

```bash
pixi run fake-db   # one-time: build a local database of fake demo data
pixi run app       # open http://localhost:8501
```

See [`05_dashboard/README.md`](05_dashboard/README.md) for details and deployment.
