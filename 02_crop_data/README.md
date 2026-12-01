# Phase 2: Crop genome acquisition and QC

Author: Kevin Ha

**Pixi env:** `pixi shell -e crops` (NCBI Datasets CLI and BLAST+; the scripts themselves are standard-library Python)

Fourteen genome assemblies with protein annotations were downloaded from NCBI: five peanut, six soybean, and three wheat. Each was checked against its NCBI and BioSample records, and its coding sequences were translated and paired with the annotated proteins. Only proteins that matched their own coding sequence exactly went on to screening: 1,238,108 proteins in total.

[`METHODS_AND_LIMITATIONS.md`](METHODS_AND_LIMITATIONS.md) describes the steps and their limits in Kevin's words.

## Layout

| Path | What |
| --- | --- |
| `config/assemblies.csv` | The 14 genome assemblies and their BioSamples |
| `config/transcript_assemblies.csv` | Nine transcriptome assemblies that were collected but not screened |
| `scripts/` | The pipeline (see below) |
| `metadata/` | Assembly and BioSample verification and geography review. `historical/` holds the inventory from before verification, kept for reference only. |
| `validation/` | Coding sequence to protein checks, export integrity, and the allergen reference audit |
| `reports/` | Extraction status and sequence QC for each assembly |
| `results/` | A preliminary BLASTP run of the nine references against the strict proteins, done before Phase 3 |
| `runs/` | Supporting output from individual script runs: NCBI and ENA responses, closeout checks, and run notes. Files already copied to `metadata/` or `validation/` were removed from here. |

## Scripts

Each script was written to run from Python's IDLE editor (hence the `_IDLE` names), and still can: open it and press F5. They also run from a terminal, for example `pixi run -e crops python scripts/capstone.py download`. They never delete data, and write each run to a new timestamped folder. Run interactively, they ask before contacting NCBI or downloading; `capstone.py` with a command argument starts right away.

They read and write this folder by default ([`scripts/paths.py`](scripts/paths.py)). The committed `config/`, `metadata/`, and `reports/` are inputs, and the large outputs (`raw_data/`, `processed_data/`, `final_deliverables/`) land next to them and are ignored by git. To keep the downloads on another disk, set `CROP_DATA_DIR`. A new folder starts empty, and `capstone.py init` writes its config:

```bash
CROP_DATA_DIR=/Volumes/data/crops pixi run -e crops python scripts/capstone.py init
```

The allergen references come from [`03_screening/data/allergens_protein_clean.fasta`](../03_screening/data/allergens_protein_clean.fasta), which has the same nine sequences Kevin audited.

| Script | Step |
| --- | --- |
| `capstone.py` | Download the assemblies from NCBI and rebuild the project folder |
| `metadata_verification.py` | Check each assembly's accession, organism, and BioSample against NCBI |
| `phase2_geography_IDLE.py`, `phase2_finish_IDLE.py` | Collect reported locations from BioSample and ENA records for geography review |
| `phase3_validate_IDLE.py` | Pair coding sequences with proteins and check the translations |
| `phase3_export_audit_IDLE.py` | Check the exported strict protein FASTAs |
| `phase4_handoff_IDLE.py` | Audit the allergen references, run the preliminary BLASTP, and package the handoff |
| `capstone_closeout_IDLE.py` | Final read-only audits, plus an optional probe for more soybean assemblies |

## Data not in the repo

The strict protein FASTAs (13–43 MB each, about 400 MB total) and the raw assembly downloads are in the team Drive under *Files › Part 2 - Handoff* (`03. Validated Protein FASTA` and `04. Original Sequences`). To rebuild them, run `capstone.py all` to download and unpack the assemblies from NCBI, then `phase3_validate_IDLE.py` to write the strict protein FASTAs. Expect several GB.
