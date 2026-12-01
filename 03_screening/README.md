# Phase 3: BLASTP and HMMER screening and protein variant analysis

Author: Basheer Harb

**Pixi env:** `pixi shell -e screening` (BLAST+, HMMER, MAFFT, Biopython, and pandas)

The dashboard loader ([`05_dashboard/etl/part3.py`](../05_dashboard/etl/part3.py)) reads `data/` and `results/` directly.

## Project

**Real-Time Allergen Gene Tracker in Imported and Local Foods**
UMGC BIOT 670I Capstone — Fall 2026

This folder contains the Part 3 workflow for screening crop
proteins against known allergen references and custom HMM profiles.

Sequence similarity is a screening result, not proof that a protein
causes an allergic reaction.

## What the pipeline does

1. Prepare a protein database for each crop assembly.
2. Search crop proteins using BLASTP and allergen references.
3. Search crop assemblies with the custom HMM profiles.
4. Parse results into tables for review.
5. Combine evidence and apply the documented screening rules.
6. Map selected protein candidates to CDS records for further review.

## Main scripts

| Script | Purpose |
|---|---|
| `build_hmm_profiles.py` | Builds the eight HMM profiles in `data/hmm_profiles/` from the Phase 1 homolog sets. |
| `build_blast_db.py` | Builds a protein database from a validated crop FASTA. |
| `run_blastp.py` | Runs one BLASTP search. |
| `run_blastp_batch.py` | Coordinates BLASTP searches across assemblies. |
| `parse_blastp.py` | Parses BLASTP results into reports. |
| `run_hmmer.py` | Searches one assembly with the eight HMM profiles. |
| `run_hmmer_batch.py` | Coordinates HMMER searches across assemblies. |
| `parse_hmmer.py` | Summarizes HMMER results. |
| `build_integrated_candidates.py` | Combines BLASTP and HMMER evidence. |
| `filter_protein_candidates.py` | Applies the current screening rules. |
| `protein_variant_analysis_compact.py` | Compares screened candidates with assigned protein references. |
| `generate_threshold_validation_report.py`, `analyze_hmmer_coverage_exceptions.py` | Write the 55% threshold and HMMER coverage-exception reports (committed copies are in `docs/`). |
| `plot_hmm_logos.py` | Draws a sequence logo for each profile in `results/hmm_logos/`, shown on the dashboard's Methods tab. |
| `add_quality_flags.py` | Adds the quality-review flags to a variant report (reproduces `results/Protein_Variants_Quality_Reviewed_2026-10-29.csv`). |
| `paths.py` | Where every script reads and writes (below). |

## Input and output locations

[`scripts/paths.py`](scripts/paths.py) sets these, so the scripts run from any directory:

| What | Where |
|---|---|
| Allergen reference proteins | `data/allergens_protein_clean.fasta` |
| Homolog sets for the HMM profiles | [`01_allergen_reference/homologs/`](../01_allergen_reference/homologs) |
| Strict protein FASTAs, `<Crop>/<assembly>_strict.faa` | `02_crop_data/final_deliverables/phase3_strict_proteins/`, written by [Phase 2's scripts](../02_crop_data). Set `STRICT_PROTEINS_DIR` to use another copy, such as the team Drive's `03. Validated Protein FASTA` folder. |
| HMM profiles | `data/hmm_profiles/` |
| BLAST databases and results, HMMER results, intermediate reports | `work/` (`BLAST/`, `HMMER/`, `Reports/`), ignored by git. Set `SCREENING_WORK_DIR` or pass `--work-dir` to use another folder. |
| Final candidates, variants, and reports | `data/`, `results/`, `docs/` (committed) |

## Software

The workflow uses Python 3, BLAST+, HMMER, and pandas for BLASTP
report parsing. Protein variant analysis additionally requires Biopython.
Required programs and packages should be verified before running the pipeline.

## Running the pipeline

With the strict protein FASTAs in place, from the repo root:

```bash
S=03_screening/scripts
for f in 02_crop_data/final_deliverables/phase3_strict_proteins/*/*_strict.faa; do
  pixi run -e screening python $S/build_blast_db.py "$f"
done
pixi run -e screening python $S/run_blastp_batch.py --dry-run   # then without --dry-run
pixi run -e screening python $S/run_hmmer_batch.py --dry-run    # then without --dry-run
pixi run -e screening python $S/build_integrated_candidates.py --output 03_screening/work/Reports/Integrated_Protein_Candidates.csv
pixi run -e screening python $S/filter_protein_candidates.py --input 03_screening/work/Reports/Integrated_Protein_Candidates.csv --output 03_screening/work/Reports/Filtered_Protein_Candidates.csv
```

The eight HMM profiles are in `data/hmm_profiles/`. The originals weren't saved, so these were rebuilt with `build_hmm_profiles.py` (identical sequences removed, MAFFT `--auto`, then `hmmbuild`). Rescoring the 351 filtered candidates against them, with each assembly's protein count as the database size, gives the same best profile, domain coverage, and E-value as the original run for every candidate. To rebuild them elsewhere, run `build_hmm_profiles.py --output-dir DIR`; apart from the date line, the output is byte-identical. A rerun of the whole pipeline on one peanut assembly also gave the same candidates and categories.

The two report scripts also read `work/Reports/Functional_Validation/New_Candidate_Annotations_55pct.csv`, the GFF3 annotations of the 98 extra candidates at 55% identity. No script here produces that table, so those reports can't be regenerated from the repo alone.

A dry run is a planning check, not proof that a search completed.
Review paths, discovered assemblies, and existing results
before starting a real run.

Existing results should be reviewed before any intentional rerun.

## Screening rules and interpretation

The current baseline is documented in `METHODOLOGY.md`.

- High BLASTP similarity: at least 90% identity, at least 80% query
  coverage, and E-value no greater than `1e-5`.
- Moderate BLASTP similarity: at least 70% and below 90% identity,
  at least 80% query coverage, and E-value no greater than `1e-5`.
- HMMER-only screening: full-sequence E-value no greater than `1e-5`
  and at least 80% largest single-domain profile coverage.

These are screening criteria, not clinical or regulatory determinations.
Protein-family matches, paralogs, homeologs, and assembly differences
require careful biological interpretation.

## Reproducibility and review

Preparation scripts are kept separate from scientific result files.
Before committing to GitHub, review scripts, documentation,
input paths, thresholds, and output provenance.

The integrated and filtering workflows validate required inputs. Variant
analysis checks for empty datasets, duplicate identifiers, and exact
CSV/FASTA candidate-key agreement instead of requiring a fixed count.

See `METHODOLOGY.md` for the project scope, baseline results,
screening criteria, limitations, and geographic metadata cautions.


## Protein variant analysis

The script `scripts/protein_variant_analysis_compact.py` compares the 351 filtered peanut, soybean, and wheat protein candidates with assigned allergen reference proteins.

The BLAST reference is used when available. Candidates without a BLAST reference may receive a provisional representative from the corresponding HMM family. These family-based assignments remain provisional.

The script uses Biopython `PairwiseAligner` with global alignment, match score +2, mismatch score -1, gap-opening penalty -5, and gap-extension penalty -0.5. It records substitutions, deletion events, insertion events, and reference-based identity. Identity is calculated as matching residues divided by the full reference length, multiplied by 100.

### Inputs
- `data/Filtered_Candidate_Proteins_2026-10-29.fasta` — 351 candidate proteins.
- `data/Filtered_Protein_Candidates_2026-10-24.csv` — candidate metadata and screening assignments.
- `data/allergens_protein_clean.fasta` — nine cleaned allergen reference proteins.

### Outputs
- `results/Protein_Variants_2026-10-29.csv` — original variant-analysis report.
- `results/Protein_Variants_Quality_Reviewed_2026-10-29.csv` — quality-review flags.
- `results/Protein_Variants_Reproduced.csv` — reproduced report.
- `results/Protein_Variant_Summary_2026-10-29.txt` — findings summary.
- `docs/Protein_Variant_Methods_Results_2026-10-29.md` — detailed methods, results, quality control, and limitations.

### Running the variant analysis
Run `pixi run -e screening python 03_screening/scripts/protein_variant_analysis_compact.py --output /tmp/Protein_Variants_New_Run.csv` from anywhere in the repo; it reads `data/` directly, and its output matches `results/Protein_Variants_Reproduced.csv` row for row. The optional `--output` argument selects a new report path; existing files are never overwritten.

### Validation checkpoint
The validated dataset contains 351 candidates: 89 peanut, 107 soybean, and 155 wheat. There were 293 BLAST-based assignments and 58 provisional HMM-family assignments. The updated script reproduced all 351 CSV records and scientific values exactly. Raw file hashes differ only because the original report uses LF line endings and the validation report uses CRLF; their contents match after normalizing line endings.

These are computational screening results. Sequence similarity and predicted variants do not independently establish allergenicity, clinical cross-reactivity, or food-safety risk. Geographic metadata remain incomplete for some datasets.

## Supplements

`supplements/<name>/` holds genomes screened after the original run, in the same `data/` and `results/` layout, so the original dated files stay unchanged. The dashboard loader adds them on.

- `supplements/williams82/`: the Williams 82 soybean reference genome ([GCF_000004515.6](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000004515.6/)), added on 2026-11-30 so soybean has a U.S. genome. It went through Phase 2's download and validation (72,734 strict proteins) and this pipeline unchanged, giving 19 filtered candidates. Its BioSample has no location, so it's classed as local because the cultivar was bred in Illinois and the genome was sequenced by the U.S. DOE Joint Genome Institute.

