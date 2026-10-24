# Part 3 — BLASTP and HMMER Pipeline

## Project

**Real-Time Allergen Gene Tracker in Imported and Local Foods**
UMGC BIOT 670I Capstone — Fall 2026

I use this folder to organize my part of the project: screening crop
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
| `build_blast_db.py` | Builds a protein database from a validated crop FASTA. |
| `run_blastp.py` | Runs one BLASTP search. |
| `run_blastp_batch.py` | Coordinates BLASTP searches across assemblies. |
| `parse_blastp.py` | Parses BLASTP results into reports. |
| `run_hmmer.py` | Searches one assembly with the eight HMM profiles. |
| `run_hmmer_batch.py` | Coordinates HMMER searches across assemblies. |
| `parse_hmmer.py` | Summarizes HMMER results. |
| `build_integrated_candidates.py` | Combines BLASTP and HMMER evidence. |
| `filter_protein_candidates.py` | Applies the current screening rules. |

## Input and output locations

- `Original_Files/` — source and validated input files.
- `Working_Files/Cleaned_FASTA/` — cleaned allergen reference proteins.
- `Working_Files/BLAST/Databases/` — crop protein databases.
- `Working_Files/BLAST/Results/` — BLASTP results.
- `Working_Files/HMMER/Profiles/` — custom HMM profiles.
- `Working_Files/HMMER/Results/` — HMMER tables and logs.
- `Reports/` — integrated and filtered candidate reports.

## Software

The workflow uses Python 3, BLAST+, HMMER, and pandas for BLASTP
report parsing. I check that the required programs and packages
are available before running the pipeline.

## Running the pipeline

I preview batch runs before executing searches:

```bash
python GitHub_Preparation/Part3_BLAST_HMMER/scripts/run_blastp_batch.py --project-root "$PWD" --dry-run

python GitHub_Preparation/Part3_BLAST_HMMER/scripts/run_hmmer_batch.py --project-root "$PWD" --dry-run
```

A dry run is a planning check, not proof that a search completed.
I review the paths, expected assembly count, and existing results
before starting a real run.

I do not rerun searches over existing results without reviewing
them and planning an intentional rerun.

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

I keep preparation scripts separate from scientific result files.
Before committing to GitHub, I review the scripts, documentation,
input paths, thresholds, and output provenance.

The analysis scripts include dataset-specific count checks. If the
data or criteria change, I review those checks rather than bypassing them.

See `METHODOLOGY.md` for the project scope, baseline results,
screening criteria, limitations, and geographic metadata cautions.
