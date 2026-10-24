# Part 3 — BLASTP and HMMER Screening Methodology

## Project
Real-Time Allergen Gene Tracker in Imported and Local Foods

UMGC BIOT 670I Capstone — Fall 2026

## Objective
Identify crop proteins with sequence similarity to known allergen
references and allergen-associated protein-family profiles.

Sequence similarity does not establish clinical allergenicity.

## Datasets
- Crops: peanut, soybean, wheat
- Protein assemblies: 14
- Protein sequences: 1,238,108
- Allergen reference proteins: 9
- Custom HMM profiles: 8

## BLASTP
- 14 assembly results
- 1,842 alignments
- 1,560 unique matched proteins
- Output format: 16 tab-separated columns

## HMMER
- 112 profile-by-assembly searches
- 3,683 profile-target hits
- 3,643 unique matched proteins

## Integrated candidates
- BLASTP and HMMER: 1,560 proteins
- HMMER only: 2,083 proteins
- Total integrated candidates: 3,643

## Screening criteria

| Category | Identity | Coverage | E-value |
|---|---|---|---|
| High BLAST similarity | >=90% | >=80% query coverage | <=1e-5 |
| Moderate BLAST similarity | >=70% and <90% | >=80% query coverage | <=1e-5 |
| HMMER-only screen pass | N/A | >=80% largest single-domain profile coverage | <=1e-5 |

HMMER-only screening uses the full-sequence E-value.

For proteins with BLASTP evidence, the baseline filter applies
BLASTP thresholds rather than substituting HMMER evidence.

Additional candidates identified through strong HMMER evidence
or combined-domain coverage are retained for separate review.

## Filtered baseline
- Peanut: 89
- Soybean: 107
- Wheat: 155
- Total: 351 proteins

## Protein-to-CDS mapping
All 351 filtered protein candidates were mapped to corresponding
CDS records and their translations were verified.

Pilot variant analyses are exploratory. Differences between
paralogs, homeologs, or assemblies must not automatically be
interpreted as SNPs or geographic variants.

## Geographic comparison
United States datasets represent the local category.
Datasets from other countries represent the international category.

Geographic metadata are incomplete for some datasets.
No unsupported geographic comparisons should be reported.

## Limitations
- Sequence similarity does not prove allergenicity.
- Conserved protein domains can produce family-level matches.
- Screening thresholds require biological interpretation.
- Geographic metadata and dataset provenance may be incomplete.
- Assembly differences do not necessarily represent allelic variants.
- Valid BLASTP formatting does not independently prove search completion.
- Integration and filtering scripts contain dataset-specific count
  checks and dated output filenames.

## Reproducibility
The pipeline uses BLAST+, HMMER, Python, and pandas.

Validated scientific results are kept separate from GitHub
preparation scripts. Existing outputs are protected against
silent overwriting.


