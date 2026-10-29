# Protein Variant Analysis: Methods and Results

## Project
BIOT 670I — Real-Time Allergen Gene Tracker in Imported and Local Foods

## Methods

### Candidate selection and reference assignment
I used the filtered BLASTP and HMMER screening results for peanut, soybean, and wheat. I assigned each candidate its BLAST query reference when available. For candidates without a BLAST reference, I used a provisional representative reference from the corresponding HMM family when the mapping was available. I treated these family-based assignments as provisional rather than confirmed allergen identities.

### Sequence comparison
I used Biopython `PairwiseAligner` to compare each candidate amino acid sequence with its assigned reference using global alignment. I set the match score to +2, mismatch score to -1, gap-opening penalty to -5, and gap-extension penalty to -0.5. I used these settings to compare the full sequences and identify substitutions, deletion events, and insertion events.

### Measurements
I recorded the number of matching residues, reference-based identity, and the substitution, deletion-event, and insertion-event details for each candidate. I calculated reference-based identity as:

`matching residues / full reference length × 100`

This measure uses the full reference length as its denominator. It is not necessarily equivalent to conventional percent identity across an alignment or BLAST local-alignment identity.

### Validation
I checked the candidate counts, reference assignments, and quality-review flags. After adding first-person comments to the analysis script, I reran it and compared the new CSV with the original report. All 351 records matched, with zero record mismatches and identical SHA-256 checksums.

## Results

I analyzed 351 filtered protein candidates: 89 from peanut, 107 from soybean, and 155 from wheat.

Of these candidates, 293 received BLAST-based reference assignments and 58 received provisional HMMER-family assignments.

Reference-based identity ranged from 24.35% to 100%, with a median of 82.61%. I identified 22 exact reference matches.

- 312 candidates had one or more recorded substitutions.
- 152 candidates had one or more deletion events.
- 148 candidates had one or more insertion events.

These categories overlap; a candidate may contain more than one type of sequence difference.

## Quality Control

Of the 351 candidates, 222 had no defined quality-review flags and 129 had at least one flag.

The review identified:
- 58 provisional HMMER-family matches.
- 58 candidates with reference-based identity below 50%.
- 70 candidates associated with reference AKJ77985.1 that require allergen-status verification.
- One unusually extended soybean protein requiring additional examination.

These flag categories overlap, so their counts should not be added together to estimate the number of unique candidates requiring review.

## Limitations

I treat these findings as computational screening and sequence-comparison results. HMMER-family assignments are provisional and do not establish confirmed allergen identity. The allergen status of reference AKJ77985.1 requires independent verification.

Global alignment can place gaps ambiguously in repetitive regions. Reference-based identity also differs from BLAST local-alignment identity, so the measurements should be interpreted according to their definitions.

Protein sequence similarity and predicted sequence variants do not independently establish allergenicity, clinical cross-reactivity, or changes in allergenic potential. Geographic comparisons are not included in this variant-analysis step.

## Outputs

- `results/Protein_Variants_2026-10-29.csv` — original variant-analysis results.
- `results/Protein_Variants_Quality_Reviewed_2026-10-29.csv` — results with quality-review flags.
- `results/Protein_Variant_Summary_2026-10-29.txt` — summary of findings.
- `results/Protein_Variants_Reproduced.csv` — reproduced results.
- `results/Protein_Variants_Comment_Test.csv` — output used to verify that the commented script preserved the results.
- `scripts/protein_variant_analysis_compact.py` — documented analysis script.
