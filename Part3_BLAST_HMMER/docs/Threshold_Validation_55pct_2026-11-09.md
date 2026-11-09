# Exploratory 55% BLASTP Identity Threshold Validation

**BIOT 670I — Real-Time Allergen Gene Tracker in Imported and Local Foods**

**Date:** November 9, 2026
**Status:** Exploratory functional validation

## 1. Objective

Evaluate lowering BLASTP identity from 70% to 55%, while retaining
80% query coverage and E-value <= 1e-5.

## 2. Threshold comparison

| Metric | 70% baseline | 55% exploratory |
|---|---:|---:|
| BLASTP passing records | 293 | 391 |
| Combined filtered records | 351 | 449 |
| Additional candidate records | 0 | 98 |

The exploratory combined total retains the original HMMER-only
selection criteria. Counts represent records, not unique genes.

## 3. Crop distribution

| Crop | Baseline | Additional | Exploratory total |
|---|---:|---:|---:|
| Peanut | 89 | 68 | 157 |
| Soybean | 107 | 9 | 116 |
| Wheat | 155 | 21 | 176 |

## 4. Functional annotation results

- Additional candidates: **98**
- GFF3 annotation matches: **98**
- Hypothetical/uncharacterized descriptions: **49**
- Passing specified HMMER criteria: **93**
- HMMER exceptions: **5**

| HMMER family | Candidates | Uncertain annotations |
|---|---:|---:|
| Allergen2_Betv1 | 49 | 18 |
| Allergen5_Arah2.02 | 5 | 3 |
| Allergen6_Oleosin | 9 | 7 |
| Allergen8_type1nonspecific | 4 | 3 |
| Allergen9_ElF1 | 31 | 18 |

## 5. HMMER validation exceptions

These proteins pass the exploratory BLASTP criteria but do not
meet both HMMER significance and domain coverage thresholds.

| Protein accession | Family | HMMER E-value | Coverage (%) | Annotation |
|---|---|---:|---:|---|
| XP_025638341.1 | Allergen9_ElF1 | 1.8e-40 | 75.28 | transcription elongation factor 1 homolog isoform X1 |
| XP_025638342.1 | Allergen9_ElF1 | 1.8e-40 | 75.28 | transcription elongation factor 1 homolog isoform X1 |
| XP_025638343.1 | Allergen9_ElF1 | 1.8e-40 | 75.28 | transcription elongation factor 1 homolog isoform X1 |
| XP_072086259.1 | Allergen9_ElF1 | 2.9e-39 | 71.91 | transcription elongation factor 1 homolog isoform X2 |
| RYR30829.1 | Allergen2_Betv1 | 2.1e-87 | 74.84 | hypothetical protein isoform B |

## 6. Interpretation

All additional candidates have BLASTP and HMMER detection evidence.
Original GFF3 annotations provide supporting functional context.

However, sequence homology does not prove clinical allergenicity.
Hypothetical proteins remain functionally uncertain.

The Bet v 1/PR-10 family relationship requires confirmation,
especially for proteins annotated as pathogenesis-related protein 2.

The ElF1 reference and transcription elongation factor homologs
also require precise functional classification.

Multiple protein isoforms may originate from the same gene.

## 7. Recommendations

1. Preserve the original 70% baseline.
2. Retain 55% candidates as an exploratory dataset.
3. Prioritize uncertain annotations for targeted functional validation.
4. Consider HHblits or independent domain annotation only where needed.
5. Obtain team agreement before modifying production thresholds.

## 8. Source files

- `Reports/Integrated_Protein_Candidates_2026-10-23.csv`
- `Reports/Filtered_Protein_Candidates_2026-10-24.csv`
- `Reports/Functional_Validation/New_Candidate_Annotations_55pct.csv`
- `Working_Files/Cleaned_FASTA/allergens_protein_clean.fasta`
- `Original_Files/Sara/`
