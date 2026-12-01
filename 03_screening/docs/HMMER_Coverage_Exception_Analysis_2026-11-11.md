# HMMER Coverage Exception Analysis

BIOT 670I — Part 3: BLASTP and HMMER

## 1. Objective

Investigate five candidate protein records with best single-domain HMMER profile coverage below 80%, identified during the exploratory 55% BLASTP identity threshold analysis.

## 2. Screening and annotation summary

- Newly detected candidate records: **98**
- Peanut: **68**
- Soybean: **9**
- Wheat: **21**
- Matched GFF3 annotations: **98**
- HMMER domain coverage >=80%: **93**
- HMMER domain coverage <80%: **5**

The 98 records are additional candidates detected when the BLASTP identity threshold was lowered from 70% to 55%. The full candidate screening set contains 449 records.

## 3. Screening criteria

- BLASTP identity: >=55%
- BLASTP query coverage: >=80%
- BLASTP E-value: <=1e-5
- HMMER full-sequence E-value: <=1e-5
- HMMER best single-domain profile coverage: >=80%

The five exceptions satisfy the listed BLASTP criteria and HMMER full-sequence E-value criterion, but do not satisfy the HMMER best single-domain coverage criterion.

## 4. HMMER coverage exceptions

| Protein accession | BLASTP identity (%) | BLASTP query coverage (%) | BLASTP E-value | HMMER full-sequence E-value | HMMER domain coverage (%) | GFF3 product |
|---|---:|---:|---:|---:|---:|---|
| RYR30829.1 | 59.140 | 98 | 5.04e-68 | 2.1e-87 | 74.84 | hypothetical protein isoform B |
| XP_025638341.1 | 65.909 | 96 | 1.55e-27 | 1.8e-40 | 75.28 | transcription elongation factor 1 homolog isoform X1 |
| XP_025638342.1 | 65.909 | 96 | 1.55e-27 | 1.8e-40 | 75.28 | transcription elongation factor 1 homolog isoform X1 |
| XP_025638343.1 | 65.909 | 96 | 1.55e-27 | 1.8e-40 | 75.28 | transcription elongation factor 1 homolog isoform X1 |
| XP_072086259.1 | 66.667 | 91 | 4.00e-34 | 2.9e-39 | 71.91 | transcription elongation factor 1 homolog isoform X2 |

All five protein records have GFF3 annotation status MATCHED.

## 5. ElF1 sequence investigation

Four peanut ElF1 exception records were examined using the original protein FASTA dataset.

- XP_025638341.1, XP_025638342.1, and XP_025638343.1 encode identical 94-amino-acid sequences.
- These three records are annotated as transcription elongation factor 1 homolog isoform X1, gene LOC112733558.
- XP_072086259.1 encodes a distinct 80-amino-acid sequence annotated as isoform X2, gene LOC112786152.
- Unique ElF1 exception sequences: **2**.

A MAFFT v7.526 alignment compared representative exception sequences XP_025638341.1 and XP_072086259.1 against higher-coverage homolog XP_025638337.1.

The alignment showed substantial N-terminal conservation and divergent C-terminal regions. This is consistent with the original HMMER alignments covering only positions 1–67 or 1–64 of the 89-position ElF1 profile.

The biological origin of these differences remains unresolved.

## 6. Betv1 sequence investigation

Protein RYR30829.1 contains 188 amino acids and has a 31-amino-acid sequence repeated consecutively twice:

`SVEIVEGNGGPGTIKKLTIVEDGETKFILHK`

The original HMMER output identifies two significant domain alignments to the 155-position Betv1 profile. The best single-domain coverage is 74.84%. The tandem duplication is consistent with the split-domain alignment pattern.

The protein is annotated as hypothetical protein isoform B, gene Ahy_B01g055598.

The two overlapping HMM profile alignments must not be combined and reported as one continuous domain-coverage score.

## 7. Interpretation and limitations

The five exception records represent three distinct amino-acid sequences: two ElF1 sequences and one Betv1 sequence.

Sequence comparisons provide plausible explanations for the reduced HMMER single-domain coverage. They do not establish whether the observed differences are genuine biological variants, alternative isoforms, or annotation artifacts.

BLASTP similarity, HMMER significance, and GFF3 annotations do not independently demonstrate clinical allergenicity.

The original 55% identity and 80% coverage thresholds remain unchanged. All five exceptions remain below the HMMER single-domain coverage criterion.

## 8. Source data and reproducibility

- New_Candidate_Annotations_55pct.csv
- Original peanut protein FASTA datasets from Kevin
- Original HMMER domain tables and alignment logs
- MAFFT v7.526 sequence alignment
- analyze_hmmer_coverage_exceptions.py

The analysis script validates the CSV and original FASTA sequences. The MAFFT alignment and HMMER domain-coordinate findings documented here were independently inspected during the investigation; they are not recalculated by this report generator.
