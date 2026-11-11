# Part 3 — Integrated BLASTP, HMMER, and Protein Variant Analysis

**Project:** Real-Time Allergen Gene Tracker in Imported and Local Foods
**Course:** UMGC BIOT 670I Capstone — Fall 2026
**Report date:** November 11, 2026
**Analysis status:** Validated baseline with exploratory 55% identity threshold analysis

## 1. Objective

The objective of Part 3 was to identify protein sequences from peanut, soybean, and wheat that show similarity to known allergen reference proteins or allergen-associated protein-family profiles.

BLASTP was used for protein sequence similarity screening, while HMMER was used to identify protein-family relationships through profile hidden Markov models. Candidate proteins were subsequently evaluated using screening thresholds, functional annotations, and sequence comparisons.

These analyses identify computational candidates. Sequence similarity alone does not establish clinical allergenicity, cross-reactivity, or food-safety risk.

## 2. Input datasets

The analysis included:

| Dataset component | Count |
|---|---:|
| Crop species | 3 |
| Protein assemblies | 14 |
| Protein sequences | 1,238,108 |
| Allergen reference proteins | 9 |
| Custom HMM profiles | 8 |

The three crops were peanut, soybean, and wheat. Validated protein FASTA datasets were supplied through the team's data preparation workflow.

## 3. Computational methodology

### 3.1 BLASTP screening

BLASTP searches compared crop protein sequences against the nine allergen reference proteins.

The initial screening produced:

- 14 assembly-level BLASTP results
- 1,842 sequence alignments
- 1,560 unique matched proteins

BLASTP output contained 16 tab-separated columns. Results were parsed and integrated for downstream candidate filtering.

### 3.2 HMMER screening

Eight custom HMM profiles were used to screen the 14 protein assemblies.

The HMMER workflow produced:

- 112 profile-by-assembly searches
- 3,683 profile-target hits
- 3,643 unique matched proteins

HMMER screening provided complementary protein-family evidence, including candidates without qualifying BLASTP reference matches.

### 3.3 Integration of BLASTP and HMMER evidence

The integrated screening dataset contained:

| Evidence category | Protein records |
|---|---:|
| BLASTP and HMMER | 1,560 |
| HMMER only | 2,083 |
| **Total integrated candidates** | **3,643** |

The integrated counts describe computational screening results rather than confirmed allergen identities.

### 3.4 Baseline screening criteria

| Screening category | Identity | Coverage | E-value |
|---|---|---|---|
| High BLASTP similarity | >=90% | >=80% query coverage | <=1e-5 |
| Moderate BLASTP similarity | >=70% and <90% | >=80% query coverage | <=1e-5 |
| HMMER-only screen pass | Not applicable | >=80% largest single-domain profile coverage | <=1e-5 |

For HMMER-only screening, the E-value criterion refers to the full-sequence E-value.

Proteins with BLASTP evidence were evaluated using the baseline BLASTP criteria rather than substituting HMMER evidence when BLASTP thresholds were not met.

The exploratory 55% BLASTP identity analysis was conducted separately. It retained the 80% BLASTP query-coverage and E-value criteria without changing the documented 70% baseline.


## 4. Baseline and exploratory threshold results

### 4.1 Validated 70% identity baseline

The documented baseline applied BLASTP identity >=70%, query coverage >=80%, and E-value <=1e-5, together with the existing HMMER-only screening rules.

The filtered baseline contained 351 candidate protein records:

| Crop | Baseline candidate records |
|---|---:|
| Peanut | 89 |
| Soybean | 107 |
| Wheat | 155 |
| **Total** | **351** |

Of the 351 baseline candidates, 293 received BLASTP-based reference assignments and 58 received provisional HMMER-family representative assignments.

All 351 baseline protein candidates were mapped to corresponding CDS records across 14 assemblies. Read-only validation confirmed unique protein/CDS matches and exact agreement between translated CDS sequences and protein sequences after removal of terminal stop codons where present.

### 4.2 Exploratory 55% BLASTP identity threshold

An exploratory analysis reduced the BLASTP identity threshold from 70% to 55% while retaining query coverage >=80% and E-value <=1e-5.

The HMMER-only selection criteria were unchanged.

| Metric | 70% baseline | 55% exploratory |
|---|---:|---:|
| BLASTP passing records | 293 | 391 |
| HMMER-only records | 58 | 58 |
| Combined filtered candidate records | 351 | 449 |
| Additional records relative to baseline | 0 | 98 |

The exploratory threshold identified 98 additional candidate records, representing a 27.9% increase relative to the baseline.

### 4.3 Candidate distribution by crop

| Crop | Baseline | Additional at 55% | Exploratory total |
|---|---:|---:|---:|
| Peanut | 89 | 68 | 157 |
| Soybean | 107 | 9 | 116 |
| Wheat | 155 | 21 | 176 |
| **Total** | **351** | **98** | **449** |

The largest increase occurred in peanut, which contributed 68 of the 98 additional candidate records.

These totals represent computational candidate records, not necessarily distinct genes or confirmed allergenic proteins.

### 4.4 Interpretation of threshold sensitivity

Lowering the BLASTP identity threshold increased the number of candidate proteins retained for further examination.

The additional matches may include more divergent homologs, conserved protein-family members, or proteins with functions unrelated to clinical allergenicity.

The 55% identity analysis remains exploratory. The validated 70% baseline is retained as a separate reference population.


## 5. Functional annotation and HMMER validation

### 5.1 Functional annotation of additional candidates

The 98 additional protein records detected at the exploratory 55% BLASTP identity threshold were examined using the original GFF3 annotations.

| Annotation and validation measure | Candidate records |
|---|---:|
| Additional candidates | 98 |
| Matched GFF3 annotations | 98 |
| Hypothetical or uncharacterized descriptions | 49 |
| Meeting specified HMMER criteria | 93 |
| Below the 80% HMMER single-domain coverage criterion | 5 |

A matched GFF3 annotation indicates that an annotation record was located for the protein. It does not independently confirm the annotated biological function or establish allergenicity.

### 5.2 Distribution by HMM profile family

| HMM profile family | Additional candidates | Uncertain annotations |
|---|---:|---:|
| Allergen2_Betv1 | 49 | 18 |
| Allergen5_Arah2.02 | 5 | 3 |
| Allergen6_Oleosin | 9 | 7 |
| Allergen8_type1nonspecific | 4 | 3 |
| Allergen9_ElF1 | 31 | 18 |
| **Total** | **98** | **49** |

These categories describe the profile-family assignments reported by the exploratory functional-validation analysis. A profile-family match is not proof that the protein is a clinically confirmed allergen.

### 5.3 HMMER validation criteria

The additional candidates were examined using the following criteria:

- BLASTP identity >=55%.
- BLASTP query coverage >=80%.
- BLASTP E-value <=1e-5.
- HMMER full-sequence E-value <=1e-5.
- Best single-domain HMM profile coverage >=80%.

Ninety-three additional candidates met the specified HMMER criteria.

Five candidates met the BLASTP criteria and HMMER full-sequence E-value criterion but had best single-domain HMM profile coverage below 80%.

### 5.4 Five HMMER domain-coverage exceptions

| Protein accession | HMM profile family | HMMER full-sequence E-value | Best single-domain coverage (%) |
|---|---|---:|---:|
| XP_025638341.1 | Allergen9_ElF1 | 1.8e-40 | 75.28 |
| XP_025638342.1 | Allergen9_ElF1 | 1.8e-40 | 75.28 |
| XP_025638343.1 | Allergen9_ElF1 | 1.8e-40 | 75.28 |
| XP_072086259.1 | Allergen9_ElF1 | 2.9e-39 | 71.91 |
| RYR30829.1 | Allergen2_Betv1 | 2.1e-87 | 74.84 |

All five records have matched GFF3 annotations.

The exceptions must not be described as passing the 80% HMMER single-domain coverage requirement. Their full-sequence E-values and domain-coverage percentages measure different aspects of the HMMER evidence.

### 5.5 Functional classification limitations

The exploratory analysis identified unresolved functional classification questions.

In particular, Betv1/PR-10 family relationships require careful interpretation, especially where source annotations describe pathogenesis-related protein 2.

Similarly, ElF1-related sequence matches require independent assessment of the relationship between the reference protein, transcription elongation factor homologs, and any claimed allergen identity.

Conserved domains, provisional family assignments, and incomplete annotations limit the biological conclusions that can be drawn from sequence screening alone.


## 6. Protein variant and sequence-comparison analysis

### 6.1 Analysis population and reference assignment

Protein sequence comparisons were performed on the original 351 filtered baseline candidates, comprising 89 peanut, 107 soybean, and 155 wheat proteins.

Of these candidates, 293 were assigned BLASTP query references and 58 received provisional representative references from corresponding HMM protein families.

The variant-analysis results apply to the 351-candidate baseline population. They must not be interpreted as measurements for all 449 candidates in the exploratory 55% dataset.

### 6.2 Sequence alignment methodology

Biopython PairwiseAligner was used to compare candidate protein sequences with their assigned references using global alignment.

The scoring parameters were:

- Match score: +2
- Mismatch score: -1
- Gap-opening penalty: -5
- Gap-extension penalty: -0.5

The analysis recorded matching amino-acid residues, substitutions, deletion events, insertion events, and reference-based sequence identity.

Reference-based identity was calculated as:

Reference-based identity (%) = matching residues / full reference length x 100

This measurement differs from BLASTP local-alignment identity because it uses the complete reference length as the denominator.

### 6.3 Protein sequence-comparison results

| Measurement | Result |
|---|---:|
| Candidate proteins analyzed | 351 |
| BLASTP-based reference assignments | 293 |
| Provisional HMM-family assignments | 58 |
| Exact reference matches | 22 |
| Median reference-based identity | 82.61% |
| Minimum reference-based identity | 24.35% |
| Maximum reference-based identity | 100% |
| Candidates with substitutions | 312 |
| Candidates with deletion events | 152 |
| Candidates with insertion events | 148 |

Substitution, deletion, and insertion categories overlap. A single candidate may contain multiple types of sequence differences.

### 6.4 Quality-control review

Of the 351 candidate proteins, 222 had no defined quality-review flags and 129 had at least one flag.

The review identified:

- 58 provisional HMM-family reference assignments.
- 58 candidates with reference-based identity below 50%.
- 70 candidates associated with reference AKJ77985.1 requiring allergen-status verification.
- One unusually extended soybean protein requiring further biological interpretation.

These quality-control categories overlap and do not represent independent groups of candidates.

### 6.5 Reproducibility validation

The original variant-analysis output contained 351 records.

A separate validation run using the updated analysis script reproduced all 351 scientific records and field values without positional differences.

The original and reproduced CSV files differed in raw SHA-256 checksums because of LF versus CRLF line endings. Their contents matched after line-ending normalization.

### 6.6 Interpretation and limitations

The analysis describes amino-acid sequence differences relative to assigned reference proteins.

These differences are not independently verified genomic mutations. They must not automatically be described as SNPs, allelic variants, or geographic variants.

Global sequence alignment can also place gaps ambiguously within repetitive regions.

Provisional HMM-family assignments and the allergen status of reference AKJ77985.1 remain unresolved.

Protein sequence differences alone do not establish clinical allergenicity, cross-reactivity, or altered allergenic potential.


## 7. Detailed investigation of HMMER coverage exceptions

### 7.1 Investigation objective

Five additional candidate protein records met the exploratory BLASTP screening criteria and HMMER full-sequence E-value requirement but did not meet the 80% best single-domain HMM profile coverage criterion.

Original protein FASTA sequences, GFF3 annotations, HMMER alignment evidence, and MAFFT sequence comparisons were examined to investigate these exceptions.

### 7.2 ElF1 protein sequence investigation

Four peanut protein records were associated with the Allergen9_ElF1 profile:

- XP_025638341.1
- XP_025638342.1
- XP_025638343.1
- XP_072086259.1

The first three records contain identical 94-amino-acid sequences and are annotated as transcription elongation factor 1 homolog isoform X1, gene LOC112733558.

XP_072086259.1 contains a distinct 80-amino-acid sequence and is annotated as transcription elongation factor 1 homolog isoform X2, gene LOC112786152.

Consequently, the four ElF1 exception records represent two distinct amino-acid sequences.

MAFFT v7.526 was used to compare representative exception sequences XP_025638341.1 and XP_072086259.1 with higher-coverage homolog XP_025638337.1.

The alignment showed substantial N-terminal conservation and divergent C-terminal regions.

The original HMMER alignments covered positions 1-67 or 1-64 of the 89-position ElF1 profile, consistent with the reduced best single-domain coverage values of 75.28% and 71.91%.

The biological origin of these differences remains unresolved. The sequence observations do not independently distinguish genuine biological variation, alternative isoforms, and annotation artifacts.

### 7.3 Betv1 protein sequence investigation

The peanut protein RYR30829.1 contains 188 amino acids and is annotated as hypothetical protein isoform B, gene Ahy_B01g055598.

Sequence inspection identified the following 31-amino-acid segment repeated consecutively twice:

`SVEIVEGNGGPGTIKKLTIVEDGETKFILHK`

Comparison with protein RYR30830.1, which contains 157 amino acids, showed that removing one copy of the repeated segment from RYR30829.1 produces the same amino-acid sequence as RYR30830.1.

The original HMMER output contained two significant domain alignments to the 155-position Betv1 profile.

The best single-domain profile coverage for RYR30829.1 was 74.84%.

The tandem repeat is consistent with the observed split-domain alignment pattern, but its biological origin has not been established.

The two HMMER domain alignments must not be combined to create an artificial single-domain coverage percentage.

### 7.4 Consolidated exception findings

| Finding | Result |
|---|---:|
| Protein records below 80% HMMER single-domain coverage | 5 |
| ElF1 exception records | 4 |
| Distinct ElF1 exception sequences | 2 |
| Betv1 exception records | 1 |
| Distinct amino-acid sequences across all five records | 3 |

All five records remain below the documented HMMER single-domain coverage requirement.

Their significant HMMER full-sequence E-values provide evidence of sequence-family similarity but do not override the domain-coverage criterion.

### 7.5 Scientific interpretation

The ElF1 alignments and Betv1 tandem-repeat investigation provide sequence-level explanations consistent with the reduced HMMER coverage measurements.

However, these findings do not establish the biological mechanisms responsible for the observed sequence differences.

The original screening thresholds remain unchanged, and the five proteins retain their exception status.

Neither sequence similarity nor protein-family membership independently establishes clinical allergenicity.


## 8. Overall interpretation

The integrated BLASTP and HMMER workflow identified 3,643 protein candidates across peanut, soybean, and wheat assemblies.

Application of the documented baseline screening rules retained 351 candidate protein records.

An exploratory reduction of the BLASTP identity threshold from 70% to 55%, while retaining the existing coverage and E-value criteria, increased the filtered candidate population to 449 records.

The additional 98 records were successfully matched to GFF3 annotations. Ninety-three met the specified HMMER significance and single-domain coverage criteria, while five remained below the 80% single-domain coverage requirement.

Detailed sequence investigations found that the five exception records represented three distinct amino-acid sequences. The ElF1 and Betv1 findings provided sequence-level context for their reduced HMMER coverage.

The separate baseline protein sequence-comparison analysis identified substitutions, insertions, and deletions relative to assigned reference proteins. These observations describe computational sequence differences rather than independently confirmed genomic mutations.

Taken together, the findings demonstrate the ability of the combined BLASTP/HMMER workflow to identify and characterize candidate protein-family relationships while retaining explicit screening and validation limitations.

## 9. Limitations and geographic interpretation

### 9.1 Allergen identification

Sequence similarity, HMM profile significance, and functional annotation do not independently establish clinical allergenicity or cross-reactivity.

Several candidate annotations remain hypothetical, uncharacterized, or functionally uncertain.

Protein-family assignments should not automatically be interpreted as confirmed allergen identities.

### 9.2 Screening thresholds

The 70% BLASTP identity threshold remains the documented baseline.

The 55% threshold was evaluated as an exploratory sensitivity analysis rather than established as a validated biological cutoff.

Lowering identity requirements may increase detection of divergent homologs while also increasing the need for functional interpretation.

The five HMMER exceptions remain below the specified single-domain coverage criterion.

### 9.3 Protein sequence comparisons

Global protein alignments describe differences relative to selected references.

Differences between proteins may reflect paralogs, homeologs, alternative isoforms, assembly differences, or annotation effects rather than verified genomic variants.

Reference-based identity is not directly interchangeable with BLASTP local-alignment identity.

### 9.4 Geographic metadata and candidate distribution

Geographic classification was based on the reported country associated with each assembly-specific NCBI BioSample record. United States datasets were classified as U.S.-reported (local), and datasets reporting other countries were classified as non-U.S.-reported (international).

All 14 assemblies had reported geographic locations: United States (4 assemblies), China (8), Brazil (1), and South Korea (1).

Assembly accessions and BioSample identifiers were joined to the 351 baseline filtered protein candidate records. All 351 candidates matched successfully, with zero unmatched records.

| Crop | United States | China | Brazil | South Korea | Total |
|---|---:|---:|---:|---:|---:|
| Peanut | 38 | 51 | 0 | 0 | 89 |
| Soybean | 0 | 67 | 21 | 19 | 107 |
| Wheat | 102 | 53 | 0 | 0 | 155 |
| **Total** | **140** | **171** | **21** | **19** | **351** |

Of the 351 baseline candidates, 140 (39.9%) were associated with U.S.-reported datasets and 211 (60.1%) with non-U.S.-reported datasets.

These are descriptive counts of candidate records, not normalized rates of allergen occurrence. The assemblies differ in size, annotation characteristics, and sampling representation. No U.S.-reported soybean assembly was included, preventing a within-soybean U.S.-versus-international comparison.

The geographic classification uses reported NCBI BioSample locations, consistent with the geographic reporting approach accepted for the project. These locations do not independently establish cultivation origin or actual importation of food products.

The current Part 3 analysis does not establish statistically supported geographic differences in allergen occurrence, protein sequence variation, or food-safety risk.

## 10. Reproducibility and source documentation

### 10.1 Computational tools

The workflow used BLAST+, HMMER, Python, pandas, and Biopython.

MAFFT v7.526 was used during the detailed ElF1 sequence investigation.

### 10.2 Primary methodology and reports

The following repository documents provide supporting methods and detailed results:

- `Part3_BLAST_HMMER/METHODOLOGY.md`
- `Part3_BLAST_HMMER/README.md`
- `Part3_BLAST_HMMER/docs/Protein_Variant_Methods_Results_2026-10-29.md`
- `Part3_BLAST_HMMER/docs/Threshold_Validation_55pct_2026-11-09.md`
- `Part3_BLAST_HMMER/docs/HMMER_Coverage_Exception_Analysis_2026-11-11.md`

### 10.3 Supporting data and scripts

The analysis used original validated crop protein FASTA files, allergen reference FASTA sequences, BLASTP reports, HMMER results, GFF3 annotations, and filtered candidate tables.

Relevant repository outputs include:

- `Part3_BLAST_HMMER/data/Filtered_Protein_Candidates_2026-10-24.csv`
- `Part3_BLAST_HMMER/results/Protein_Variants_2026-10-29.csv`
- `Part3_BLAST_HMMER/results/Protein_Variants_Quality_Reviewed_2026-10-29.csv`
- `Part3_BLAST_HMMER/results/Protein_Variants_Reproduced.csv`
- `Part3_BLAST_HMMER/results/Geographic_Candidate_Summary_2026-11-11.csv`
- `Part3_BLAST_HMMER/scripts/protein_variant_analysis_compact.py`
- `Part3_BLAST_HMMER/scripts/analyze_hmmer_coverage_exceptions.py`

Additional exploratory validation data are maintained in the original project working directory.

The HMMER coverage-exception validation script checks source CSV and FASTA records. The MAFFT alignment and original HMMER domain-coordinate findings were inspected separately and are not automatically recalculated by that script.

Original source datasets and validated scientific outputs were preserved during report preparation.

## 11. Conclusions

The Part 3 workflow successfully integrated BLASTP sequence comparisons and HMMER protein-family searches across three crops and 14 protein assemblies.

The documented baseline retained 351 candidate protein records, with exact protein-to-CDS translation agreement confirmed for all 351.

Exploratory screening at 55% BLASTP identity identified 98 additional records, increasing the combined candidate population to 449.

Functional annotation and HMMER investigation characterized these additional candidates, including five single-domain coverage exceptions representing three distinct protein sequences.

The baseline protein variant analysis provided reproducible sequence-comparison measurements for 351 candidates, with explicit quality-control and reference-assignment limitations.

These results establish a documented computational screening and sequence-characterization workflow. They do not independently establish clinical allergenicity, geographic differences in food allergens, or food-safety risk.
