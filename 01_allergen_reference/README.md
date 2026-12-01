# Phase 1: Allergen reference set

Author: Sarah Lima

Nine recognized allergens, three per crop, chosen from AllergenOnline and WHO/IUIS. Protein and nucleotide sequences come from NCBI and UniProt, and protein families from InterPro, PANTHER, and NCBI Conserved Domain Search.

| File | What |
| --- | --- |
| `allergen_metadata.csv` | One row per allergen: IUIS name, crop, species, protein and nucleotide accessions, AllergenOnline evidence, protein family, and family ID. The dashboard loader reads this file. |
| `allergens_protein.fasta` | The nine reference proteins. |
| `allergens_nucleotide.fasta` | The nine reference coding sequences. |
| `homologs/` | One FASTA per protein family: the reference plus related sequences at ≥70% similarity, used to build the HMMER profiles in Phase 3. Gly m 5 and Ara h 1 share a family, so `Allergen3,4_seedstorage.fasta` covers both. |

`allergens_protein.fasta` is kept as curated. Its first line is a description rather than a FASTA header, so the later phases each used a reformatted copy. The one the screening used is [`03_screening/data/allergens_protein_clean.fasta`](../03_screening/data/allergens_protein_clean.fasta).

These files were curated by hand in the team's shared Drive, so there is no script or environment for this phase.
