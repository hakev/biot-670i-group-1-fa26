"""Reference data shared by the loader and the fake-data generator."""

# Allergen records from the Phase 1 metadata table (Allergen Metadata.csv), copied verbatim.
# TODO: read Phase 1's own file instead once it is in the repo.
ALLERGEN_COLUMNS = [
    "iuis_name", "protein_name", "source_food", "source_species", "protein_accession",
    "nucleotide_accession", "allergen_evidence", "protein_family", "family_id",
]  # fmt: skip
ALLERGENS = [
    ("Gly m 7.0101", "seed biotinylated protein 68 kDa isoform", "soybean", "Glycine max",
     "ACS49840.1", "GQ168590.1", "IgE plus basophil+ or SPT+",
     "Late embryogenesis abundant (LEA) domain-containing protein family", "PANTHER PTHR47877"),
    ("Gly m 4.0101", "Gly m 4", "soybean", "Glycine max", "CAA42646.1", "X60043.1",
     "IgE plus basophil+ or SPT+", "Bet v 1 type allergen", "IPR024949"),
    ("Gly m 5.0101", "Alpha subunit beta congl", "soybean", "Glycine max", "BAA23360.2",
     "AB008678.2", "IgE but no biological test", "Seed storage and funtional proteins",
     "IPR050253"),
    ("Ara h 1", "Ara h 1", "peanut", "Arachis hypogaea", "P43237.1", "L38853.1",
     "IgE plus basophil+ or SPT+", "Seed storage and funtional proteins", "IPR050253"),
    ("Ara h 2.0201", "Ara h 2.02", "peanut", "Arachis hypogaea", "AAN77576.1", "AY158467.1",
     "IgE plus basophil+ or SPT+", "Napin/ 2S seed storage protein/Conglutin", "IRP000617"),
    ("Ara h 15.0101", "Oleosin 3", "peanut", "Arachis hypogaea", "AAU21501.1", "AY722696.1",
     "IgE plus basophil+ or SPT+", "Oleosin", "IPR000136"),
    ("Tri a 29.0101", "alpha amylase inhibitor CM1, partial", "wheat", "Triticum aestivum",
     "CAZ76052.1", "FN429984.1", "IgE plus basophil+ or SPT+",
     "Cereal seed allergen/grain softness/trypsin and alpha-amylase inhibitor", "IPR006106"),
    ("Tri tu 14", "type 1 non specific lipid transfer protein precursor", "wheat",
     "Triticum aestivum", "CAH69206.1", "AJ852555.1", "IgE plus basophil+ or SPT+",
     "Plant non-specific lipid-transfer protein/Par allergen", "IPR000528"),
    ("Tri a 45.0101", "ElF1 superfamily transcriptions factor", "wheat", "Triticum aestivum",
     "AKJ77985.1", "KP399782.1", "IgE but no biological test",
     "Transcription elongation factor 1 (ElF1)", "IPR007808"),
]  # fmt: skip

CROP_SPECIES = {
    "soybean": "Glycine max",
    "peanut": "Arachis hypogaea",
    "wheat": "Triticum aestivum",
}
