"""Generate a fake dataset so the dashboard can be built before real results exist.

Writes to the local SQLite dev database by default. Every accession starts with "FAKE"
and the values are random, so nothing here is a real finding.

    pixi run fake-db                       # 05_dashboard/data/dev.sqlite
    python -m etl.fake_data --out x.sqlite  # somewhere else
"""

import argparse
import random
from pathlib import Path

import pandas as pd
from etl.db import DEV_DB_PATH, apply_schema, get_engine

# Real allergen records from the Phase 1 metadata table (Allergen Metadata.csv), copied
# verbatim. Only the samples, hits, and variants below are fake.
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

# Imported-sample countries per crop. Every crop also gets U.S. (local) samples.
CROP_COUNTRIES = {
    "soybean": [("Brazil", "BRA"), ("Argentina", "ARG"), ("China", "CHN"), ("India", "IND")],
    "peanut": [("China", "CHN"), ("India", "IND"), ("Nigeria", "NGA"), ("Argentina", "ARG")],
    "wheat": [("India", "IND"), ("Ukraine", "UKR"), ("France", "FRA"), ("Australia", "AUS")],
}

# The metadata doesn't include protein lengths, so fake hits and variants assume this many
# residues for every allergen.
FAKE_PROTEIN_LENGTH = 300
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
SAMPLES_PER_CROP = 20


def passes(method: str, pct_identity: float | None, coverage: float, evalue: float) -> bool:
    """Placeholder thresholds — the real ones come from Phase 3's literature review."""
    if method == "hmmer":
        return evalue <= 1e-10 and coverage >= 70
    return pct_identity >= 70 and coverage >= 70 and evalue <= 1e-10


def make_tables(seed: int = 670) -> dict[str, pd.DataFrame]:
    rng = random.Random(seed)

    allergens = pd.DataFrame(ALLERGENS, columns=ALLERGEN_COLUMNS)
    allergens.insert(0, "allergen_id", range(1, len(allergens) + 1))
    allergens["sources"] = "AllergenOnline, NCBI, InterPro"
    allergens["protein_length"] = None

    samples = []
    for crop, countries in CROP_COUNTRIES.items():
        for _ in range(SAMPLES_PER_CROP):
            country, iso3 = (
                ("United States", "USA") if rng.random() < 0.4 else rng.choice(countries)
            )
            seq_type = rng.choice(["DNA", "RNA"])
            samples.append(
                {
                    "sample_id": len(samples) + 1,
                    "accession": f"FAKE{len(samples) + 1:05d}",
                    "study_accession": f"FAKEPRJ{rng.randint(1, 12):03d}",
                    "crop": crop,
                    "species": CROP_SPECIES[crop],
                    "cultivar": None,
                    "country": country,
                    "country_iso3": iso3,
                    "origin": "local" if iso3 == "USA" else "imported",
                    "seq_type": seq_type,
                    "data_format": "assembly" if rng.random() < 0.7 else "reads",
                    "platform": "Illumina NovaSeq" if seq_type == "DNA" else "Illumina HiSeq",
                    "collection_year": rng.randint(2012, 2025),
                }
            )
    samples = pd.DataFrame(samples)

    # A few "hotspot" positions per allergen so the variants view shows some structure.
    hotspots = {
        a.allergen_id: rng.sample(range(1, FAKE_PROTEIN_LENGTH + 1), 5)
        for a in allergens.itertuples()
    }

    crop_families = allergens.groupby("source_food")["protein_family"].agg(set).to_dict()
    # Each country gets its own chance that a sample has any allergen matches at all, so
    # detection rates vary by country instead of all landing near 100%.
    country_rate = {c: rng.uniform(0.3, 0.95) for c in sorted(samples["country"].unique())}

    hits, variants = [], []
    for s in samples.itertuples():
        if rng.random() > country_rate[s.country]:
            continue
        for a in allergens.itertuples():
            same_crop = a.source_food == s.crop
            # Cross-crop matches to allergens in the same protein family, e.g. the seed
            # storage proteins shared by soybean and peanut.
            same_family = not same_crop and a.protein_family in crop_families[s.crop]
            if not (same_crop and rng.random() < 0.85) and not (same_family and rng.random() < 0.5):
                continue

            for method in ["blastx", "hmmer"] if rng.random() < 0.6 else ["blastx"]:
                if same_crop:
                    mean_id = 97 if s.origin == "local" else 94
                    pct_identity = min(100.0, max(60.0, rng.gauss(mean_id, 2.5)))
                    coverage = min(100.0, max(40.0, rng.gauss(90, 8)))
                    evalue = 10 ** -rng.uniform(40, 150)
                else:
                    pct_identity = rng.uniform(40, 72)
                    coverage = rng.uniform(30, 85)
                    evalue = 10 ** -rng.uniform(3, 30)
                if method == "hmmer":
                    pct_identity = None

                hit_id = len(hits) + 1
                ok = passes(method, pct_identity, coverage, evalue)
                hits.append(
                    {
                        "hit_id": hit_id,
                        "sample_id": s.sample_id,
                        "allergen_id": a.allergen_id,
                        "method": method,
                        "query_id": f"contig_{rng.randint(1, 99999)}",
                        "pct_identity": round(pct_identity, 2) if pct_identity else None,
                        "coverage": round(coverage, 2),
                        "alignment_length": round(FAKE_PROTEIN_LENGTH * coverage / 100),
                        "evalue": evalue,
                        "bitscore": round(rng.uniform(80, 900) * coverage / 100, 1),
                        "passes_threshold": ok,
                    }
                )

                if method != "blastx" or not ok:
                    continue
                n_diffs = round(FAKE_PROTEIN_LENGTH * (100 - pct_identity) / 100)
                for _ in range(n_diffs):
                    if rng.random() < (0.7 if s.origin == "imported" else 0.4):
                        pos = rng.choice(hotspots[a.allergen_id])
                    else:
                        pos = rng.randint(1, FAKE_PROTEIN_LENGTH)
                    vtype = rng.choices(
                        ["substitution", "insertion", "deletion"], weights=[90, 5, 5]
                    )[0]
                    ref = "" if vtype == "insertion" else rng.choice(AMINO_ACIDS)
                    alt = "" if vtype == "deletion" else rng.choice(AMINO_ACIDS.replace(ref, ""))
                    variants.append(
                        {
                            "variant_id": len(variants) + 1,
                            "hit_id": hit_id,
                            "ref_position": pos,
                            "ref_residue": ref,
                            "alt_residue": alt,
                            "variant_type": vtype,
                        }
                    )

    return {
        "allergens": allergens,
        "samples": samples,
        "hits": pd.DataFrame(hits),
        "variants": pd.DataFrame(variants),
    }


def write_fake_db(path: Path, seed: int = 670) -> dict[str, pd.DataFrame]:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.unlink(missing_ok=True)
    engine = get_engine(f"sqlite:///{path}")
    apply_schema(engine)
    tables = make_tables(seed)
    for name, df in tables.items():
        df.to_sql(name, engine, if_exists="append", index=False)
    engine.dispose()
    return tables


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=DEV_DB_PATH, help="SQLite file to write")
    parser.add_argument("--seed", type=int, default=670)
    args = parser.parse_args()
    tables = write_fake_db(args.out, args.seed)
    counts = ", ".join(f"{len(df)} {name}" for name, df in tables.items())
    print(f"Wrote {args.out} ({counts})")


if __name__ == "__main__":
    main()
