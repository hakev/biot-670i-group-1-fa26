"""Turn the Phase 3 screening and variant outputs (03_screening/) into dashboard tables.

Reads Basheer's files as they are, without asking for a new format:

- data/Filtered_Protein_Candidates_*.csv: the filtered candidate proteins, with BLASTP and
  HMMER statistics.
- results/Protein_Variants_Quality_Reviewed_*.csv: the allergen reference each candidate
  was aligned to, its review flags, and its substitutions/insertions/deletions.
- results/Geographic_Candidate_Summary_*.csv: country of origin for each assembly.
- data/Filtered_Candidate_Proteins_*.fasta: candidate protein sequences, hashed so the
  dashboard can count identical sequences (isoform records of one gene) once.

Genomes screened later live in supplements/<name>/ with the same layout and are added on.

Cultivar, submitter, and study for each assembly come from etl/ncbi_assemblies.tsv (see
etl/ncbi.py).

One assembly becomes one sample. Each candidate becomes one `blastp` hit (when it has BLAST
evidence) and one `hmmer` hit, both pointing at the candidate's assigned reference allergen.
"""

import hashlib
import re
from pathlib import Path

import pandas as pd
from etl.reference import ALLERGEN_COLUMNS, ALLERGENS, CROP_SPECIES

EVALUE_MAX = 1e-5
HMMER_COVERAGE_MIN = 80.0
BLAST_PASS_CATEGORIES = {"HIGH_BLAST_SIMILARITY", "MODERATE_BLAST_SIMILARITY"}

NCBI_PATH = Path(__file__).with_name("ncbi_assemblies.tsv")

COUNTRY_ISO3 = {
    "United States": "USA",
    "China": "CHN",
    "Brazil": "BRA",
    "South Korea": "KOR",
}


class Part3Error(ValueError):
    """Raised when the Phase 3 files don't line up with each other or with the allergen table."""


def _latest(folder: Path, pattern: str) -> Path:
    """Newest dated file matching `pattern` (file names end in YYYY-MM-DD)."""
    matches = sorted(folder.glob(pattern))
    if not matches:
        raise Part3Error(f"No file matching {pattern} in {folder}")
    return matches[-1]


def _sources(part3_dir: Path, folder: str, pattern: str) -> list[Path]:
    """The newest matching file in `folder`, plus the newest in each supplements/*/`folder`.

    Supplements add genomes screened after the original run (for example Williams 82) in the
    same file formats, without editing the original dated files.
    """
    paths = [_latest(part3_dir / folder, pattern)]
    for supplement in sorted((part3_dir / "supplements").glob("*/")):
        paths.append(_latest(supplement / folder, pattern))
    return paths


def _read_csvs(paths: list[Path], **kwargs) -> pd.DataFrame:
    return pd.concat([pd.read_csv(path, **kwargs) for path in paths], ignore_index=True)


def _accession(reference_id: str) -> str:
    """'sp|P43237.1|ALL11_ARAHY' -> 'P43237.1'; plain accessions pass through."""
    return reference_id.split("|")[1] if reference_id.startswith("sp|") else reference_id


def _parse_assembly(assembly: str) -> tuple[str, str]:
    """'SAMN08051159__GCF_003086295.3_strict' -> ('SAMN08051159', 'GCF_003086295.3')."""
    m = re.fullmatch(r"(SAMN\d+)__(GC[AF]_\d+\.\d+)(?:_.*)?", assembly)
    if not m:
        raise Part3Error(f"Unexpected assembly label: {assembly}")
    return m.group(1), m.group(2)


def _check(failures: list[str], ok: bool, message: str) -> None:
    if not ok:
        failures.append(message)


def read_part3(part3_dir: Path) -> dict[str, pd.DataFrame]:
    candidates = _read_csvs(
        _sources(part3_dir, "data", "Filtered_Protein_Candidates_*.csv"), keep_default_na=False
    )
    variants = _read_csvs(
        _sources(part3_dir, "results", "Protein_Variants_Quality_Reviewed_*.csv"),
        keep_default_na=False,
    )
    geo = _read_csvs(_sources(part3_dir, "results", "Geographic_Candidate_Summary_*.csv"))
    sequence_hash: dict[tuple[str, str], str] = {}
    for fasta in _sources(part3_dir, "data", "Filtered_Candidate_Proteins_*.fasta"):
        sequence_hash |= _read_sequence_hashes(fasta)

    failures: list[str] = []

    # --- allergens: Phase 1 metadata, plus reference lengths from the alignments ---
    allergens = pd.DataFrame(ALLERGENS, columns=ALLERGEN_COLUMNS)
    allergens.insert(0, "allergen_id", range(1, len(allergens) + 1))
    allergens["sources"] = "AllergenOnline, NCBI, InterPro"
    variants["protein_accession"] = variants["reference_id"].map(_accession)
    lengths = variants.groupby("protein_accession")["reference_length"].first()
    allergens["protein_length"] = allergens["protein_accession"].map(lengths).astype("Int64")
    allergen_id = allergens.set_index("protein_accession")["allergen_id"]

    unknown_refs = set(variants["protein_accession"]) - set(allergen_id.index)
    _check(failures, not unknown_refs, f"References not in the allergen table: {unknown_refs}")

    # --- samples: one per assembly, plus NCBI details ---
    geo[["crop", "country"]] = geo[["crop", "reported_country"]]
    ncbi = pd.read_csv(NCBI_PATH, sep="\t", dtype=str).set_index("accession")
    missing_ncbi = set(geo["assembly_accession"]) - set(ncbi.index)
    _check(failures, not missing_ncbi, f"Run etl/ncbi.py; no NCBI details for {missing_ncbi}")
    ncbi = ncbi.reindex(geo["assembly_accession"])
    unknown_countries = set(geo["country"]) - set(COUNTRY_ISO3)
    _check(failures, not unknown_countries, f"Add ISO3 codes for: {unknown_countries}")
    samples = pd.DataFrame(
        {
            "sample_id": range(1, len(geo) + 1),
            "accession": geo["assembly_accession"],
            "biosample": geo["biosample"],
            "study_accession": ncbi["bioproject"].values,
            "crop": geo["crop"].str.lower(),
            "species": geo["crop"].str.lower().map(CROP_SPECIES),
            "cultivar": ncbi["cultivar"].values,
            "submitter": ncbi["submitter"].values,
            "country": geo["country"],
            "country_iso3": geo["country"].map(COUNTRY_ISO3),
            "location": geo["reported_location"],
            "origin": geo["geographic_group"].map({"USA": "local", "International": "imported"}),
            "seq_type": "DNA",
            "data_format": "assembly",
            "platform": None,
            "collection_year": None,
        }
    )
    _check(failures, samples["origin"].notna().all(), "Unknown geographic_group values")
    sample_id = samples.set_index("accession")["sample_id"]

    # --- candidates: join the screening stats to the reference assignment ---
    candidates["protein"] = candidates["protein_id"].str.split("|").str[0]
    key = ["assembly", "protein"]
    variants = variants.rename(columns={"protein_id": "protein"})
    for name, df in [("candidates", candidates), ("variants", variants)]:
        dupes = df.duplicated(key).sum()
        _check(failures, dupes == 0, f"{dupes} duplicate candidates in the {name} file")
    merged = candidates.merge(variants, on=key, how="outer", indicator=True, suffixes=("", "_v"))
    unmatched = (merged["_merge"] != "both").sum()
    _check(failures, unmatched == 0, f"{unmatched} candidates missing from one of the files")
    merged = merged[merged["_merge"] == "both"]

    blast_ref = merged["blast_query_id"].map(_accession)
    disagree = (merged["detection_method"] == "both") & (blast_ref != merged["protein_accession"])
    _check(failures, not disagree.any(), f"{disagree.sum()} BLAST/variant reference mismatches")

    accessions = merged["assembly"].map(lambda a: _parse_assembly(a)[1])
    unknown_assemblies = set(accessions) - set(sample_id.index)
    _check(failures, not unknown_assemblies, f"Assemblies missing geography: {unknown_assemblies}")
    per_assembly = accessions.value_counts()
    expected = geo.set_index("assembly_accession")["baseline_candidate_count"]
    mismatched = expected[per_assembly.reindex(expected.index, fill_value=0) != expected]
    _check(failures, mismatched.empty, f"Candidate counts differ from geography summary for "
           f"{list(mismatched.index)}")  # fmt: skip

    missing_seqs = sum((a, p) not in sequence_hash for a, p in merged[key].itertuples(index=False))
    _check(failures, missing_seqs == 0, f"{missing_seqs} candidates missing from the FASTA")

    if failures:
        raise Part3Error("Part 3 files don't line up:\n- " + "\n- ".join(failures))

    merged = merged.assign(
        sample_id=accessions.map(sample_id).values,
        allergen_id=merged["protein_accession"].map(allergen_id).values,
        review_flags=merged["quality_flags"].replace("NONE", ""),
        sequence_hash=[sequence_hash[k] for k in merged[key].itertuples(index=False)],
    )

    # --- hits: a blastp row (if any) and an hmmer row per candidate ---
    hits, variant_hit = [], {}
    for c in merged.itertuples():
        common = {
            "sample_id": c.sample_id,
            "allergen_id": c.allergen_id,
            "query_id": c.protein,
            "alignment_length": None,
            "bitscore": None,
            "review_flags": c.review_flags,
            "sequence_hash": c.sequence_hash,
        }
        if c.detection_method == "both":
            hits.append(
                common
                | {
                    "method": "blastp",
                    "pct_identity": float(c.blast_identity_pct),
                    "coverage": float(c.blast_query_coverage_pct),
                    "evalue": float(c.blast_evalue),
                    "passes_threshold": c.screening_category in BLAST_PASS_CATEGORIES,
                }
            )
            if c.reference_assignment == "BLAST_REFERENCE":
                variant_hit[(c.assembly, c.protein)] = len(hits)
        evalue, coverage = (
            float(c.best_hmmer_full_sequence_evalue),
            float(c.best_profile_domain_coverage_pct),
        )
        hits.append(
            common
            | {
                "method": "hmmer",
                "pct_identity": None,
                "coverage": coverage,
                "evalue": evalue,
                "passes_threshold": evalue <= EVALUE_MAX and coverage >= HMMER_COVERAGE_MIN,
            }
        )
        variant_hit.setdefault((c.assembly, c.protein), len(hits))
    hits = pd.DataFrame(hits)
    hits.insert(0, "hit_id", range(1, len(hits) + 1))

    # --- variants: one row per substitution / insertion / deletion event ---
    rows = []
    for c in merged.itertuples():
        hit_id = variant_hit[(c.assembly, c.protein)]
        rows += [(hit_id, *v) for v in _parse_variants(c.substitutions, c.deletions, c.insertions)]
    variants_out = pd.DataFrame(
        rows, columns=["hit_id", "ref_position", "ref_residue", "alt_residue", "variant_type"]
    )
    variants_out.insert(0, "variant_id", range(1, len(variants_out) + 1))

    expected_events = (
        merged[["substitution_count", "deletion_event_count", "insertion_event_count"]]
        .astype(int)
        .to_numpy()
        .sum()
    )
    if len(variants_out) != expected_events:
        raise Part3Error(f"Parsed {len(variants_out)} variant events, expected {expected_events}")

    return {"allergens": allergens, "samples": samples, "hits": hits, "variants": variants_out}


def _read_sequence_hashes(fasta: Path) -> dict[tuple[str, str], str]:
    """MD5 of each candidate's protein sequence, keyed by (assembly, protein accession).

    Headers look like '>Peanut|SAMN..._strict|NP_001363136.1|...'.
    """
    seqs: dict[tuple[str, str], list[str]] = {}
    current = None
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            fields = line[1:].split("|")
            current = (fields[1], fields[2])
            seqs[current] = []
        elif current:
            seqs[current].append(line.strip())
    return {k: hashlib.md5("".join(v).encode()).hexdigest() for k, v in seqs.items()}


def _parse_variants(subs: str, dels: str, ins: str) -> list[tuple[int, str, str, str]]:
    """Expand the compact variant strings into (position, ref, alt, type) tuples.

    substitutions 'Q24H;R30K'   -> (24, 'Q', 'H', 'substitution'), ...
    deletions     '474-476:QEW' -> (474, 'QEW', '', 'deletion')
    insertions    'after_26:S'  -> (26, '', 'S', 'insertion'), inserted after residue 26
    """
    out = []
    for s in filter(None, subs.split(";")):
        m = re.fullmatch(r"([A-Z*])(\d+)([A-Z*])", s)
        if not m:
            raise Part3Error(f"Can't parse substitution {s!r}")
        out.append((int(m.group(2)), m.group(1), m.group(3), "substitution"))
    for d in filter(None, dels.split(";")):
        m = re.fullmatch(r"(\d+)-(\d+):([A-Z*]+)", d)
        if not m:
            raise Part3Error(f"Can't parse deletion {d!r}")
        out.append((int(m.group(1)), m.group(3), "", "deletion"))
    for i in filter(None, ins.split(";")):
        m = re.fullmatch(r"after_(\d+):([A-Z*]+)", i)
        if not m:
            raise Part3Error(f"Can't parse insertion {i!r}")
        out.append((int(m.group(1)), "", m.group(2), "insertion"))
    return out
