from pathlib import Path
import csv
from collections import Counter

def find_project_root():
    script = Path(__file__).resolve()
    for candidate in [Path.cwd(), *script.parents]:
        if (
            candidate / "Original_Files/Kevin/03. Validated Protein FASTA"
        ).is_dir():
            return candidate
    raise SystemExit("STOP: Project root not found.")

# I locate the project inputs and protect the existing dated report.
ROOT = find_project_root()
FASTAS = ROOT / "Original_Files/Kevin/03. Validated Protein FASTA"
OUTPUT = ROOT / "Reports/Integrated_Protein_Candidates_2026-10-23.csv"
assert not OUTPUT.exists(), f"Report already exists: {OUTPUT}"
rows = []
for fasta in sorted(FASTAS.glob("*/*_strict.faa")):
    crop, assembly = fasta.parent.name, fasta.stem
    blast_file = ROOT / "Working_Files/BLAST/Results" / crop / (assembly + "_blastp.tsv")
    hmm_dir = ROOT / "Working_Files/HMMER/Results" / crop / assembly
    assert blast_file.is_file(), blast_file
    tables = sorted(hmm_dir.glob("*.tblout"))
    domains = sorted(hmm_dir.glob("*.domtblout"))
    assert len(tables) == len(domains) == 8, assembly
    proteins = {}
    # I collect the strongest BLASTP match for each crop protein.
    with blast_file.open() as handle:
        for f in csv.reader(handle, delimiter="\t"):
            assert len(f) == 16, (blast_file, len(f))
            protein = f[1]
            hit = (float(f[10]), -float(f[11]))
            record = proteins.setdefault(protein, {"blast": None, "hmmer": None, "coverage": {}})
            if record["blast"] is None or hit < record["blast"][0]:
                record["blast"] = (hit, f)
    # I add the best full-sequence HMMER evidence for each protein.
    for table in tables:
        for line in table.open():
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split()
            assert len(f) >= 18, table
            protein, evalue, profile = f[0], float(f[4]), f[2]
            record = proteins.setdefault(protein, {"blast": None, "hmmer": None, "coverage": {}})
            if record["hmmer"] is None or evalue < record["hmmer"][0]:
                record["hmmer"] = (evalue, profile)
    # I calculate profile coverage from the HMMER domain coordinates.
    for table in domains:
        for line in table.open():
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split()
            assert len(f) >= 22, table
            protein, profile = f[0], f[3]
            length, start, end = int(f[5]), int(f[15]), int(f[16])
            assert 1 <= start <= end <= length, table
            record = proteins.get(protein)
            if record is not None:
                coverage = (end - start + 1) / length
                record["coverage"][profile] = max(record["coverage"].get(profile, 0), coverage)
    # I combine the available evidence and label how each protein was detected.
    for protein, record in sorted(proteins.items()):
        blast, hmmer = record["blast"], record["hmmer"]
        assert blast is not None or hmmer is not None
        if blast is not None:
            f = blast[1]
            query, identity, query_coverage, blast_evalue = f[0], f[2], f[14], f[10]
        else:
            query = identity = query_coverage = blast_evalue = ""
        profile = hmmer[1] if hmmer else ""
        hmm_evalue = hmmer[0] if hmmer else ""
        hmm_coverage = record["coverage"].get(profile, "") if hmmer else ""
        method = "both" if blast and hmmer else ("blastp_only" if blast else "hmmer_only")
        rows.append([crop, assembly, protein, method, query, identity, query_coverage, blast_evalue, profile, hmm_evalue, round(hmm_coverage * 100, 2) if hmm_coverage != "" else ""])
# I check the expected baseline counts before writing the integrated report.
assert len(rows) == 3643, f"Unexpected protein count: {len(rows)}"
counts = Counter(r[3] for r in rows)
assert counts == {"both": 1560, "hmmer_only": 2083}, counts
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
with OUTPUT.open("x", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["crop", "assembly", "protein_id", "detection_method", "blast_query_id", "blast_identity_pct", "blast_query_coverage_pct", "blast_evalue", "best_hmm_profile", "best_hmmer_full_sequence_evalue", "best_profile_domain_coverage_pct"])
    writer.writerows(rows)
print("REPORT SAVED:", OUTPUT)
print("PROTEIN RECORDS:", len(rows))
print("METHOD COUNTS:", dict(counts))
print("INTEGRATED CANDIDATE REPORT COMPLETE")
