#!/usr/bin/env python3
"""Protein variant analysis for BIOT 670I allergen screening."""
from Bio import SeqIO, Align
  # Compare each candidate with its reference to identify sequence differences.
def detect_variants(reference, candidate):
  aligner = Align.PairwiseAligner()
  # Align the full sequences to compare their overall differences.
  aligner.mode = "global"
  aligner.match_score = 2
  aligner.mismatch_score = -1
  aligner.open_gap_score = -5
  aligner.extend_gap_score = -0.5
  alignment = aligner.align(str(reference), str(candidate))[0]
  ref_aligned, cand_aligned = alignment[0], alignment[1]
  # Track reference positions to report where variants occur.
  ref_pos = 0
  matches = 0
  substitutions = []
  deletions = []
  insertions = []
  i = 0
  # Scan the alignment to record substitutions, deletions, and insertions.
  while i < len(ref_aligned):
      r, c = ref_aligned[i], cand_aligned[i]
      if r != "-" and c != "-":
          ref_pos += 1
          if r == c:
              matches += 1
          else:
              substitutions.append(f"{r}{ref_pos}{c}")
          i += 1
      elif c == "-":
          start = ref_pos + 1
          deleted = ""
          while i < len(ref_aligned) and cand_aligned[i] == "-":
              deleted += ref_aligned[i]
              ref_pos += 1
              i += 1
          deletions.append(f"{start}-{ref_pos}:{deleted}")
      else:
          anchor = ref_pos
          inserted = ""
          while i < len(ref_aligned) and ref_aligned[i] == "-":
              inserted += cand_aligned[i]
              i += 1
          insertions.append(f"after_{anchor}:{inserted}")
  return {"matches": matches, "identity_ref_pct": round(100 * matches / len(reference), 2), "substitutions": substitutions, "deletions": deletions, "insertions": insertions}

  # Select the BLAST reference when available and otherwise consider an HMM-family reference.
def assign_reference(row):
  blast_ref = row.get("blast_query_id", "").strip()
  hmm_profile = row.get("best_hmm_profile", "").strip()
  provisional_map = {
      "Allergen2_Betv1": "CAA42646.1",
      "Allergen8_type1nonspecific": "CAH69206.1",
  }
  if blast_ref and blast_ref != "NO_BLAST_REFERENCE":
      reference_id = blast_ref
      assignment = "BLAST_REFERENCE"
  else:
      reference_id = provisional_map.get(hmm_profile, "")
      assignment = "PROVISIONAL_HMM_FAMILY_REFERENCE" if reference_id else "UNRESOLVED"
  # Flag these candidates for review rather than treating their matches as confirmation.
  review_flag = "VERIFY_ALLERGEN_STATUS" if reference_id == "AKJ77985.1" else ""
  return reference_id, assignment, review_flag

  # Combine reference assignment and sequence comparison for one candidate.
def analyze_candidate(row, references, proteins):
  reference_id, assignment, review_flag = assign_reference(row)
  crop = row["crop"]
  assembly = row["assembly"]
  protein_id = row["protein_id"].split("|")[0]
  key = (crop, assembly, protein_id)
  # Stop if the assigned reference is missing.
  if reference_id not in references:
      raise ValueError(f"Missing reference: {reference_id}")
  # Check that the candidate sequence was loaded before comparing it.
  if key not in proteins:
      raise ValueError(f"Missing candidate protein: {key}")
  reference = references[reference_id]
  candidate = proteins[key]
  # Calculate sequence differences and reference-based identity.
  variants = detect_variants(reference, candidate)
  return {
      "crop": crop,
      "assembly": assembly,
      "protein_id": protein_id,
      "reference_id": reference_id,
      "reference_assignment": assignment,
      "review_flag": review_flag,
      "reference_length": len(reference),
      "candidate_length": len(candidate),
      "matches": variants["matches"],
      "identity_ref_pct": variants["identity_ref_pct"],
      "substitution_count": len(variants["substitutions"]),
      "deletion_event_count": len(variants["deletions"]),
      "insertion_event_count": len(variants["insertions"]),
      "substitutions": ";".join(variants["substitutions"]),
      "deletions": ";".join(variants["deletions"]),
      "insertions": ";".join(variants["insertions"]),
  }

def main():
  import argparse
  import csv
  from collections import defaultdict, Counter
  from pathlib import Path
  from paths import DATA, REFERENCE_FASTA, RESULTS
  parser = argparse.ArgumentParser(description="Compare screened candidate proteins with assigned references")
  parser.add_argument("--candidates", type=Path, default=DATA / "Filtered_Protein_Candidates_2026-10-24.csv", help="Filtered candidate CSV")
  parser.add_argument("--proteins", type=Path, default=DATA / "Filtered_Candidate_Proteins_2026-10-29.fasta", help="Candidate protein FASTA")
  parser.add_argument("--output", type=Path, default=RESULTS / "Protein_Variants_Reproduced.csv", help="New CSV output path; existing files are never overwritten")
  args = parser.parse_args()
  # Load the filtered screening table to analyze only selected candidates.
  rows = list(csv.DictReader(open(args.candidates, newline="")))
  # Reject empty candidate tables before starting the analysis.
  if not rows:
      raise ValueError("No candidate records found")
  csv_keys = [(r["crop"], r["assembly"], r["protein_id"].split("|")[0]) for r in rows]
  if len(csv_keys) != len(set(csv_keys)):
      raise ValueError("Duplicate candidate identifiers in CSV")
  # Load the cleaned allergen reference sequences for comparison.
  references = {rec.id: str(rec.seq) for rec in SeqIO.parse(REFERENCE_FASTA, "fasta")}
  # Load the compact candidate dataset to avoid depending on the large original files.
  proteins = {}
  for rec in SeqIO.parse(args.proteins, "fasta"):
      crop, assembly, full_id = rec.id.split("|", 2)
      pid = full_id.split("|")[0]
      key = (crop, assembly, pid)
      # Reject duplicate keys to prevent ambiguous sequence assignments.
      if key in proteins:
          raise ValueError(f"Duplicate protein: {key}")
      proteins[key] = str(rec.seq)
  # Require exact agreement between candidate identifiers and FASTA sequences.
  missing = set(csv_keys) - set(proteins)
  extra = set(proteins) - set(csv_keys)
  if missing or extra:
      raise ValueError(f"CSV/FASTA mismatch: {len(missing)} missing, {len(extra)} extra")
  # Analyze every filtered candidate and collect the results.
  results = [analyze_candidate(row, references, proteins) for row in rows]
  output = args.output
  # Protect previous results by refusing to overwrite an existing report.
  if output.exists():
      raise FileExistsError(f"Report already exists: {output}")
  # Create a new CSV to preserve the analysis results for review.
  with output.open("x", newline="") as handle:
      writer = csv.DictWriter(handle, fieldnames=list(results[0]))
      writer.writeheader()
      writer.writerows(results)
  counts = Counter(row["reference_assignment"] for row in results)
  print("CANDIDATES ANALYZED:", len(results))
  print("REFERENCE ASSIGNMENTS:", dict(counts))
  print("EIF1 REVIEW FLAGS:", sum(row["review_flag"] == "VERIFY_ALLERGEN_STATUS" for row in results))
  print("REPORT:", output)
  print("ANALYSIS COMPLETE")
if __name__ == "__main__":
    main()
