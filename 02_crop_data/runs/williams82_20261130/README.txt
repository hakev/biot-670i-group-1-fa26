Williams 82 (GCF_000004515.6, BioSample SAMN00002965), run on 2026-11-30 with this folder's
scripts after the original 14 assemblies, in a separate project folder (CROP_DATA_DIR):

  capstone.py download, extract, verify   -> extraction_status.csv, assembly_metadata_verification.csv
  phase3_validate_IDLE.py                 -> phase3_assembly_summary.csv (72,734 strict proteins)
  phase3_export_audit_IDLE.py             -> phase3_export_integrity_report.csv (PASS)
  phase4_handoff_IDLE.py RUN              -> blast_run_status.csv, blast_hits_combined.csv (93 rows)

Paths inside these files are relative to that project folder.
