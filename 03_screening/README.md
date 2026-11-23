# Phase 3 — BLAST/HMMER screening

**Pixi env:** `pixi shell -e screening`

The environment includes BLAST+, HMMER, MAFFT, Biopython, and pandas, which covers the scripts on the `bash-blast-hmmer` branch (`Part3_BLAST_HMMER/scripts/`). For example:

```bash
pixi run -e screening python Part3_BLAST_HMMER/scripts/run_blastp_batch.py --project-root "$HOME/Documents/Final_Project" --dry-run
```
