# Database

[`schema.sql`](schema.sql) defines the database that backs the dashboard.

- **Production:** a free Aiven PostgreSQL service (Aiven's MySQL is no longer free). The schema sticks to SQL that also runs on MySQL. The app should connect with a read-only user.
- **Connection URL:** `postgresql+psycopg://USER:PASS@HOST:PORT/defaultdb?sslmode=require`. Never commit it.
- **Local dev:** the same schema in a SQLite file, filled with fake data by `pixi run fake-db`.

Create the tables in an empty database with:

```bash
DATABASE_URL='postgresql+psycopg://...' pixi run init-db
```

## Loading real results

Phases 3 and 4 are loaded straight from Bash's `Part3_BLAST_HMMER/` folder by [`05_dashboard/etl/part3.py`](../05_dashboard/etl/part3.py), which checks that his candidate, variant, and geography files agree before anything is written. Allergens come from the Phase 1 metadata in `05_dashboard/etl/reference.py`.

```bash
DATABASE_URL='postgresql+psycopg://...' pixi run load-db             # replace all rows
DATABASE_URL='postgresql+psycopg://...' pixi run load-db --recreate  # after schema.sql changes
cd 05_dashboard && pixi run -e dashboard python -m etl.load --sqlite data/real.sqlite  # local file
```

## Handoff files (original proposal)

The proposal below predates Bash's results and isn't used by the loader right now. Samples currently come from Bash's geography summary, so Kevin's sample metadata (collection year, platform, cultivar) isn't loaded yet.

Each phase drops a tab-separated file that the loader (`05_dashboard/etl/load.py`) reads into one table. Column names match the table columns in `schema.sql`; leave out the ID columns and use accessions/names to link rows instead.

| File | Produced by | Table | Links via |
| --- | --- | --- | --- |
| `01_allergen_reference/allergens.tsv` | Phase 1 | `allergens` | — |
| `02_crop_data/samples.tsv` | Phase 2 | `samples` | — |
| `03_screening/hits.tsv` | Phase 3 | `hits` | `accession` (sample), `iuis_name` (allergen), plus a `hit_key` column the variants file can refer to |
| `04_variants/variants.tsv` | Phase 4 | `variants` | `hit_key` |

These are proposals — change them together before the real data lands, and update this table.
