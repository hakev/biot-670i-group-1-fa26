# Database

[`schema.sql`](schema.sql) defines the MySQL database that backs the dashboard.

- **Production:** a hosted MySQL 8 instance (free tier, e.g. Aiven or TiDB Cloud). The app connects with a read-only user.
- **Local dev:** the same schema in a SQLite file, filled with fake data by `pixi run fake-db`.

Create the tables in an empty database with:

```bash
DATABASE_URL='mysql+pymysql://USER:PASS@HOST:PORT/DBNAME?ssl_verify_cert=true' pixi run init-db
```

## Handoff files (data contract)

Each phase drops a tab-separated file that the loader (`05_dashboard/etl/load.py`) reads into one table. Column names match the table columns in `schema.sql`; leave out the ID columns and use accessions/names to link rows instead.

| File | Produced by | Table | Links via |
| --- | --- | --- | --- |
| `01_allergen_reference/allergens.tsv` | Phase 1 | `allergens` | — |
| `02_crop_data/samples.tsv` | Phase 2 | `samples` | — |
| `03_screening/hits.tsv` | Phase 3 | `hits` | `accession` (sample), `iuis_name` (allergen), plus a `hit_key` column the variants file can refer to |
| `04_variants/variants.tsv` | Phase 4 | `variants` | `hit_key` |

These are proposals — change them together before the real data lands, and update this table.
