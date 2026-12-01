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

The loader ([`05_dashboard/etl/load.py`](../05_dashboard/etl/load.py)) reads each phase's files as they are:

| Table | Source |
| --- | --- |
| `allergens` | [`01_allergen_reference/allergen_metadata.csv`](../01_allergen_reference/allergen_metadata.csv) |
| `samples` | The geography summary in [`03_screening/results/`](../03_screening/results), plus cultivar, submitter, and BioProject from [`05_dashboard/etl/ncbi_assemblies.tsv`](../05_dashboard/etl/ncbi_assemblies.tsv) |
| `hits`, `variants` | The filtered candidates, candidate sequences, and quality-reviewed variants in [`03_screening/`](../03_screening) |

[`etl/part3.py`](../05_dashboard/etl/part3.py) checks that the screening files agree with each other and with the allergen table before anything is written.

```bash
DATABASE_URL='postgresql+psycopg://...' pixi run load-db             # replace all rows
DATABASE_URL='postgresql+psycopg://...' pixi run load-db --recreate  # after schema.sql changes
cd 05_dashboard && pixi run -e dashboard python -m etl.load --sqlite data/real.sqlite  # local file
```

`--recreate` drops and rebuilds the tables, which also removes the read-only user's access. Grant it again afterwards, or add new columns in place with `ALTER TABLE` and list them last in the views.
