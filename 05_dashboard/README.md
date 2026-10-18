# Phase 5 — Integrated dataset and dashboard

**Pixi env:** `pixi shell -e dashboard`

A Streamlit app that reads the integrated results from MySQL and lets you explore them by crop, origin (local vs. imported), and allergen.

```bash
phase handoff TSVs ──etl/load.py──▶ MySQL ──▶ Streamlit app (Cloud Run)
```

## Layout

| Path | What |
| --- | --- |
| `app/Home.py` | The dashboard: map, detection rates, and sequence identity, local vs. imported |
| `app/data.py` | Database queries, shared sidebar filters, colors |
| `etl/load.py` | Creates the schema and (eventually) loads the handoff files into MySQL |
| `etl/fake_data.py` | Generates fake demo data so the app can be built before real results exist |

## Commands

| Command | What it does |
| --- | --- |
| `pixi run fake-db` | Build `data/dev.sqlite` with fake data |
| `pixi run app` | Run the app locally at [http://localhost:8501](http://localhost:8501) |
| `pixi run lint` | Check style with ruff |
| `pixi run init-db` | Create the tables in the database `DATABASE_URL` points to |
| `pixi run load-db` | Load real results (not implemented yet) |

## Which database it uses

The app reads `DATABASE_URL`, a [SQLAlchemy URL](https://docs.sqlalchemy.org/en/20/core/engines.html#database-urls). If it's unset, the app uses the local fake-data SQLite file and shows a "fake demo data" banner.

```bash
DATABASE_URL='mysql+pymysql://USER:PASS@HOST:PORT/DBNAME' pixi run app
```

Keep queries to plain SQL that runs on both SQLite and MySQL. The schema lives in [`db/schema.sql`](../db/schema.sql).

## Deploying to Cloud Run

The repo-root `Dockerfile` builds the `dashboard` pixi environment into a container. Cloud Build runs it on every push to `main`, so nobody needs Docker installed.

**One-time setup** (Google Cloud Console, personal/school Google account):

1. Create a project and attach a billing account. Add a **budget alert** (e.g. $5) under Billing → Budgets.
2. **Cloud Run → Deploy container → Service → Continuously deploy from a repository.** Connect GitHub (installs the Cloud Build app on this repo), pick branch `^main$`, build type **Dockerfile**, path `/Dockerfile`.
3. Service settings:
   - Region `us-central1`
   - Authentication: allow public access
   - Minimum instances `0`, maximum `1`
   - Memory 1 GiB
   - Request timeout 3600 s
   - **Session affinity** on (Streamlit keeps a WebSocket open per browser tab)
4. **Artifact Registry → the `cloud-run-source-deploy` repo → Cleanup policies:** keep the most recent 2 versions, so old images don't pile up past the free storage allowance.
5. When the hosted MySQL exists: put its URL in **Secret Manager** and expose it to the service as the `DATABASE_URL` environment variable. Until then the container serves the baked-in fake data.
