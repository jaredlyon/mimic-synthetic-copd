# Project database (DuckDB)

`mimic.duckdb` is the normalized version of `Data/SmallCopd.csv`. DuckDB is a single-file database: there's no server, and
`duckdb`, Python and R all open the same file.

| Table | Grain | Key |
|---|---|---|
| `patients` | one row per patient | `subject_id` |
| `lab_items` | one row per lab item (MIMIC-IV `d_labitems`) | `itemid` |
| `lab_events` | one row per lab result (MIMIC-IV `labevents`) | `labevent_id` → `patients`, `lab_items` |
| `raw.smallcopd` | the CSV as-is, all text | none |

## Build / rebuild

```bash
duckdb -bail /srv/project/db/mimic.duckdb -f /srv/project/db/build.sql
```

Takes seconds. It first prints a dependency check: for each column assigned to `patients` or `lab_items`, how many
keys have more than one value. Any non-zero row means that column doesn't belong in that table and the build will
stop at that table's primary key; move the column (see the comment in `build.sql`) and rebuild.

New CSVs: add a `read_csv(...)` staging table plus `CREATE TABLE`/`INSERT` blocks to `build.sql`, the same way.

Testing a change without touching real data (also the safe way to get AI help with the SQL):
`python3 db/fake_csv.py /tmp/fake.csv`, which writes made-up rows with the same 34 columns, then run `build.sql`
with its `read_csv` path pointed at `/tmp/fake.csv` and a scratch `.duckdb` file.

## Connect

```bash
duckdb -readonly /srv/project/db/mimic.duckdb
```
```python
import duckdb
con = duckdb.connect("/srv/project/db/mimic.duckdb", read_only=True)
df = con.sql("select * from patients").df()
```
```r
library(DBI)
con <- dbConnect(duckdb::duckdb(), "/srv/project/db/mimic.duckdb", read_only = TRUE)
df <- dbGetQuery(con, "select * from patients")
dbDisconnect(con, shutdown = TRUE)
```

**Open it read-only.** Any number of read-only connections can share the file, but a read-write connection locks it
for everyone else. Only open read-write to rebuild or to save new tables, and close it right after. For your own
scratch tables, use a separate file in your home folder and `ATTACH '/srv/project/db/mimic.duckdb' (READ_ONLY)`.

## Data rule

MIMIC-IV data use agreement: the data and anything derived from it stay on this server. Never paste rows, query
results or screenshots of them into ChatGPT, Claude, Copilot chat or any other online service.
