# Prototype: a Parquet backend for biomaRt

`biomaRt` reaches BioMart through two internal functions, `bmRequest()` and `.submitQueryXML()`. This
prototype answers both from static files: mart tables as Parquet, queried with DuckDB in the R session.

| File | What it does |
|---|---|
| `convert.py` | Mart MySQL dumps to Parquet (needs the `duckdb` CLI) |
| `backend.R` | Query XML to SQL to TSV; a port of `mart/config.go` and `mart/query.go` |
| `check.R` | Compares answers with the Ensembl archive's recorded ones |
| `bench.R` | Times the mined package queries over HTTPS, cold and warm |
| `demo.R` | Runs the unmodified `biomaRt` API on this backend, against the live archive |

Covers `getBM()` on the human gene mart, release 116. Not covered: sequences, `getLDS()`, `limitSize`,
other species, releases and marts.

## Results (2026-12-29, onclappc02, files in a private R2 bucket)

**Correctness:** 1,291 of 1,292 recorded answers match, ignoring row order (14 of them are matching errors).
The other one, `real-a1b738`, has one extra blank row here: the archive drops it from a single-column
result. The Go server does the same as this backend.

**Speed:** the 131 mined package queries this backend supports, each on a new DuckDB instance:

| | median | 90% | 95% | max |
|---|---|---|---|---|
| Remote read, cold | 0.76 s | 1.5 s | 2.5 s | 28 s (5.2M rows) |
| Remote read, warm | 0.32 s | 0.65 s | 0.89 s | 19 s |
| Whole-table download plus first query | 0.30 s | 0.91 s | 1.1 s | 20 s |
| Query on downloaded tables | 0.03 s | 0.18 s | 0.55 s | 14 s |
| Download size | 5.7 MB | 113 MB | 113 MB | 120 MB |

This machine has a very fast connection. The download rows will be much slower on a home network;
remote reads transfer less but make a median of 13 requests per query. Loading the `httpfs` extension
is not included in the timings.
