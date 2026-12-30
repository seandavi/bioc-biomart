# Parquet files for biomaRt

Builds the Ensembl gene mart tables that `biomaRt` can query without a BioMart server, and checks its
answers against Ensembl's. The query code is in `biomaRt` itself (`R/parquet_files.R`,
`R/parquet_query.R`).

| Hugging Face dataset | Contents |
|---|---|
| [Bioconductor/ensembl-116](https://huggingface.co/datasets/Bioconductor/ensembl-116) | Human, mouse, rat, zebrafish, fly, worm and yeast |
| [Bioconductor/ensembl-grch37-111](https://huggingface.co/datasets/Bioconductor/ensembl-grch37-111) | Human on GRCh37 |

| File | What it does |
|---|---|
| `convert.py` | Mart MySQL dumps to Parquet (needs the `duckdb` CLI) |
| `build.py` | Assembles a release: tables, metadata, dataset card and `index.json` |
| `cards/` | The dataset cards |
| `check.R` | Compares `biomaRt`'s answers with the recorded ones |
| `bench.R` | Times the mined package queries against Hugging Face, with an empty cache and a full one |

Not included: sequences, the variation tables (the GRCh37 ones alone are 565 GB as text) and the other marts.

## Making a release

```sh
python3 parquet/convert.py DUMPS PARQUET/hsapiens hsapiens_gene_ensembl   # once per species
python3 parquet/build.py PARQUET meta/116 parquet/cards/ensembl-116.md OUT/ensembl-116
Rscript parquet/check.R OUT conformance/expected hsapiens                 # once per species
hf upload Bioconductor/ensembl-116 OUT/ensembl-116 . --repo-type dataset
hf repo tag create Bioconductor/ensembl-116 v1 --repo-type dataset
```

Upload a changed build under a new tag. Then put the commit and the checksum of `index.json` in `.parquetReleases` in `biomaRt`. Published
builds don't change: `biomaRt` versions already released depend on their commits.

## Results (2026-12-29, onclappc02)

**Correctness, Ensembl 116, all seven species:** 4,099 recorded answers match, ignoring row order, and 19
are errors in both. One doesn't: `real-a1b738` has an extra blank row here, which the archive drops from a
single-column result. 18 queries that need sequences or a second dataset were skipped, and 7 have no
recorded answer.

**Correctness, GRCh37 (release 111):** a random sample of 105 queries, 96 of them answered by
`grch37.ensembl.org`. 56 match, 39 are errors in both (14 worded differently), and `real-a1b738` differs as
above. That is a much smaller test than the one for 116.

**Speed:** 131 mined package queries for human, through `biomaRt`, downloading from Hugging Face:

| | median | 90% | max |
|---|---|---|---|
| First query, empty cache | 0.95 s | 3.5 s | 61 s (5.2M rows) |
| Same query again | 0.07 s | 0.23 s | 20 s |
| Download | 5.7 MB | 61 MB | 120 MB |

This machine has a very fast connection; downloads will take much longer on a home network.
