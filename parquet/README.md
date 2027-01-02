# Parquet files for biomaRt

Builds the Ensembl gene mart tables that `biomaRt` can query without a BioMart server, and checks its
answers against Ensembl's. The query code is in `biomaRt` itself (`R/parquet_files.R`,
`R/parquet_query.R`).

| Hugging Face dataset | Contents |
|---|---|
| [Bioconductor/ensembl-116](https://huggingface.co/datasets/Bioconductor/ensembl-116) | Human, mouse, rat, zebrafish, fly, worm and yeast |
| [Bioconductor/ensembl-grch37-116](https://huggingface.co/datasets/Bioconductor/ensembl-grch37-116) | Human on GRCh37 |

| File | What it does |
|---|---|
| `convert.py` | Mart MySQL dumps to Parquet (needs the `duckdb` CLI) |
| `build.py` | Assembles a release: tables, metadata, dataset card and `index.json` |
| `cards/` | The dataset cards |
| `check.R` | Compares `biomaRt`'s answers with the recorded ones |
| `install_test.R` | Tests an installed `biomaRt` against the published files; CI runs it on Linux, macOS and Windows |
| `compare_live.R` | Compares every GRCh37 column with Ensembl's live server; takes days |
| `bench.R` | Times the mined package queries against Hugging Face, with an empty cache and a full one |

Not included: sequences, the variation tables (the GRCh37 ones alone are 565 GB as text) and the other marts.

## Try it

Needs R 4.5 or later. Works on Linux, macOS and Windows.

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("seandavi/biomaRt@parquet-backend")
```

On Linux, CRAN has no prebuilt packages, and compiling `duckdb` can take most of an hour. Posit's package
manager has prebuilt ones: set it as your repository first, with the line for your distribution from
<https://packagemanager.posit.co/client/#/repos/cran/setup>.

Restart R, then run your usual code:

```r
library(biomaRt)
options(biomaRt.backend = "parquet")  # never contact Ensembl's server; error instead

mart <- useEnsembl("genes", dataset = "hsapiens_gene_ensembl")
mart                                  # says "Answered from Parquet files"
getBM(c("ensembl_gene_id", "hgnc_symbol"), "hgnc_symbol", c("TP53", "BRCA1"), mart)
```

Without the option, `biomaRt` still asks Ensembl's server for what the files don't cover. The first use of
a table downloads it: most are small, and the largest human one is 87 MB. `?"parquet-backend"` has the
details, `biomartCacheInfo()` shows where the files are, and `biomartCacheClear(tables = TRUE)` deletes
them. `install_test.R` checks an installation.

To go back to the released version: `BiocManager::install("biomaRt", force = TRUE)`.

Please report problems in [this repository's issues](https://github.com/seandavi/bioc-biomart/issues),
with the query, the output of `sessionInfo()` and what you expected.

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

**Correctness, GRCh37 (release 116):** Ensembl published no GRCh37 mart dump for 116, so the tables come from the
111 dump, the newest complete one. Every attribute and yes/no filter was then compared with the live 116 server:
1,967 queries, 39 million rows, no differences. Four paralog queries never got an answer, and 73 of the 118
attribute queries leave out patches and unplaced scaffolds. See `grch37-116-comparison.tsv`.

**Speed:** 131 mined package queries for human, through `biomaRt`, downloading from Hugging Face:

| | median | 90% | max |
|---|---|---|---|
| First query, empty cache | 0.95 s | 3.5 s | 61 s (5.2M rows) |
| Same query again | 0.07 s | 0.23 s | 20 s |
| Download | 5.7 MB | 61 MB | 120 MB |

This machine has a very fast connection; downloads will take much longer on a home network.
