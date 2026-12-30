# The unmodified biomaRt API on the Parquet backend: Rscript demo.R PARQUET_DIR
# Replaces biomaRt's two server calls, then compares data frames with the Ensembl archive.
suppressPackageStartupMessages(library(biomaRt))
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "backend.R"))
dir <- commandArgs(TRUE)[1]
meta <- function(f) paste0(paste(readLines(gzfile(file.path(here, "../meta/116", paste0(f, ".gz"))), warn = FALSE), collapse = "\n"), "\n")
ds <- bm_dataset(file.path(here, "../meta/116/configuration.hsapiens_gene_ensembl.xml.gz"), bm_types(file.path(dir, "types.tsv")))
con <- DBI::dbConnect(duckdb::duckdb())
src <- function(t) sprintf("read_parquet('%s/%s.parquet')", dir, t)

real <- list(q = biomaRt:::.submitQueryXML, r = biomaRt:::bmRequest)
swap <- function(q, r) {
  assignInNamespace(".submitQueryXML", q, "biomaRt")
  assignInNamespace("bmRequest", r, "biomaRt")
}
calls <- 0
use_parquet <- function() swap(
  function(host, query, http_config) { calls <<- calls + 1; bm_run(con, bm_plan(ds, query, src)) },
  function(request, ..., http_config, verbose = FALSE) {
    calls <<- calls + 1
    a <- list(...)
    switch(a$type, registry = meta("registry.xml"), version = "0.7\n", datasets = meta(sprintf("datasets.%s.txt", a$mart)),
      meta(sprintf("%s.%s.txt", a$type, a$dataset)))
  })

www <- "https://www.ensembl.org"; ens <- "ENSEMBL_MART_ENSEMBL"; hs <- "hsapiens_gene_ensembl"
genes <- c("ENSG00000141510", "ENSG00000012048", "ENSG00000139618")
tests <- list(
  MGFR = function(h) getBM(c("ensembl_gene_id", "hgnc_symbol", "entrezgene_id"), "ensembl_gene_id", genes, useDataset(hs, useMart(ens, host = h)), useCache = FALSE),
  PPInfer = function(h) getBM(c("ensembl_peptide_id", "hgnc_symbol"), "ensembl_peptide_id", "ENSP00000269305", useEnsembl("ensembl", hs, host = h), useCache = FALSE),
  Pigengene = function(h) getBM(c("ensembl_gene_id", "mmusculus_homolog_ensembl_gene"), "ensembl_gene_id", genes, useMart(ens, hs, host = h), useCache = FALSE),
  region = function(h) getBM(c("ensembl_transcript_id", "strand", "transcript_start"), c("chromosome_name", "start", "end"), list(17, 7500000, 7700000), useMart(ens, hs, host = h), useCache = FALSE),
  bad_attribute = function(h) getBM("no_such_thing", "ensembl_gene_id", genes, useMart(ens, hs, host = h), useCache = FALSE))
run <- function(f, h) {
  Sys.setenv(BIOMART_CACHE = tempfile()) # biomaRt caches metadata too: start each run empty
  attempt(f, h)
}
attempt <- function(f, h) tryCatch(suppressWarnings(suppressMessages(f(h))), error = function(e) conditionMessage(e))
srt <- function(d) if (is.data.frame(d)) { d <- d[do.call(order, d), , drop = FALSE]; rownames(d) <- NULL; d } else d
for (n in names(tests)) {
  swap(real$q, real$r)
  now <- run(tests[[n]], www)
  want <- run(tests[[n]], "https://jun2026.archive.ensembl.org")
  use_parquet(); calls <- 0
  got <- run(tests[[n]], www)
  cat(sprintf("%-14s today: %-34s parquet: %-10s identical to archive: %s (backend calls %d)\n", n,
    if (is.data.frame(now)) "works" else substr(gsub("\n", " ", now), 1, 32), if (is.data.frame(got)) paste(nrow(got), "rows") else "error",
    identical(srt(got), srt(want)), calls))
  if (!identical(srt(got), srt(want))) { str(got); str(want) }
}
