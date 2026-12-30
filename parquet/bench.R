# Time the mined human package queries against Hugging Face through biomaRt's
# Parquet backend, each with an empty table cache, then again with it filled.
# Uses the installed biomaRt. OUT names a CSV for the per-query numbers.
suppressPackageStartupMessages(library(biomaRt))
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
options(biomaRt.backend = "parquet", biomaRt.parquet_source = NULL)
Sys.setenv(BIOMART_CACHE = tempfile())
mart <- useMart("ensembl", "hsapiens_gene_ensembl")
cache <- biomaRt:::.parquetCacheLocation()
meta <- list.files(cache) # index, attribute lists and so on: fetched once per user
invisible(biomaRt:::.parquetDataset(mart))
el <- function(e) unname(system.time(e)[3])
out <- list(); left_out <- character()
for (l in readLines(file.path(here, "../conformance/cases/real.jsonl"))) {
  case <- jsonlite::fromJSON(l)
  biomartCacheClear(tables = TRUE)
  first <- el(a <- tryCatch(suppressMessages(biomaRt:::.queryParquet(mart, case$xml)), error = function(e) {
    if (!startsWith(conditionMessage(e), "Query ERROR")) stop(e)
  }))
  if (is.null(a)) { left_out <- c(left_out, case$id); next }
  f <- list.files(cache, full.names = TRUE)
  f <- f[nchar(basename(f)) == 64]
  again <- el(biomaRt:::.queryParquet(mart, case$xml))
  out[[length(out) + 1]] <- data.frame(id = case$id, rows = lengths(regmatches(a, gregexpr("\n", a))) - 1,
    tables = length(f), MB = sum(file.size(f)) / 1e6, first = first, again = again)
}
d <- do.call(rbind, out)
write.csv(d, Sys.getenv("OUT", "bench.csv"), row.names = FALSE)
cat(nrow(d), "queries; not answered (other species, sequences, errors):", length(left_out), "\n")
print(round(t(vapply(d[-1], stats::quantile, numeric(5), probs = c(0, .5, .9, .95, 1))), 3))
