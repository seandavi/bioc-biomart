# Conformance: Rscript check.R PARQUET_DIR EXPECTED_DIR [group ...]
# Compares single-dataset human queries with the archive's recorded answers.
args <- commandArgs(TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "backend.R"))
cfg <- file.path(here, "../meta/116/configuration.hsapiens_gene_ensembl.xml.gz")
cat(sprintf("config parsed in %.1fs\n", system.time(ds <- bm_dataset(cfg, bm_types(file.path(args[1], "types.tsv"))))[3]))
con <- DBI::dbConnect(duckdb::duckdb())
src <- function(t) sprintf("read_parquet('%s/%s.parquet')", args[1], t)
# Row order, and the order of ';'-merged values in a cell, are undefined.
norm <- function(x) sort(strsplit(x, "\n", fixed = TRUE)[[1]], method = "radix")
groups <- if (length(args) > 2) args[-(1:2)] else c("real", "attrs-hsapiens", "filters-hsapiens", "mixed-hsapiens")
bad <- 0
for (g in groups) {
  n <- c(pass = 0, both_error = 0, FAIL = 0, skipped = 0, unrecorded = 0); secs <- c()
  for (l in readLines(file.path(here, "../conformance/cases", paste0(g, ".jsonl")))) {
    case <- jsonlite::fromJSON(l)
    d <- regmatches(case$xml, gregexpr('Dataset name ?= ?"\\w+"', case$xml))[[1]]
    if (length(d) != 1 || !grepl("hsapiens_gene_ensembl", d)) next
    f <- file.path(args[2], g, paste0(case$id, ".txt.gz"))
    if (!file.exists(f)) { n["unrecorded"] <- n["unrecorded"] + 1; next }
    want <- readChar(gzcon(file(f, "rb")), 5e7, useBytes = TRUE); closeAllConnections()
    t <- system.time(got <- tryCatch(bm_run(con, bm_plan(ds, case$xml, src)), error = function(e) paste("ERR", conditionMessage(e))))[3]
    if (grepl("^ERR (not supported by|Attribute \\S+ needs)", got)) { n["skipped"] <- n["skipped"] + 1; next }
    want_err <- grepl("^Query ERROR", want, useBytes = TRUE)
    msg <- sub("^ERR ", "", got)
    r <- if (startsWith(got, "ERR ") && want_err && grepl(msg, want, fixed = TRUE, useBytes = TRUE)) "both_error" else
      if (!startsWith(got, "ERR ") && identical(norm(got), norm(want))) "pass" else "FAIL"
    n[r] <- n[r] + 1; secs <- c(secs, t)
    if (r == "FAIL" && (bad <- bad + 1) <= 25) cat("FAIL", case$id, substr(case$note, 1, 110), "\n  want:", length(norm(want)), substr(want, 1, 160), "\n  got: ", length(norm(got)), substr(got, 1, 160), "\n")
  }
  cat(g, paste(names(n), n, sep = "=", collapse = " "), sprintf("| median %.3fs max %.2fs\n", stats::median(secs), max(secs)))
}
quit(status = bad > 0)
