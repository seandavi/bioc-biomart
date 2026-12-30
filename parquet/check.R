# Conformance: Rscript check.R SOURCE_DIR EXPECTED_DIR SPECIES [group ...]
# Runs one species' single-dataset queries through biomaRt's Parquet backend and
# compares them with the archive's recorded answers. SOURCE_DIR holds the
# releases built by build.py, e.g. ensembl-116/. Uses the installed biomaRt.
suppressPackageStartupMessages(library(biomaRt))
args <- commandArgs(TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
species <- args[3]
options(biomaRt.backend = "parquet", biomaRt.parquet_source = args[1])
Sys.setenv(BIOMART_CACHE = tempfile())
# Row order, and the order of ';'-merged values in a cell, are undefined.
norm <- function(x) sort(strsplit(x, "\n", fixed = TRUE)[[1]], method = "radix")
groups <- if (length(args) > 3) args[-(1:3)] else c("real", paste0(c("attrs-", "filters-", "mixed-"), species))
host <- if ("grch37" %in% groups) "https://grch37.ensembl.org" else "https://jun2026.archive.ensembl.org"
mart <- useMart("ensembl", paste0(species, "_gene_ensembl"), host = host)
known <- "real-a1b738" # the archive drops a blank row from this single-column result
# Large answers are kept as a digest; see digest() in conformance/run.py.
digest <- function(x) {
  split <- function(s, by) strsplit(paste0(s, by), by, fixed = TRUE) # keeps a trailing empty field
  l <- strsplit(x, "\n", fixed = TRUE)[[1]]
  m <- grepl(";", l, fixed = TRUE)
  cells <- function(s) paste(vapply(split(split(s, "\t")[[1]], ";"), function(v) paste(sort(v, method = "radix"), collapse = ";"), ""), collapse = "\t")
  l[m] <- vapply(l[m], cells, "")
  unname(tools::sha256sum(bytes = charToRaw(paste(c("", sort(l, method = "radix")), collapse = "\n"))))
}
if ("grch37" %in% groups && length(groups) > 1) stop("run the grch37 group on its own")
bad <- 0
# Cases the archive never answered, and what a query outside the tables looks like.
gaps <- readLines(file.path(here, "../conformance/unrecorded.txt"))
elsewhere <- 'name ?= ?"(peptide|cdna|coding|[35]utr|gene_exon|gene_exon_intron|transcript_exon_intron|\\w*flank)"|limitSize'
for (g in groups) {
  n <- c(pass = 0, both_error = 0, error_text = 0, known = 0, FAIL = 0, skipped = 0, unrecorded = 0); secs <- c()
  for (l in readLines(file.path(here, "../conformance/cases", paste0(g, ".jsonl")))) {
    case <- jsonlite::fromJSON(l)
    d <- regmatches(case$xml, gregexpr('Dataset name ?= ?"\\w+"', case$xml))[[1]]
    if (length(d) != 1 || !grepl(paste0(species, "_gene_ensembl"), d)) next
    f <- file.path(args[2], g, paste0(case$id, ".txt.gz"))
    big <- sub("txt.gz$", "digest.json", f)
    if (!file.exists(f) && file.exists(big)) {
      got <- tryCatch(biomaRt:::.queryParquet(mart, case$xml), error = conditionMessage)
      r <- if (digest(got) == jsonlite::fromJSON(big)$sorted_sha256) "pass" else "FAIL"
      n[r] <- n[r] + 1
      if (r == "FAIL") { bad <- bad + 1; cat("FAIL", case$id, "digest\n") }
      next
    }
    if (!file.exists(f)) {
      n["unrecorded"] <- n["unrecorded"] + 1
      if (!paste0(g, "/", case$id) %in% gaps) { bad <- bad + 1; cat("FAIL", case$id, "has no recorded answer\n") }
      next
    }
    con <- gzfile(f, "rb"); want <- readChar(con, 5e7, useBytes = TRUE); close(con)
    t <- system.time(got <- tryCatch(biomaRt:::.queryParquet(mart, case$xml), error = conditionMessage))[3]
    if (grepl("not supported by the Parquet|Attribute \\S+ needs another|Filter \\S+ needs dataset", got) && grepl(elsewhere, case$xml)) { n["skipped"] <- n["skipped"] + 1; next }
    r <- if (startsWith(got, "Query ERROR") && grepl(got, want, fixed = TRUE, useBytes = TRUE)) "both_error" else
      # the GRCh37 server's error depends on which of its workers answers
      if (startsWith(got, "Query ERROR") && startsWith(want, "Query ERROR")) "error_text" else
      if (!startsWith(got, "Query ERROR") && identical(norm(got), norm(want))) "pass" else if (case$id %in% known && identical(norm(sub("\n\n", "\n", got, fixed = TRUE)), norm(want))) "known" else "FAIL"
    n[r] <- n[r] + 1; secs <- c(secs, t)
    if (r == "FAIL" && (bad <- bad + 1) <= 25) cat("FAIL", case$id, substr(case$note, 1, 110), "\n  want:", length(norm(want)), substr(want, 1, 160), "\n  got: ", length(norm(got)), substr(got, 1, 160), "\n")
  }
  if (n[["pass"]] == 0) stop(g, ": nothing matched; check EXPECTED_DIR and SPECIES")
  cat(g, paste(names(n), n, sep = "=", collapse = " "), sprintf("| median %.3fs max %.2fs\n", stats::median(secs), max(secs)))
}
quit(status = bad > 0)
