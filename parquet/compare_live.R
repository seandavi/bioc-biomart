# Compare every column of a published release with a live BioMart server, genome-wide.
# Rscript compare_live.R SOURCE_DIR OUT_DIR [SHARD SHARDS]
# GRCh37; rerun to resume and to retry unanswered queries. Run few shards: the server is slow.
# OUT_DIR/results.tsv has one line per query; answers that differ are kept in OUT_DIR.
suppressPackageStartupMessages(library(biomaRt))
args <- commandArgs(TRUE); shard <- as.integer(c(args[-(1:2)], 0, 1)[1:2]); out <- args[2]; log <- file.path(out, "results.tsv")
options(biomaRt.backend = "parquet", biomaRt.parquet_source = args[1])
Sys.setenv(BIOMART_CACHE = tempfile())
mart <- useEnsembl("genes", "hsapiens_gene_ensembl", GRCh = 37)
ds <- biomaRt:::.parquetDataset(mart)
url <- "https://grch37.ensembl.org/biomart/martservice"
xml <- function(at = NULL, filters = "", count = 0) paste0(
  '<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" uniqueRows="1" count="', count,
  '" datasetConfigVersion="0.6" header="0" formatter="TSV" completionStamp="', 1 - count, '"><Dataset name="hsapiens_gene_ensembl">',
  if (length(at)) paste0('<Attribute name="', at, '"/>', collapse = ""), filters, "</Dataset></Query>")
chrom <- function(ch) sprintf('<Filter name="chromosome_name" value="%s"/>', ch)
ours <- function(q) tryCatch(biomaRt:::.queryParquet(mart, q), error = conditionMessage)
live <- function(q, count, waits) {
  for (wait in waits) {
    r <- tryCatch(curl::curl_fetch_memory(url, curl::handle_setform(curl::new_handle(timeout = 290, useragent = "bioc-biomart-conformance"), query = q)), error = conditionMessage)
    if (is.list(r) && r$status_code == 200) {
      t <- rawToChar(r$content)
      # a complete answer ends with the stamp; anything else was cut short or is an error page
      if (if (count) grepl("^[0-9]+\\s*$", t) else grepl("\\[success\\]\\s*$", t)) return(t)
    }
    Sys.sleep(wait)
  }
  NULL
}
# Numbers are compared by value: release 116 prints 0.4572 where 111 has 0.45720.
trim0 <- function(l) gsub("(^|(?<=\\t))(-?[0-9]+)(?:\\.0+|(\\.[0-9]*[1-9])0+)(?=\\t|$)", "\\2\\3", l, perl = TRUE)
norm <- function(t) { l <- trim0(strsplit(t, "\n", fixed = TRUE)[[1]]); sort(unique(l[nzchar(l) & l != "[success]"]), method = "radix") }
done <- if (file.exists(log)) read.delim(log, header = FALSE, quote = "") else data.frame(V1 = "", V2 = "")
split_up <- unique(sub(" chr .*", "", grep(" chr ", done$V1, value = TRUE))) # already known to be too much at once
done <- done$V1[done$V2 != "NO_ANSWER"]
note <- function(...) { cat(paste(..., sep = "\t"), "\n", sep = "", file = log, append = TRUE); cat(paste(...), "\n") }
one <- function(id, q, count = 0, waits = c(10, 30, 60, 0)) {
  if (id %in% done) return(TRUE)
  x <- ours(q); y <- live(q, count, waits); Sys.sleep(2)
  if (is.null(y)) return(FALSE)
  x <- norm(x); y <- norm(y); a <- setdiff(x, y); b <- setdiff(y, x)
  note(id, if (length(a) + length(b)) "DIFFERS" else "same", length(x), length(y), length(a), length(b))
  if (length(a) + length(b)) { con <- gzfile(file.path(out, paste0(gsub("[^A-Za-z0-9_.-]", "_", id), ".diff.gz")), "w"); writeLines(c(paste0("<", a), paste0(">", b)), con); close(con) }
  TRUE
}
# One query per table and chunk of its attributes, with the identifiers its rows belong to.
at <- ds$attrs[!ds$attrs$foreign & ds$attrs$tableConstraint %in% c("main", names(ds$types)), ]
groups <- split(at$name, paste(sub("^hsapiens_gene_ensembl__", "", at$tableConstraint), at$key))
queries <- list()
for (g in names(groups)) for (chunk in split(groups[[g]], (seq_along(groups[[g]]) - 1) %/% 6)) {
  add <- function(a, id) {
    for (ids in list(c("ensembl_gene_id", "ensembl_transcript_id"), "ensembl_gene_id", NULL)) {
      s <- unique(c(ids, a))
      if (!startsWith(ours(xml(s, chrom("MT"))), "Query ERROR")) { queries[[id]] <<- s; return(TRUE) }
    }
    FALSE
  }
  if (!add(chunk, paste(g, chunk[1]))) for (a in chunk) if (!add(a, paste(g, a))) note(paste(g, a), "UNTESTABLE", 0, 0, 0, 0)
}
bools <- ds$filters[ds$filters$type %in% c("boolean", "boolean_num") & ds$filters$pointerDataset == "", ]
bools <- bools[bools$tableConstraint %in% c("main", names(ds$types)), "internalName"]
cat(length(queries), "attribute queries,", length(bools), "yes/no filters\n")
mine <- function(i) i %% shard[2] == shard[1]
for (b in bools[mine(seq_along(bools))]) if (!one(paste("filter", b), xml(NULL, sprintf('<Filter name="%s" excluded="0"/>', b), 1), 1)) note(paste("filter", b), "NO_ANSWER", 0, 0, 0, 0)
chroms <- c(1:22, "X", "Y", "MT")
ids <- names(queries)
ids <- unique(c(grep("^main|homolog|paralog|phenotype", ids, value = TRUE), ids)) # what matters most first
for (id in ids[mine(seq_along(ids))]) {
  if (id %in% done || (!id %in% split_up && one(id, xml(queries[[id]]), waits = 0))) next
  # too much for one request: chromosome by chromosome (patches and scaffolds left out)
  for (ch in chroms) if (!one(paste(id, "chr", ch), xml(queries[[id]], chrom(ch)))) note(paste(id, "chr", ch), "NO_ANSWER", 0, 0, 0, 0)
}
last <- read.delim(log, header = FALSE, quote = "")
last <- last[!duplicated(last$V1, fromLast = TRUE), ]
cat("finished\n"); print(table(last$V2))
