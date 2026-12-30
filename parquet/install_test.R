# Does an installed biomaRt answer from the published files? Needs only the package
# and a connection to Hugging Face: Rscript install_test.R
# "parquet" never contacts a BioMart server, so a pass can't come from Ensembl.
suppressPackageStartupMessages(library(biomaRt))
rscript <- file.path(R.home("bin"), "Rscript")
at <- c("ensembl_gene_id", "chromosome_name", "start_position")
tp53 <- function(mart) getBM(at, "hgnc_symbol", "tp53", mart)$start_position
one <- function() tp53(useEnsembl("genes", "hsapiens_gene_ensembl"))
options(biomaRt.backend = "parquet")
if (identical(commandArgs(TRUE), "child")) { stopifnot(one() == 7661779); quit() }

self <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
# a space and an accent: common in Windows user names
Sys.setenv(BIOMART_CACHE = file.path(tempdir(), "café cache", "biomaRt"))
stopifnot(one() == 7661779)
stopifnot(tp53(useMart("ensembl", "hsapiens_gene_ensembl", host = "https://www.ensembl.org")) == 7661779)
stopifnot(tp53(useEnsembl("genes", "hsapiens_gene_ensembl", GRCh = 37)) == 7565097)
yeast <- getBM(c("ensembl_gene_id", "ensembl_exon_id", "rank"), mart = useEnsembl("genes", "scerevisiae_gene_ensembl"))
stopifnot(nrow(yeast) > 7000)
cat("queries: ok\n")

# A new session with no network: everything needed is cached.
Sys.setenv(https_proxy = "http://127.0.0.1:9")
stopifnot(system2(rscript, c(shQuote(self), "child")) == 0)
Sys.unsetenv("https_proxy")
cat("offline from cache: ok\n")

# Sessions that fill one empty cache together.
Sys.setenv(BIOMART_CACHE = file.path(tempdir(), "shared"))
cl <- parallel::makePSOCKcluster(4)
codes <- parallel::parSapply(cl, 1:4, function(i, r, s) system2(r, c(shQuote(s), "child")), rscript, self)
# Many sessions create a new cache at the same instant.
raced <- replicate(20, parallel::clusterCall(cl, function(dir, at) {
  Sys.setenv(BIOMART_CACHE = dir)
  while (Sys.time() < at) NULL
  tryCatch({ biomaRt:::.openTableCache(); "ok" }, error = conditionMessage)
}, tempfile("race"), Sys.time() + 0.05))
parallel::stopCluster(cl)
stopifnot(unlist(raced) == "ok")
stopifnot(codes == 0, length(list.files(paste0(Sys.getenv("BIOMART_CACHE"), "-tables"), "^part-")) == 0)
cat("parallel sessions: ok\n")

biomartCacheInfo()
biomartCacheClear(tables = TRUE)
stopifnot(one() == 7661779)
cat("clear and download again: ok\n")
