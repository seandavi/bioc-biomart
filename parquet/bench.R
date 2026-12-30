# Time the mined package queries over HTTPS, each one cold (new DuckDB, empty cache) then warm.
# Env: S3_ENDPOINT S3_KEY S3_SECRET S3_PREFIX (bucket/path), LINKS (tsv: table, presigned URL), TYPES
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "backend.R"))
ds <- bm_dataset(file.path(here, "../meta/116/configuration.hsapiens_gene_ensembl.xml.gz"), bm_types(Sys.getenv("TYPES")))
links <- utils::read.delim(Sys.getenv("LINKS"), header = FALSE, quote = "", col.names = c("table", "url"))
el <- function(e) unname(system.time(e)[3])
connect <- function() DBI::dbConnect(duckdb::duckdb())
remote <- function() {
  con <- connect()
  DBI::dbExecute(con, "LOAD httpfs")
  DBI::dbExecute(con, sprintf("CREATE SECRET (TYPE s3, KEY_ID '%s', SECRET '%s', ENDPOINT '%s', URL_STYLE 'path', REGION 'auto')",
    Sys.getenv("S3_KEY"), Sys.getenv("S3_SECRET"), Sys.getenv("S3_ENDPOINT")))
  con
}
out <- list()
for (l in readLines(file.path(here, "../conformance/cases/real.jsonl"))) {
  case <- jsonlite::fromJSON(l)
  s3 <- function(t) sprintf("read_parquet('s3://%s/%s.parquet')", Sys.getenv("S3_PREFIX"), t)
  plan <- tryCatch(bm_plan(ds, case$xml, s3), error = function(e) NULL)
  if (is.null(plan)) next
  con <- remote()
  DBI::dbExecute(con, "CALL enable_logging('HTTP')")
  rc <- el(a <- bm_run(con, plan))
  h <- tryCatch(DBI::dbGetQuery(con, "SELECT count(*) n FROM duckdb_logs_parsed('HTTP')")$n, error = function(e) NA)
  rw <- el(bm_run(con, plan))
  DBI::dbDisconnect(con, shutdown = TRUE)

  dir <- tempfile("cache"); dir.create(dir)
  f <- file.path(dir, paste0(plan$tables, ".parquet"))
  dl <- el(r <- curl::multi_download(links$url[match(plan$tables, links$table)], f, progress = FALSE))
  stopifnot(r$status_code == 200)
  con <- connect()
  local <- bm_plan(ds, case$xml, function(t) sprintf("read_parquet('%s/%s.parquet')", dir, t))
  q1 <- el(b <- bm_run(con, local))
  q2 <- el(bm_run(con, local))
  DBI::dbDisconnect(con, shutdown = TRUE)
  mb <- sum(file.size(f)) / 1e6
  unlink(dir, recursive = TRUE)
  stopifnot(identical(sort(strsplit(a, "\n")[[1]]), sort(strsplit(b, "\n")[[1]])))
  out[[length(out) + 1]] <- data.frame(id = case$id, rows = lengths(regmatches(a, gregexpr("\n", a))) - 1, tables = length(f),
    remote_cold = rc, remote_warm = rw, requests = h, download = dl, download_MB = mb, cached = q2, first_total = dl + q1)
}
d <- do.call(rbind, out)
write.csv(d, Sys.getenv("OUT", "bench.csv"), row.names = FALSE)
cat(nrow(d), "queries\n")
print(round(t(vapply(d[-1], stats::quantile, numeric(5), probs = c(0, .5, .9, .95, 1), na.rm = TRUE)), 3))
cat("distinct tables", length(unique(unlist(lapply(out, `[[`, "tables")))), "\n")
