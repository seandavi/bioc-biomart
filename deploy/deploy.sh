#!/usr/bin/env bash
# Build and (re)start the service. The StarRocks password comes from Secret
# Manager at run time; nothing sensitive is written to disk.
set -euo pipefail
cd "$(dirname "$0")"
PW=$(gcloud secrets versions access latest --secret bioc-biomart-starrocks-password --project cdsci-infra)
# query_timeout bounds a runaway query; the account can only read the marts.
export STARROCKS_DSN="biomart:${PW}@tcp(starrocks-fe:9030)/?query_timeout=600"
docker compose up -d --build
docker compose ps
