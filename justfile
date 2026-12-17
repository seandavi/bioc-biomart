# Tasks for bioc-biomart. StarRocks root access comes from Secret Manager.
root_pw := `gcloud secrets versions access latest --secret starrocks-root-password --project cdsci-infra`
dumps := "/data/davsean/biomart-116/dumps"

default:
    @just --list

build:
    go build -o biomart ./cmd/biomart
    go build -o bmload ./cmd/bmload

test:
    go vet ./...
    go test ./...

# Load the downloaded MySQL dumps into StarRocks (skips tables already there).
load: build
    STARROCKS_DSN='root:{{root_pw}}@tcp(127.0.0.1:9030)/' ./bmload -dumps {{dumps}}/ensembl_mart_116
    STARROCKS_DSN='root:{{root_pw}}@tcp(127.0.0.1:9030)/' ./bmload -dumps {{dumps}}/sequence_mart_116 -p 4

# Run a local server on :8088 against StarRocks.
serve: build
    STARROCKS_DSN='root:{{root_pw}}@tcp(127.0.0.1:9030)/' LISTEN=127.0.0.1:8088 ./biomart

# Regenerate the generated conformance cases from the dataset configurations.
cases:
    MYSQL_PWD='{{root_pw}}' python3 conformance/gen.py

# Fetch missing expected responses from the Ensembl archive (slow and polite).
record *groups:
    python3 conformance/run.py record {{groups}}

# Compare a server with the recorded reference responses.
check url="http://127.0.0.1:8088" *groups="":
    python3 conformance/run.py check {{url}} {{groups}}

deploy:
    ./deploy/deploy.sh
