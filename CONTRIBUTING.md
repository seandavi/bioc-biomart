# Contributing

Issues and pull requests are welcome. This project has a narrow goal: answer BioMart queries for
Ensembl 116 exactly as Ensembl's own server did, so that existing `biomaRt` code keeps working.
Changes that bring the server closer to the archive's behavior, make it faster, or make it easier
to run elsewhere are in scope. New query features and newer Ensembl releases are not.

By taking part you agree to follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Reporting a problem

Open an issue with the query that misbehaves. The most useful form is the `biomaRt` call, or the
XML query (`getBM(..., verbose = TRUE)` prints it), plus what the archive returns for the same
query if you can get it.

## Making a change

- The Go version is in `go.mod`. Run `go vet ./...` and `go test ./...` before you open a pull
  request. (`just test` does the same, but the justfile also reads a database password from the
  maintainer's secret store, so it may not run for you.)
- Running a server needs the Ensembl 116 mart tables in StarRocks, loaded with `cmd/bmload`
  from Ensembl's MySQL dumps. MySQL should also work; see "Running against MySQL" in the README.
- If a change can alter responses, run the conformance suite against your server and say in the
  pull request what changed:

  ```
  python3 conformance/run.py check http://127.0.0.1:8088 [group ...]
  ```

  The bar is byte-identical output, or identical after sorting rows. An intentional difference
  from the archive needs an entry in "Deliberate differences from the archive" in the README.
- Please don't re-record expected responses from the archive unless a case is new. Recording is
  deliberately slow, the archive rate-limits, and only one recorder should ever run at a time.
- Keep pull requests to one change each.

## License

By contributing you agree that your contributions are licensed under the [MIT License](LICENSE).
