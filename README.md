# bioc-biomart

vjcitn fork, branch extend.  Explore enhancement of real.jsonl guided by Opus 5

---

A bridge that keeps the `biomaRt` R package useful while Ensembl prepares the service that will
replace BioMart. Ensembl 116 (June 2026) was the last release with marts; this service answers
BioMart queries from a copy of that release, so existing `biomaRt` code keeps working by changing
only the host:

```r
library(biomaRt)
mart <- useMart("ENSEMBL_MART_ENSEMBL", dataset = "hsapiens_gene_ensembl",
                host = "https://biomart.cancerdatasci.org")
getBM(c("ensembl_gene_id", "hgnc_symbol"), filters = "hgnc_symbol", values = "TP53", mart = mart)
```

It is not a new annotation resource and it will not follow Ensembl past release 116: the data is
frozen, and the service is meant to be retired once Ensembl's replacement covers what `biomaRt`
users need. It speaks the BioMart 0.7 `martservice` protocol, so nothing in the R package has to
change. `biomart.cancerdatasci.org` is a testing hostname.

Served: the gene marts (`<species>_gene_ensembl`) and sequences for human, mouse, rat, zebrafish,
fly, worm and yeast. Not loaded: the variation and regulation marts, the variant attributes of
the gene marts (`mart_transcript_variation` tables), the mouse-strains mart and all other species.

## How it works

```
biomaRt ──HTTPS──> Cloudflare ──> Traefik ──> biomart (Go) ──MySQL protocol──> StarRocks
```

- **Data** is Ensembl's own mart MySQL dumps (`ftp.ensembl.org/pub/release-116/mysql/`), loaded
  table for table into StarRocks by `cmd/bmload`. Integer columns stay integers; floats and
  decimals are stored as the text MySQL dumped, so output is byte-identical.
- **Metadata** (`type=registry|datasets|attributes|filters|configuration`) is served from the
  responses recorded from `jun2026.archive.ensembl.org`, embedded in the binary (`meta/116`).
- **Queries** are planned from the same DatasetConfig XML the Perl server used: each attribute and
  filter names a table, a column and a key; the deepest key picks the main table; dimension
  tables join on their key. `mart/query.go` is a port of `BioMart::Dataset::TableSet`.
- **Sequences** (`getSequence`) are stitched from the sequence mart's 100 kb chunks, following
  `BioMart::Dataset::GenomicSequence` (`mart/seq.go`).
- **Linked datasets** (`getLDS`) become one SQL join through the Importable/Exportable pair the
  two datasets share.

## Running it

`just` lists the tasks. `just load` loads the dumps (about 15 minutes for the seven species),
`just serve` runs a local server, `just deploy` rebuilds the container behind Traefik. The
service reads StarRocks as the read-only user `biomart`; `STARROCKS_DSN` is its only required
setting.

## Conformance

The archive is frozen, so every response recorded from it is a permanent expected result.

- `conformance/cases/*.jsonl` are the queries: generated from the configurations (every attribute
  collection and every filter of every dataset, sequences, errors) by `conformance/gen.py`, plus
  `real.jsonl`, 202 queries mined from the source of 94 Bioconductor packages that call biomaRt.
- `conformance/expected/` holds the archive's answers (a digest for responses over 4 MB).
- `just check` compares a server with them. `pass` is byte-identical; `order` is identical after
  sorting rows (BioMart defines no row order).

Two result classes are not failures:

- `unverified`: the archive itself answers wrongly. Linked queries (`getLDS`) usually come back
  with no rows there, and sequence queries intermittently return nothing or
  `Filter upstream_flank NOT FOUND`, depending on which archive worker answers. The recorder
  retries until it gets rows; where it never does, our rows cannot be checked.
- `deviation`: we differ on purpose (below).

## Deliberate differences from the archive

- `getLDS` returns the homolog pairs. The archive returns an empty table for most inputs.
- Gene-level sequence types (`gene_exon_intron`, `gene_flank`, `coding_gene_flank`) return
  sequences for every dataset. The archive returns none for human and fly; its worm answers
  match ours.
- A query with `limitSize` returns the first rows in key order; the archive returns the first
  rows in MySQL's physical table order.
- A sequence attribute requested on its own returns the sequences; the archive returns nothing
  or raw coordinate rows.
- A boolean filter given `value="only"|"excluded"` is accepted; the archive dies with a Perl error.
- Filters that reach into other marts are rejected with a clear message: `go_parent_term`,
  `go_parent_name`, `band_start`/`band_end`, `marker_start`/`marker_end`, `so_consequence_name`.
- Attributes on tables that are not loaded (variants) are rejected with a clear message.

Quirks that are reproduced because clients may depend on them: case-insensitive value matching,
attribute-page and `maxSelect` validation errors, `;`-merged attribute values and dropped trailing
empty columns in sequence results, the one-base-short upstream flank on the last UTR sequence of a
query, and case-sensitive attribute names.
