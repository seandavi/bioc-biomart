---
pretty_name: "Ensembl GRCh37 gene mart, release 116"
license: other
license_name: ensembl-terms-of-use
license_link: https://www.ensembl.org/info/about/legal/index.html
tags: [biology, genomics, ensembl, bioconductor, biomart]
viewer: false
---

# Ensembl GRCh37 gene mart, release 116

**Experimental.** Ensembl's BioMart gene tables as Parquet files, so that the Bioconductor package
[biomaRt](https://bioconductor.org/packages/biomaRt) can answer queries without a BioMart server.

Dataset: human genes on GRCh37.p13, Ensembl release 116.

## Where the data come from

Ensembl published no mart dump for GRCh37 116. The tables here were built from
[the release 111 dump](https://ftp.ensembl.org/pub/grch37/release-111/mysql/ensembl_mart_111/), the newest complete
one, and then compared with release 116 as served by `grch37.ensembl.org`. The lists of attributes and filters come
from that server.

Every attribute and every yes/no filter was compared: 1,967 queries returning 39 million rows, and no differences.
[The results](https://github.com/seandavi/bioc-biomart/blob/main/parquet/grch37-116-comparison.tsv) list each query.
Not compared:

- some paralog attributes on chromosomes 14, 15 and 19, where the server never answered
- genes on patches and unplaced scaffolds, for the 73 of 118 attribute queries that had to be run chromosome by
  chromosome. Ensembl's core gene, transcript, exon, translation and cross-reference tables for GRCh37 are
  identical in 111 and 116.

`dN` and `dS` values of paralogs may have trailing zeros that the server leaves out (`0.45720`, `0.4572`).

## Files

| Path | Contents |
|---|---|
| `tables/<dataset>/` | One Parquet file per mart table, from Ensembl's public MySQL dumps. Table and column names are Ensembl's. `*.slim.parquet` repeats the most used columns of the exon table. |
| `meta/` | The mart server's own lists of marts, datasets, attributes and filters, its dataset configuration, and the MySQL type of each column |
| `index.json` | Size and SHA-256 checksum of every other file, except this one |

Tags (`v1`, `v2`, ...) are builds of the same Ensembl release and don't move.

Not included: sequences, variation, regulation and the other marts.

The data come from [Ensembl](https://www.ensembl.org); see its
[terms of use](https://www.ensembl.org/info/about/legal/index.html) and
[how to cite it](https://www.ensembl.org/info/about/publications.html). This repository is maintained by
the Bioconductor project, not by Ensembl. The code that builds and checks it is in
[seandavi/bioc-biomart](https://github.com/seandavi/bioc-biomart).
