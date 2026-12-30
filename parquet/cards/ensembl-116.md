---
pretty_name: "Ensembl 116 gene marts"
license: other
license_name: ensembl-terms-of-use
license_link: https://www.ensembl.org/info/about/legal/index.html
tags: [biology, genomics, ensembl, bioconductor, biomart]
viewer: false
---

# Ensembl 116 gene marts

**Experimental.** Ensembl's BioMart gene tables as Parquet files, so that the Bioconductor package
[biomaRt](https://bioconductor.org/packages/biomaRt) can answer queries without a BioMart server.

Datasets: human, mouse, rat, zebrafish, *Drosophila melanogaster*, *Caenorhabditis elegans* and *Saccharomyces cerevisiae*, from Ensembl release 116 (June 2026), source: `https://ftp.ensembl.org/pub/release-116/mysql/ensembl_mart_116/`.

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
