#!/usr/bin/env python3
"""Assemble one Hugging Face release from converted tables and saved metadata.

    build.py PARQUET_DIR META_DIR README OUTDIR

PARQUET_DIR holds convert.py output, one directory per species. META_DIR is
laid out like meta/116. Writes tables/, meta/, README.md and index.json, which
lists every file's size and sha256, and stops if the configuration names a
column the tables lack.
"""
import gzip
import hashlib
import json
import os
import re
import shutil
import sys
from pathlib import Path
from xml.etree import ElementTree


def missing(config: Path, types: Path) -> set[str]:
    """Visible attributes whose table exists but whose column does not."""
    cols: dict[str, set[str]] = {}
    for line in types.read_text().splitlines():
        t, c, _ = line.split("\t")
        cols.setdefault(t, set()).add(c.lower())
    root = ElementTree.fromstring(gzip.open(config).read())
    bad = set()
    for a in root.iter("AttributeDescription"):
        t, f = a.get("tableConstraint", ""), a.get("field", "").lower()
        if a.get("hidden") != "true" and f and t in cols and f not in cols[t]:
            bad.add(f"{a.get('internalName')}: {t}.{f}")
    return bad


def main(parquet: Path, meta: Path, readme: Path, out: Path) -> None:
    want = {f.name.split(".")[1].removesuffix("_gene_ensembl") for f in meta.glob("configuration.*_gene_ensembl.xml.gz")}
    have = {d.name for d in parquet.iterdir() if d.is_dir()}
    if want != have:
        sys.exit(f"{meta} and {parquet} cover different species: {sorted(want ^ have)}")
    for f in ("registry.xml.gz", "datasets.ENSEMBL_MART_ENSEMBL.txt.gz"):
        if not (meta / f).exists():
            sys.exit(f"no {f} in {meta}")
    if out.exists():
        shutil.rmtree(out)
    (out / "meta").mkdir(parents=True)
    shutil.copy(readme, out / "README.md")
    for f in meta.iterdir():
        species = re.match(r"(attributes|filters|configuration)\.(\w+)_(gene_ensembl)\.", f.name)
        if f.name.startswith(("registry", "datasets.ENSEMBL_MART_ENSEMBL")) or (species and (parquet / species[2]).is_dir()):
            shutil.copy(f, out / "meta")
    for d in sorted(p for p in parquet.iterdir() if p.is_dir()):
        ds = f"{d.name}_gene_ensembl"
        typed = {line.split("\t")[0] for line in (d / "types.tsv").read_text().splitlines()}
        differ = typed ^ {f.name.removesuffix(".parquet") for f in d.glob("*.parquet")}
        if differ or not typed:
            sys.exit(f"{ds}: types.tsv and the Parquet files differ: {sorted(differ)[:5]}")
        for t in ("attributes", "filters", "configuration"):
            if not list(meta.glob(f"{t}.{ds}.*.gz")):
                sys.exit(f"{ds}: no {t} in {meta}")
        bad = missing(meta / f"configuration.{ds}.xml.gz", d / "types.tsv")
        if bad:
            sys.exit(f"{ds}: {len(bad)} attributes have no column, e.g. {sorted(bad)[:5]}")
        (out / f"meta/types.{ds}.tsv.gz").write_bytes(gzip.compress((d / "types.tsv").read_bytes(), mtime=0))
        (out / "tables" / ds).mkdir(parents=True)
        for f in d.glob("*.parquet"):
            os.link(f, out / "tables" / ds / f.name)
    files = [
        {"path": str(f.relative_to(out)), "size": f.stat().st_size, "sha256": hashlib.sha256(f.read_bytes()).hexdigest()}
        for f in sorted(out.rglob("*"))
        if f.is_file() and f.name != "README.md"
    ]
    (out / "index.json").write_text(json.dumps({"format": 1, "files": files}, indent=0) + "\n")
    print(len(files), "files,", round(sum(f["size"] for f in files) / 1e9, 2), "GB")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:5]))
