#!/usr/bin/env python3
"""Convert Ensembl mart MySQL dumps to Parquet with the duckdb CLI.

    convert.py DUMPDIR OUTDIR TABLE_PREFIX

Writes OUTDIR/<table>.parquet and OUTDIR/types.tsv (table, column, MySQL type;
"_bin" marks case-sensitive columns). Exon tables also get <table>.slim.parquet.
Integers become BIGINT; floats and decimals keep the text MySQL dumped, so
output matches the archive byte for byte.
"""
import gzip
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# Exon tables are by far the largest. "<table>.slim.parquet" repeats the columns most
# exon queries use, so those queries skip a download almost three times the size.
SLIM = re.compile(r"(transcript_id_\d+_key|stable_id_\d+|seq_region_(start|end)_\d+|rank_\d+|is_constitutive_\d+|(end_)?phase_\d+)$")

INTS = {"tinyint", "smallint", "mediumint", "int", "bigint"}


def schema(path: Path) -> dict[str, list[tuple[str, str]]]:
    out: dict[str, list[tuple[str, str]]] = {}
    for m in re.finditer(r"CREATE TABLE `(\w+)` \((.*?)\n\)", gzip.open(path, "rt").read(), re.S):
        out[m[1]] = [(c, t + ("_bin" if re.search(r"_bin\b", rest) else "")) for c, t, rest in re.findall(r"^\s+`([^`]+)` (\w+)(.*)", m[2], re.M)]
    return out


def sql(src: Path, dst: Path, cols: list[tuple[str, str]]) -> str:
    spec = ",".join(f"'{c}':'VARCHAR'" for c, _ in cols)
    # ponytail: the only escapes handled are \N and \\. main() stops on any
    # other; port bmload's parser if a dump has them.
    sel = ",".join(
        f'"{c}"::BIGINT AS "{c}"' if t in INTS else f"regexp_replace(\"{c}\", '\\\\(.)', '\\1', 'g') AS \"{c}\""
        for c, t in cols
    )
    keys = [c for c, _ in cols if c.endswith("_key")]
    order = f' ORDER BY "{keys[0]}"' if keys else ""  # sorted on the join key, so row groups prune
    return (
        f"COPY (SELECT {sel} FROM read_csv('{src}', delim='\\t', header=false, quote='', escape='', "
        f"nullstr='\\N', auto_detect=false, columns={{{spec}}}){order}) TO '{dst}' (FORMAT parquet, COMPRESSION zstd)"
    )


def main(dumps: Path, out: Path, prefix: str) -> None:
    tables = {t: c for t, c in schema(next(dumps.glob("*.sql.gz"))).items() if t.startswith(prefix) and "_transcript_variation" not in t}
    absent = [t for t in tables if not (dumps / f"{t}.txt.gz").exists()]
    if absent or not tables:
        sys.exit(f"{prefix}: {len(absent)} of {len(tables)} tables have no dump, e.g. {absent[:3]}")
    if out.exists():
        shutil.rmtree(out)  # no leftovers from an earlier run
    out.mkdir(parents=True)

    def one(t: str) -> None:
        q = "SET threads=4; " + sql(dumps / f"{t}.txt.gz", out / f"{t}.parquet", tables[t])
        r = subprocess.run(["duckdb", "-init", "/dev/null", "-bail", "-c", q], capture_output=True, text=True)
        if r.returncode:
            (out / f"{t}.parquet").unlink(missing_ok=True)
            raise RuntimeError(f"{t}: {r.stderr}")
        escapes, lines = set(), 0
        with gzip.open(dumps / f"{t}.txt.gz") as f:
            for line in f:
                lines += 1
                if b"\\" in line:
                    escapes |= set(re.findall(rb"\\(.)", line, re.S))
        rows = int(subprocess.run(["duckdb", "-init", "/dev/null", "-noheader", "-csv", "-c", f"SELECT count(*) FROM '{out / t}.parquet'"], capture_output=True, text=True, check=True).stdout)
        # Ensembl's GRCh37 113 dump has 70 empty tables
        if rows != lines or rows == 0 or escapes - {b"N", b"\\"}:
            raise RuntimeError(f"{t}: {rows} rows from {lines} lines, escapes {escapes}")

    with ThreadPoolExecutor(8) as ex:
        list(ex.map(one, tables))
    for t in [t for t in tables if t.endswith("__exon_transcript__dm")]:
        tables[f"{t}.slim"] = [c for c in tables[t] if SLIM.match(c[0])]
        cols = ",".join(f'"{c}"' for c, _ in tables[f"{t}.slim"])
        q = f"COPY (SELECT {cols} FROM '{out / t}.parquet') TO '{out / t}.slim.parquet' (FORMAT parquet, COMPRESSION zstd)"
        subprocess.run(["duckdb", "-init", "/dev/null", "-bail", "-c", q], check=True, capture_output=True)
    with (out / "types.tsv").open("w") as f:
        f.writelines(f"{t}\t{c}\t{ty}\n" for t, cs in tables.items() for c, ty in cs)
    print(len(tables), "tables")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
