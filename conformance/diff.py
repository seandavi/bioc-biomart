#!/usr/bin/env python3
"""Show how one case differs: diff.py URL CASE_ID. Sequence rows are paired by
their other columns and summarised (length, common prefix/suffix)."""
import gzip, json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import run

base, cid = sys.argv[1], sys.argv[2]
for group, c, path in run.cases([]):
    if c["id"] != cid:
        continue
    want = gzip.open(path).read().decode("utf8", "replace").split("\n")
    got = run.post(base, c["xml"]).decode("utf8", "replace").split("\n")
    print(c["note"], "|", c["xml"][c["xml"].index("<Dataset"):][:400])
    w = {tuple(l.split("\t")[1:]): l.split("\t")[0] for l in want}
    g = {tuple(l.split("\t")[1:]): l.split("\t")[0] for l in got}
    for k in sorted(set(w) | set(g)):
        a, b = w.get(k), g.get(k)
        if a == b:
            continue
        if a is None or b is None:
            print(k, "only in", "reference" if b is None else "ours", (a or b)[:60])
            continue
        p = 0
        while p < min(len(a), len(b)) and a[p] == b[p]:
            p += 1
        s = 0
        while s < min(len(a), len(b)) - p and a[-1 - s] == b[-1 - s]:
            s += 1
        print(k, f"ref len {len(a)} ours {len(b)} common prefix {p} suffix {s} | ref {a[:12]}..{a[-12:]} ours {b[:12]}..{b[-12:]}")
