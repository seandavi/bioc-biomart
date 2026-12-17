#!/usr/bin/env python3
"""Run cases against a server without a reference: list errors and slow queries.
    smoke.py URL [group ...]"""
import collections, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import run

base, groups = sys.argv[1].rstrip("/"), sys.argv[2:]
slow, errs, ex, n = [], collections.Counter(), {}, 0
for g, c, p in run.cases(groups):
    t = time.time()
    try:
        b = run.post(base, c["xml"])
    except Exception as e:
        b = f"HTTP failure {e}".encode()
    dt = time.time() - t
    n += 1
    if b.startswith(b"Query ERROR") or b.startswith(b"HTTP"):
        k = b[:120].decode("utf8", "replace")
        errs[k] += 1
        ex[k] = c["id"]
    if dt > 2:
        slow.append((round(dt, 1), c["id"], len(b), c["note"][:70]))
print(n, "cases")
for k, v in errs.most_common(60):
    print(f"{v:5d}  {k}  e.g. {ex[k]}")
print("slow (>2s):")
for s in sorted(slow, reverse=True)[:20]:
    print("  ", s)
