#!/usr/bin/env python3
"""Conformance runner.

    run.py record [group ...]        fetch missing expected responses from the reference
    run.py check URL [group ...]     run cases against URL and compare with expected

A case passes when the response matches byte for byte, or ("order") when it
matches after sorting lines: BioMart does not define row order.
"""
import gzip, hashlib, json, re, sys, time, urllib.parse, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
REFERENCE = "https://jun2026.archive.ensembl.org"
REFERENCES = {"grch37": "https://grch37.ensembl.org"}  # other groups use REFERENCE


# Queries that link two datasets (sequences, getLDS). The archive answers these
# unreliably: the same request may return rows, nothing, or "Filter
# upstream_flank NOT FOUND", depending on which worker takes it.
LINKED = re.compile(r'name ?= ?"(peptide|cdna|coding|[35]utr|gene_exon|gene_exon_intron|transcript_exon_intron|\w*flank)"|</Dataset>\s*<Dataset')


def post(base, xml, timeout=600):
    data = urllib.parse.urlencode({"query": xml}).encode()
    req = urllib.request.Request(base + "/biomart/martservice", data=data, headers={"User-Agent": "bioc-biomart-conformance"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def cases(groups):
    for f in sorted((HERE / "cases").glob("*.jsonl")):
        if groups and not any(f.stem.startswith(g) for g in groups):
            continue
        if not groups and f.stem == "grch37":
            continue  # another assembly: only when asked for
        for line in f.read_text().splitlines():
            c = json.loads(line)
            yield f.stem, c, HERE / "expected" / f.stem / (c["id"] + ".txt.gz")


BIG = 4 << 20  # larger reference responses are kept as a digest, not in full


def digest(body):
    return {"bytes": len(body), "lines": body.count(b"\n"), "sha256": hashlib.sha256(body).hexdigest(),
            "sorted_sha256": hashlib.sha256(b"\n".join(norm(body))).hexdigest()}


def norm(body):
    """Row order is undefined, and so is the order of ';'-merged values in a cell."""
    return sorted(b"\t".join(b";".join(sorted(cell.split(b";"))) for cell in line.split(b"\t")) for line in body.split(b"\n"))


def record(groups):
    for group, c, path in cases(groups):
        if path.exists() or path.with_suffix("").with_suffix(".digest.json").exists():
            continue
        if c.get("bytes", 0) > 30e6:
            continue  # whole-genome dumps this size take the archive many minutes, if they finish at all
        path.parent.mkdir(parents=True, exist_ok=True)
        hint = f" ~{c['bytes'] / 1e6:.1f}MB" if c.get("bytes") else ""
        print(f"-> {c['id']}{hint}", flush=True)  # before the request: a slow case is not a hang
        for attempt in range(8):
            try:
                body = post(REFERENCES.get(group, REFERENCE), c["xml"], timeout=300)
                if LINKED.search(c["xml"]) and attempt < 7 and (b"_flank NOT FOUND" in body[:200] or body.count(b"\n") <= 1):
                    time.sleep(3)  # ask again until a worker answers with rows
                    continue
                break
            except TimeoutError as e:
                print(f"  timeout {c['id']}", flush=True)
                attempt = 99
                break
            except Exception as e:  # the archive throws intermittent 5xx, and 429 when pushed
                if "timed out" in str(e):
                    print(f"  timeout {c['id']}", flush=True)
                    attempt = 99
                    break
                print(f"  retry {c['id']}: {e}", flush=True)
                time.sleep(180 if "429" in str(e) else 10 * (attempt + 1))
        else:
            continue
        if attempt == 99:
            continue
        if len(body) > BIG:
            path.with_suffix("").with_suffix(".digest.json").write_text(json.dumps(digest(body)))
        else:
            with gzip.GzipFile(path, "wb", mtime=0) as f:
                f.write(body)
        print(f"{c['id']}\t{len(body)}", flush=True)
        time.sleep(2.0)  # one request at a time, gently: the archive rate-limits


def check(base, groups):
    tally, fails = {}, []
    for group, c, path in cases(groups):
        dpath = path.with_suffix("").with_suffix(".digest.json")
        if not path.exists() and not dpath.exists():
            continue
        t = time.time()
        try:
            got = post(base, c["xml"])
        except Exception as e:
            got = f"HTTP failure: {e}".encode()
        dt = time.time() - t
        if dpath.exists():
            want, d = b"", json.loads(dpath.read_text())
            g = digest(got)
            res = "pass" if g["sha256"] == d["sha256"] else "order" if g["sorted_sha256"] == d["sorted_sha256"] else "FAIL"
            if res == "FAIL":
                fails.append({"id": c["id"], "note": c.get("note"), "want_lines": d["lines"], "got_lines": g["lines"], "missing": [], "extra": [got[:200].decode("utf8", "replace")], "xml": c["xml"]})
        elif got == (want := gzip.open(path).read()):
            res = "pass"
        elif norm(got) == norm(want):
            res = "order"
        elif LINKED.search(c["xml"]) and (want.count(b"\n") <= 1 or b"_flank NOT FOUND" in want[:200]) and got.count(b"\n") > 1:
            res = "unverified"  # the archive answered this linked query with no rows, even after retries
        elif "[known-deviation]" in c.get("note", ""):
            res = "deviation"  # documented in README: we differ on purpose
        else:
            res = "FAIL"
            want = gzip.open(path).read()
            w, g = set(want.split(b"\n")), set(got.split(b"\n"))
            fails.append({"id": c["id"], "note": c.get("note"), "want_lines": len(want.split(b"\n")), "got_lines": len(got.split(b"\n")),
                          "missing": [l.decode("utf8", "replace")[:300] for l in sorted(w - g)[:3]],
                          "extra": [l.decode("utf8", "replace")[:300] for l in sorted(g - w)[:3]], "xml": c["xml"]})
        tally.setdefault(group, {"pass": 0, "order": 0, "unverified": 0, "deviation": 0, "FAIL": 0, "secs": 0.0})
        tally[group][res] += 1
        tally[group]["secs"] += dt
    tot = {"pass": 0, "order": 0, "unverified": 0, "deviation": 0, "FAIL": 0}
    for g, t in sorted(tally.items()):
        print(f"{g:28s} pass={t['pass']:4d} order={t['order']:4d} unverified={t['unverified']:3d} deviation={t['deviation']:2d} FAIL={t['FAIL']:4d}  {t['secs']:.1f}s")
        for k in tot:
            tot[k] += t[k]
    print(f"{'TOTAL':28s} pass={tot['pass']:4d} order={tot['order']:4d} unverified={tot['unverified']:3d} deviation={tot['deviation']:2d} FAIL={tot['FAIL']:4d}")
    (HERE / "failures.json").write_text(json.dumps(fails, indent=1))
    if not tally:
        sys.exit("nothing was compared: check the group names and expected/")
    return 1 if tot["FAIL"] else 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "record":
        record(sys.argv[2:])
    elif len(sys.argv) > 2 and sys.argv[1] == "check":
        sys.exit(check(sys.argv[2].rstrip("/"), sys.argv[3:]))
    else:
        sys.exit(__doc__)
