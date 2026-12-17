#!/usr/bin/env python3
"""Generate conformance cases (BioMart XML queries) from the recorded dataset
configurations: every attribute collection, every filter, sequences, errors.

    STARROCKS_DSN-style env is not needed; sample values come from `mysql`:
    MYSQL_PWD=... python3 conformance/gen.py [species ...]

Writes conformance/cases/<group>.jsonl ({"id", "xml", "note"} per line).
"""
import gzip, hashlib, json, os, subprocess, sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SPECIES = sys.argv[1:] or "hsapiens mmusculus rnorvegicus drerio dmelanogaster celegans scerevisiae".split()
DB = "ensembl_mart_116"


def sql(q):
    out = subprocess.run(["mysql", "-uroot", "-h127.0.0.1", "-P9030", "-N", "-B", "-e", q],
                         capture_output=True, text=True, check=True).stdout
    return [l.split("\t") for l in out.splitlines()]


def query(datasets, unique=1, header=1, count=0, extra=""):
    """datasets: [(name, [attrs], [(filter, value) | (filter, None, excluded)])]"""
    x = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName = "default" '
         f'uniqueRows="{unique}" count="{count}" datasetConfigVersion="0.6" header="{header}" '
         f'formatter="TSV" requestid="biomaRt"{extra}>')
    for name, attrs, filters in datasets:
        x += f'<Dataset name="{name}">'
        x += "".join(f'<Attribute name = "{a}"/>' for a in attrs)
        for f in filters:
            if len(f) == 3:
                x += f'<Filter name = "{f[0]}" excluded = "{f[2]}" />'
            else:
                v = f[1].replace("&", "&amp;").replace('"', "'").replace("<", "&lt;")
                x += f'<Filter name = "{f[0]}" value = "{v}" />'
        x += "</Dataset>"
    return x + "</Query>"


class Group:
    def __init__(self, name):
        self.name, self.cases, self.seen = name, [], set()

    def add(self, xml, note):
        if xml in self.seen:
            return
        self.seen.add(xml)
        # ids come from the query text, so regenerating never orphans recorded responses
        self.cases.append({"id": f"{self.name}-{hashlib.sha1(xml.encode()).hexdigest()[:6]}",
                           "note": note, "xml": xml})

    def write(self):
        p = ROOT / "conformance" / "cases" / f"{self.name}.jsonl"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("".join(json.dumps(c) + "\n" for c in self.cases))
        print(f"{self.name}: {len(self.cases)} cases")


def hidden(e):
    return e.get("hidden") == "true"


def leaves(root, page_tag, leaf_tag):
    """yield (page, collection, leaf) for non-hidden leaves"""
    for page in root.findall(page_tag):
        if hidden(page):
            continue
        for g in page:
            if hidden(g):
                continue
            for c in g:
                if hidden(c):
                    continue
                for l in c.findall(leaf_tag):
                    if not hidden(l):
                        yield page, c, l


def chunks(xs, n):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]


def species_cases(sp):
    ds = f"{sp}_gene_ensembl"
    root = ET.fromstring(gzip.open(ROOT / "meta" / "116" / f"configuration.{ds}.xml.gz").read())
    loaded = {r[0] for r in sql(f"select table_name from information_schema.tables where table_schema='{DB}' and table_name like '{sp}\\_%'")}
    mains = [m.text for m in root.findall("MainTable")]
    keys = [k.text for k in root.findall("Key")]
    gm, tm = mains[0], mains[1]

    # Sample genes: evenly spaced protein-coding genes plus a few others, by stable id.
    pc = [r[0] for r in sql(f"select stable_id_1023 from {DB}.{gm} where biotype_1020='protein_coding' order by 1")]
    other = [r[0] for r in sql(f"select stable_id_1023 from {DB}.{gm} where biotype_1020<>'protein_coding' order by 1")]
    genes = pc[::max(1, len(pc) // 12)][:12] + other[::max(1, len(other) // 4)][:4]
    gl = ",".join(genes)
    inl = ",".join(f"'{g}'" for g in genes)
    transcripts = [r[0] for r in sql(f"select stable_id_1066 from {DB}.{tm} where stable_id_1023 in ({inl}) order by 1")][:40]
    chrom = sql(f"select name_1059 from {DB}.{gm} group by 1 having count(*) between 20 and 3000 order by count(*), 1 limit 1")[0][0]

    def available(e):
        t = e.get("tableConstraint")
        return bool(e.get("field")) and (t == "main" or t in loaded)

    # --- attributes: every collection, against the sample genes ---
    g = Group(f"attrs-{sp}")
    by_coll, order, seqtypes, maxsel = {}, [], [], {}
    for page, coll, a in leaves(root, "AttributePage", "AttributeDescription"):
        if a.get("pointerDataset"):
            if a.get("pointerAttribute") and a.get("pointerDataset").endswith("_genomic_sequence"):
                seqtypes.append(a.get("internalName"))
            continue
        if not available(a):
            continue
        k = (page.get("internalName"), coll.get("internalName"))
        if k not in by_coll:
            by_coll[k] = []
            order.append(k)
            maxsel[k] = int(coll.get("maxSelect") or 0)
        by_coll[k].append(a.get("internalName"))
    nh = 0
    for k in order:
        if k[0] == "homologs":
            nh += 1
            if sp != "hsapiens" and nh % 6:  # every homolog species for human, a sample elsewhere
                continue
        for part in chunks(by_coll[k], maxsel[k] or 8):  # collections cap how many attributes may be selected
            attrs = part if "ensembl_gene_id" in part else ["ensembl_gene_id"] + part
            g.add(query([(ds, attrs, [("ensembl_gene_id", gl)])]), f"{k[0]}/{k[1]}")
    g.write()

    # --- filters ---
    g = Group(f"filters-{sp}")
    attr_names = {a.get("internalName") for _, _, a in leaves(root, "AttributePage", "AttributeDescription") if not a.get("pointerDataset") and available(a)}
    flts = []
    for page, coll, f in leaves(root, "FilterPage", "FilterDescription"):
        flts.append(f)
        flts += [o for o in f.findall("Option") if not hidden(o) and o.get("field") and o.get("tableConstraint")]
    nb = 0
    for f in flts:
        name = f.get("internalName")
        if f.get("pointerDataset") or f.get("filterList") or not available(f):
            continue
        show = ["ensembl_gene_id"] + ([name] if name in attr_names and name != "ensembl_gene_id" else [])
        if f.get("type") in ("boolean", "boolean_num"):
            nb += 1
            if sp != "hsapiens" and name.startswith("with_") and "homolog" in name and nb % 10:
                continue  # ~200 identical homolog flags per species: all for human, a sample elsewhere
            g.add(query([(ds, ["ensembl_gene_id"], [(name, None, 0)])], count=1, header=0), f"count {name} only")
            if nb % 8 == 0:
                g.add(query([(ds, ["ensembl_gene_id"], [(name, None, 1)])], count=1, header=0), f"count {name} excluded")
                g.add(query([(ds, ["ensembl_gene_id", "external_gene_name"], [("chromosome_name", chrom), (name, None, 0)])]), f"rows {name} only on {chrom}")
                g.add(query([(ds, ["ensembl_gene_id", "external_gene_name"], [("chromosome_name", chrom), (name, None, 1)])]), f"rows {name} excluded on {chrom}")
            continue
        t = f.get("tableConstraint")
        if t == "main":
            t = mains[[k.lower() for k in keys].index(f.get("key").lower())]
        col = f.get("field")
        vals = [r[0] for r in sql(f"select v from (select distinct `{col}` v from {DB}.`{t}` where `{col}` is not null) x order by crc32(cast(v as varchar)), v limit 3")]
        vals = [v for v in vals if "," not in v and v != ""]
        if not vals:
            continue
        q = f.get("qualifier") or "="
        if q in ("=", "in"):
            g.add(query([(ds, show, [(name, ",".join(vals))])]), f"filter {name} in 3 values")
            g.add(query([(ds, show, [(name, vals[0].swapcase())])]), f"filter {name} case-insensitive single value")
        else:
            g.add(query([(ds, show, [("chromosome_name", chrom), (name, vals[0])])]), f"filter {name} {q} on {chrom}")
    r = sql(f"select name_1059, min(seq_region_start_1020), max(seq_region_end_1020) from {DB}.{gm} where stable_id_1023 in ({inl}) group by 1 order by 1 limit 2")
    regions = ",".join(f"{c}:{s}:{e}" for c, s, e in r)
    g.add(query([(ds, ["ensembl_gene_id", "chromosome_name", "start_position", "end_position", "strand"], [("chromosomal_region", regions)])]), "chromosomal_region chr:start:end")
    g.add(query([(ds, ["ensembl_gene_id", "strand"], [("chromosomal_region", f"{r[0][0]}:{r[0][1]}:{r[0][2]}:-1")])]), "chromosomal_region with strand")
    g.add(query([(ds, ["ensembl_gene_id", "start_position"], [("chromosome_name", r[0][0]), ("start", r[0][1]), ("end", r[0][2])])]), "chromosome + start + end")
    g.write()

    # --- mixed granularity, the way people actually use getBM ---
    g = Group(f"mixed-{sp}")
    tl = ",".join(transcripts[:15])
    combos = [
        ["ensembl_gene_id", "external_gene_name", "description", "gene_biotype", "chromosome_name", "start_position", "end_position", "strand"],
        ["ensembl_gene_id", "ensembl_transcript_id", "transcript_biotype", "transcript_length", "transcript_is_canonical"],
        ["ensembl_gene_id", "ensembl_transcript_id", "ensembl_peptide_id", "ensembl_exon_id", "exon_chrom_start", "exon_chrom_end", "rank"],
        ["ensembl_gene_id", "go_id", "name_1006", "namespace_1003", "go_linkage_type"],
        ["ensembl_gene_id", "entrezgene_id", "external_gene_name", "uniprotswissprot"],
        ["ensembl_gene_id", "ensembl_transcript_id", "go_id", "entrezgene_id"],
        ["ensembl_transcript_id", "5_utr_start", "5_utr_end", "3_utr_start", "3_utr_end", "cds_length"],
        ["ensembl_gene_id", "interpro", "interpro_description", "pfam"],
        ["ensembl_gene_id", "percentage_gene_gc_content", "transcript_count", "version", "ensembl_gene_id_version"],
        ["ensembl_gene_id", "refseq_mrna", "refseq_peptide"],
        ["external_gene_name", "gene_biotype"],
    ]
    for c in combos:
        c = [a for a in c if a in attr_names]
        if len(c) < 2:
            continue
        for u in (1, 0):
            g.add(query([(ds, c, [("ensembl_gene_id", gl)])], unique=u), f"genes, unique={u}")
        if "ensembl_transcript_id" in c:
            g.add(query([(ds, c, [("ensembl_transcript_id", tl)])]), "by transcript")
    g.add(query([(ds, ["ensembl_gene_id", "external_gene_name", "gene_biotype"], [("chromosome_name", chrom)])], header=0), f"whole chromosome {chrom}, no header")
    g.add(query([(ds, ["ensembl_gene_id", "external_gene_name"], [("chromosome_name", chrom)])], count=1), "count on chromosome")
    g.add(query([(ds, ["ensembl_gene_id"], [("ensembl_gene_id", gl)])], extra=' completionStamp="1"'), "completion stamp")
    g.add(query([(ds, ["ensembl_gene_id"], [("ensembl_gene_id", gl + ",NOT_A_GENE,")])]), "unknown and empty ids in list")
    g.add(query([(ds, ["ensembl_gene_id", "external_gene_name"], [("ensembl_gene_id", gl), ("biotype", "protein_coding")])]), "two filters")
    g.add(query([(ds, ["ensembl_gene_id", "external_gene_name"], [("ensembl_gene_id", gl)])], extra=' limitSize="5"'), "limitSize [known-deviation]")
    g.write()

    # --- sequences ---
    g = Group(f"seq-{sp}")
    g6, t8 = ",".join(genes[:6] + genes[12:14]), ",".join(transcripts[:8])
    for st in seqtypes:
        gene_level = st.startswith("gene_") or st == "coding_gene_flank"
        flank = "flank" in st
        fl = [("upstream_flank", "50")] if flank else []
        if gene_level:
            g.add(query([(ds, [st, "ensembl_gene_id"], [("ensembl_gene_id", g6)] + fl)]), f"{st} by gene")
        else:
            g.add(query([(ds, [st, "ensembl_transcript_id"], [("ensembl_transcript_id", t8)] + fl)]), f"{st} by transcript")
            g.add(query([(ds, [st, "ensembl_gene_id", "ensembl_transcript_id"], [("ensembl_gene_id", g6)] + fl)]), f"{st} by gene, two ids")
        if not flank:
            g.add(query([(ds, [st, "ensembl_gene_id", "external_gene_name"], [("ensembl_gene_id", g6), ("upstream_flank", "30")])]), f"{st} + upstream 30")
            g.add(query([(ds, [st, "ensembl_gene_id"], [("ensembl_gene_id", g6), ("downstream_flank", "30")])]), f"{st} + downstream 30")
        else:
            g.add(query([(ds, [st, "ensembl_gene_id"], [("ensembl_gene_id", g6), ("downstream_flank", "40")])]), f"{st} downstream 40")
    g.add(query([(ds, ["gene_exon", "ensembl_exon_id", "ensembl_transcript_id"], [("ensembl_gene_id", g6)])]), "gene_exon with exon and transcript ids")
    g.add(query([(ds, ["gene_exon_intron", "ensembl_gene_id", "ensembl_transcript_id"], [("ensembl_gene_id", g6)])]), "gene sequence with transcript ids")
    g.add(query([(ds, ["peptide", "ensembl_peptide_id"], [("ensembl_gene_id", g6)])]), "peptide by gene, peptide id")
    g.write()
    return ds, genes


def main():
    info = {sp: species_cases(sp) for sp in SPECIES}
    g = Group("errors")
    ds = "hsapiens_gene_ensembl"
    g.add(query([(ds, ["nope"], [])]), "unknown attribute")
    g.add(query([(ds, ["ensembl_gene_id"], [("nope", "1")])]), "unknown filter")
    g.add(query([("nope_gene_ensembl", ["ensembl_gene_id"], [])]), "unknown dataset")
    g.add(query([(ds, ["ensembl_gene_id"], [("with_hgnc", "x")])], count=2), "invalid count")
    g.add(query([(ds, ["ensembl_gene_id"], [("chromosome_name", "MT")])], header=2), "invalid header")
    g.add(query([(ds, ["ensembl_gene_id"], [("chromosome_name", "NOT_A_CHROMOSOME")])]), "no rows, header only")
    g.add(query([(ds, ["ensembl_gene_id"], [("chromosome_name", "NOT_A_CHROMOSOME")])], header=0), "no rows, no header")
    g.add(query([(ds, ["ensembl_gene_id", "hgnc_symbol", "ensembl_exon_id"], [("chromosome_name", "MT")])]), "attributes from two pages")
    g.add(query([(ds, ["ensembl_gene_id", "hgnc_symbol", "entrezgene_id", "uniprotswissprot", "refseq_mrna"], [("chromosome_name", "MT")])]), "too many xrefs")
    g.add(query([(ds, ["ensembl_gene_id"], [("chromosome_name", "MT"), ("start", "abc")])]), "non-numeric start")
    g.add(query([(ds, [], [("chromosome_name", "MT")])]), "no attributes")
    g.add(query([(ds, ["ensembl_gene_id"], [("hgnc_symbol", "O'Neil")])]), "quote in value")
    g.write()
    if "hsapiens" in info and "mmusculus" in info:
        g = Group("lds")
        h, m = "hsapiens_gene_ensembl", "mmusculus_gene_ensembl"
        gl = ",".join(info["hsapiens"][1])
        g.add(query([(h, ["ensembl_gene_id", "hgnc_symbol"], [("chromosome_name", "MT")]), (m, ["ensembl_gene_id", "mgi_symbol"], [])]), "human MT genes to mouse [ref-unreliable]")
        g.add(query([(h, ["ensembl_gene_id", "hgnc_symbol"], [("ensembl_gene_id", gl)]), (m, ["ensembl_gene_id", "mgi_symbol"], [])]), "sample human genes to mouse [ref-unreliable]")
        g.add(query([(h, ["hgnc_symbol"], [("hgnc_symbol", "TP53,BRCA1,MYC")]), (m, ["mgi_symbol"], [])]), "classic symbol conversion [ref-unreliable]")
        g.add(query([(m, ["mgi_symbol"], [("mgi_symbol", "Trp53,Brca1,Myc")]), (h, ["hgnc_symbol"], [])]), "mouse symbols to human [ref-unreliable]")
        g.write()


if __name__ == "__main__":
    main()
