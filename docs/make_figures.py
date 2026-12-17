#!/usr/bin/env python3
"""Draw docs/architecture.svg. Stdlib only.

    python3 docs/make_figures.py

Style follows the Bioconductor TAB deck figures: violet = data, green = build
and load, blue = serving and clients, amber = external services.
"""
from html import escape
from pathlib import Path

OUT = Path(__file__).parent

BG = "#0b1522"
TEXT = "#e8eef6"
MUTED = "#a9b8ca"
BLUE = "#4aa8e8"
GREEN = "#9fd05a"
AMBER = "#f2b441"
VIOLET = "#b49cff"
SANS = "Inter, 'Helvetica Neue', Helvetica, Arial, sans-serif"
MONO = "'JetBrains Mono', Menlo, Consolas, 'DejaVu Sans Mono', monospace"
COLORS = {"muted": MUTED, "blue": BLUE, "green": GREEN, "amber": AMBER, "violet": VIOLET}
NAME = {v: k for k, v in COLORS.items()}


def text(x, y, s, size=16, color=TEXT, weight=400, anchor="start", mono=False):
    fam = MONO if mono else SANS
    return (f'<text x="{x}" y="{y}" font-family="{fam}" font-size="{size}" fill="{color}" '
            f'font-weight="{weight}" text-anchor="{anchor}" xml:space="preserve">{escape(s)}</text>\n')


def box(x, y, w, h, title, lines=(), color=BLUE, dashed=False):
    dash = ' stroke-dasharray="7 6"' if dashed else ""
    out = [f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="12" fill="{color}1f" '
           f'stroke="{color}" stroke-width="2"{dash}/>\n', text(x + 16, y + 30, title, 19, TEXT, 650)]
    for i, ln in enumerate(lines):
        out.append(text(x + 16, y + 58 + i * 22, ln, 14, MUTED, mono=True))
    return "".join(out)


def arrow(pts, color=MUTED, label=None, lpos=None, dash=None):
    d = "M" + " L".join(f"{a},{b}" for a, b in pts)
    da = f' stroke-dasharray="{dash}"' if dash else ""
    out = [f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.5"{da} '
           f'marker-end="url(#ah-{NAME[color]})"/>\n']
    if label:
        lx, ly = lpos or ((pts[0][0] + pts[-1][0]) / 2, (pts[0][1] + pts[-1][1]) / 2)
        w = len(label) * 13 * 0.62 + 14
        out.append(f'<rect x="{lx - w / 2}" y="{ly - 12}" width="{w}" height="22" rx="5" fill="{BG}"/>\n')
        out.append(text(lx, ly + 4, label, 13, MUTED, anchor="middle", mono=True))
    return "".join(out)


def band(y, h, label, color):
    return (f'<rect x="20" y="{y}" width="1360" height="{h}" rx="16" fill="none" stroke="{color}" '
            f'stroke-width="1.5" stroke-dasharray="4 6" opacity="0.7"/>\n'
            + text(36, y - 9, label.upper(), 13, color, 700, mono=True))


def svg(w, h, body, title):
    marks = "".join(
        f'<marker id="ah-{n}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
        f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{c}"/></marker>'
        for n, c in COLORS.items())
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
            f'role="img" aria-label="{escape(title)}">\n<title>{escape(title)}</title>\n'
            f'<defs>{marks}</defs>\n<rect width="{w}" height="{h}" rx="18" fill="{BG}"/>\n'
            + "".join(body) + "</svg>\n")


def architecture():
    b = [text(40, 52, "bioc-biomart: how a biomaRt query is answered", 26, TEXT, 700)]

    # Serving: one request, left to right.
    b.append(band(100, 290, "serving (every query)", BLUE))
    b.append(box(40, 130, 200, 120, "biomaRt (R)", ["useMart(host=)", "getBM, getLDS,", "getSequence"], BLUE))
    b.append(box(290, 130, 220, 120, "Cloudflare + Traefik", ["HTTPS, routing"], AMBER))
    b.append(box(560, 120, 420, 250, "biomart server (Go)", [
        "BioMart 0.7 martservice",
        "metadata: recorded archive",
        "  responses, embedded (meta/116)",
        "queries: DatasetConfig XML ->",
        "  one SQL statement (TableSet port)",
        "sequences: stitched from",
        "  100 kb chunks",
    ], BLUE))
    b.append(box(1040, 120, 280, 135, "StarRocks", ["ensembl_mart_116", "sequence_mart_116", "read-only account"], VIOLET))
    b.append(box(1040, 272, 280, 100, "MySQL (alternative)", ["Ensembl's own mart DBs;", "untested"], VIOLET, dashed=True))
    b.append(arrow([(240, 190), (288, 190)], BLUE))
    b.append(arrow([(510, 190), (558, 190)], BLUE))
    b.append(arrow([(980, 190), (1038, 190)], BLUE, "SQL", (1009, 172)))
    b.append(arrow([(980, 325), (1038, 325)], VIOLET, dash="7 6"))
    b.append(text(1009, 352, "same", 12, MUTED, anchor="middle", mono=True))
    b.append(text(1009, 366, "SQL", 12, MUTED, anchor="middle", mono=True))

    # Load: once per deployment.
    b.append(band(440, 140, "load (once; the data is frozen)", GREEN))
    b.append(box(40, 460, 420, 100, "Ensembl FTP, release 116", ["MySQL dumps of the gene and", "sequence marts"], AMBER))
    b.append(box(560, 460, 420, 100, "bmload (Go)", ["table for table, same columns;", "floats kept as dumped text"], GREEN))
    b.append(arrow([(460, 510), (558, 510)], GREEN))
    b.append(arrow([(980, 510), (1345, 510), (1345, 200), (1322, 200)], GREEN))

    # Conformance: offline check of the server against the archive.
    b.append(band(630, 140, "conformance (offline)", AMBER))
    b.append(box(40, 650, 420, 100, "Ensembl 116 archive", ["jun2026.archive.ensembl.org", "(the reference answers)"], AMBER))
    b.append(box(560, 650, 420, 100, "conformance/run.py", ["~4,400 cases: every attribute and", "filter, plus real package queries"], GREEN))
    b.append(arrow([(558, 700), (462, 700)], AMBER, "record", (510, 682)))
    b.append(arrow([(980, 700), (1010, 700), (1010, 400), (900, 400), (900, 373)], AMBER, "check", (1010, 605), dash="2 6"))

    # Legend.
    y = 812
    b.append(text(40, y, "Legend", 15, TEXT, 700))
    items = [(BLUE, None, "query traffic"), (GREEN, None, "data load"), (AMBER, "2 6", "conformance check"),
             (VIOLET, "7 6", "alternative backend (untested)")]
    x = 130
    for color, dash, label in items:
        b.append(arrow([(x, y - 5), (x + 46, y - 5)], color, dash=dash))
        b.append(text(x + 56, y, label, 14, MUTED))
        x += 70 + len(label) * 8.2 + 30
    b.append(text(40, y + 28, "Box colors: blue = serving and clients, violet = data, green = build and load, "
                  "amber = external services. Dashed box = not part of the deployment.", 13, MUTED))
    return svg(1400, 860, b, "bioc-biomart architecture")


if __name__ == "__main__":
    (OUT / "architecture.svg").write_text(architecture())
