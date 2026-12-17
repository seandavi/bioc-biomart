package mart

import (
	"bufio"
	"database/sql"
	"fmt"
	"regexp"
	"sort"
	"strconv"
	"strings"
)

// Sequence retrieval, following BioMart's GenomicSequence dataset: the gene
// dataset exports coordinate rows (one Exportable per sequence type), rows are
// grouped by their "pkey", and each group is stitched from 100kb dna chunks.

type loc struct {
	chr        string
	start, end int64
	strand     int64
	phase      int64
}

func (l *loc) ok() bool { return l != nil && l.start != 0 && l.end != 0 }

type seqRun struct {
	name      string // sequence type: cdna, peptide, gene_flank...
	idx       map[string]int
	up, down  int64
	codingSet map[string]bool // BioMart's exon_idHash: "inside the CDS" flags
}

// group is one output sequence: where to read it and how to finish it.
type group struct {
	segs      []loc
	unavail   string // non-empty: emit this text instead of a sequence
	translate bool
	codon     int
	edits     string
	rows      [][]string // distinct tuples of the user's other attributes
}

func (r *seqRun) get(row []sql.NullString, name string) (string, bool) {
	i, ok := r.idx[name]
	if !ok || !row[i].Valid {
		return "", false
	}
	return row[i].String, true
}

func (r *seqRun) num(row []sql.NullString, name string) int64 {
	v, _ := r.get(row, name)
	n, _ := strconv.ParseInt(v, 10, 64)
	return n
}

var codingName = regexp.MustCompile(`^coding|peptide`)

// location is BioMart's _getLocationFrom: the row's exon, trimmed to its
// UTR or coding part when the link carries CDS offsets.
func (r *seqRun) location(row []sql.NullString) *loc {
	l := &loc{start: r.num(row, "start"), end: r.num(row, "end"), strand: r.num(row, "strand"), phase: r.num(row, "phase")}
	l.chr, _ = r.get(row, "chr")
	if _, ok := r.idx["strand"]; !ok {
		l.strand = 1
	}
	if _, ok := r.idx["coding_start_offset"]; !ok {
		return l
	}
	pkey, _ := r.get(row, "pkey")
	rank, startRank, endRank := r.num(row, "exon_id"), r.num(row, "start_exon_id"), r.num(row, "end_exon_id")
	es, ee := l.start, l.end
	cso, ceo := r.num(row, "coding_start_offset"), r.num(row, "coding_end_offset")
	var ns, ne int64
	if startRank != 0 && endRank != 0 {
		sk, ek := pkey+strconv.FormatInt(startRank, 10), pkey+strconv.FormatInt(endRank, 10)
		switch r.name {
		case "5utr":
			if rank == startRank {
				if l.strand == 1 {
					ns, ne = es, es+cso-2
				} else if l.strand == -1 {
					ns, ne = ee-cso+2, ee
				}
				r.codingSet[sk] = true
			} else if !r.codingSet[sk] {
				ns, ne = es, ee
			}
		case "3utr":
			if rank == endRank {
				if l.strand == 1 {
					ns, ne = es+ceo, ee
				} else if l.strand == -1 {
					ns, ne = es, ee-ceo
				}
				r.codingSet[ek] = true
			} else if r.codingSet[ek] {
				ns, ne = es, ee
			}
		}
		if codingName.MatchString(r.name) {
			switch {
			case rank == startRank && rank == endRank:
				if l.strand == 1 {
					ns, ne = es+cso-1, es+ceo-1
				} else if l.strand == -1 {
					ns, ne = ee-ceo+1, ee-cso+1
				}
			case rank == startRank:
				if l.strand == 1 {
					ns, ne = es+cso-1, ee
				} else if l.strand == -1 {
					ns, ne = es, ee-cso+1
				}
				r.codingSet[sk] = true
			case rank == endRank:
				if l.strand == 1 {
					ns, ne = es, es+ceo-1
				} else if l.strand == -1 {
					ns, ne = ee-ceo+1, ee
				}
				r.codingSet[sk] = false
			case r.codingSet[sk]:
				ns, ne = es, ee
			}
		}
		if ns != 0 && ne != 0 && ns > ne {
			ns, ne = 0, 0
		}
	}
	l.start, l.end = ns, ne
	return l
}

// flank is BioMart's _modFlanks. shift 1: replace the location by its flank;
// shift 2: extend one end (side "up"/"down"); shift 0: extend both ends.
func (r *seqRun) flank(l *loc, shift int, side string) error {
	if !l.ok() {
		return nil
	}
	switch shift {
	case 1:
		switch {
		case r.up != 0 && r.down != 0:
			return usagef("For this sequence option choose upstream OR downstream gene flanking sequence, NOT both, as makes no sense to simply concatenate them together.\n")
		case r.up != 0:
			if l.strand < 0 {
				l.start, l.end = l.end+1, l.end+r.up
			} else {
				l.start, l.end = l.start-r.up, l.start-1
			}
		case r.down != 0:
			if l.strand < 0 {
				l.start, l.end = l.start-r.down, l.start-1
			} else {
				l.start, l.end = l.end+1, l.end+r.down
			}
		default:
			return usagef("Requests for flank sequence must be accompanied by an upstream_flank or downstream_flank request\n")
		}
	case 2:
		if side == "up" && r.up != 0 {
			if l.strand < 0 {
				l.end += r.up
			} else {
				l.start -= r.up
			}
		} else if side == "down" && r.down != 0 {
			if l.strand < 0 {
				l.start -= r.down
			} else {
				l.end += r.down
			}
		}
	default:
		if l.strand < 0 {
			l.start -= r.down
			l.end += r.up
		} else {
			l.start -= r.up
			l.end += r.down
		}
	}
	if l.start < 1 {
		l.start = 1
	}
	return nil
}

// extent grows e to cover l (BioMart's _calcSeqOverLocations).
func extent(e *loc, l *loc) *loc {
	if !l.ok() {
		return e
	}
	if e == nil {
		c := *l
		return &c
	}
	if l.start < e.start {
		e.start = l.start
	}
	if l.end > e.end {
		e.end = l.end
	}
	return e
}

// build turns the coordinate rows of one pkey group into a group to fetch.
// final marks the last group of the query: BioMart handles it on a separate
// code path with its own quirks, reproduced here.
func (r *seqRun) build(rows [][]sql.NullString, final bool) (*group, error) {
	g := &group{}
	const unavailable = "Sequence unavailable"
	switch {
	case strings.HasSuffix(r.name, "coding") || strings.HasSuffix(r.name, "cdna") || strings.HasSuffix(r.name, "peptide"):
		byRank := map[int64]*loc{}
		for _, row := range rows {
			l := r.location(row)
			if v, ok := r.get(row, "codon_table_id"); ok {
				g.codon, _ = strconv.Atoi(v)
			} else {
				g.codon = 0
			}
			// BioMart keeps only the last row's edits; "12 12 U" becomes "12,12,U".
			if v, _ := r.get(row, "seq_edits"); v != "" {
				if strings.Contains(v, ",") {
					g.edits = v
				} else if e := strings.Join(strings.Fields(v), ","); !strings.Contains(g.edits, e) {
					g.edits = strings.TrimPrefix(g.edits+";"+e, ";")
				}
			} else {
				g.edits = ""
			}
			if rank := r.num(row, "rank"); l.ok() && rank != 0 {
				byRank[rank] = l
			}
		}
		ranks := sortedRanks(byRank)
		if len(ranks) > 0 {
			r.flank(byRank[ranks[0]], 2, "up")
			r.flank(byRank[ranks[len(ranks)-1]], 2, "down")
		}
		for _, k := range ranks {
			g.segs = append(g.segs, *byRank[k])
		}
		g.translate = strings.HasSuffix(r.name, "peptide")
	case strings.HasSuffix(r.name, "exon_intron") || strings.HasSuffix(r.name, "flank"):
		var e *loc
		for _, row := range rows {
			e = extent(e, r.location(row))
		}
		if e != nil {
			shift := 0
			if strings.Contains(r.name, "flank") {
				shift = 1
			}
			if err := r.flank(e, shift, ""); err != nil {
				return nil, err
			}
			g.segs = []loc{*e}
		} else if strings.Contains(r.name, "flank") && (r.up != 0) == (r.down != 0) {
			if err := r.flank(&loc{start: 1, end: 1}, 1, ""); err != nil {
				return nil, err
			}
		}
	case strings.HasSuffix(r.name, "utr"):
		byRank := map[int64]*loc{}
		var e *loc
		for _, row := range rows {
			if l := r.location(row); l.ok() {
				byRank[r.num(row, "rank")] = l
				e = extent(e, l)
			}
		}
		ranks := sortedRanks(byRank)
		if len(ranks) == 0 {
			g.unavail = unavailable
			break
		}
		lo, hi := ranks[0], ranks[len(ranks)-1]
		f := *e
		if r.up != 0 {
			if byRank[lo].strand < 0 {
				f.start, f.end = e.end+1, e.end+r.up
			} else {
				f.start, f.end = e.start-r.up, e.start-1
				if final { // sic: BioMart's last-group path takes one base fewer
					f.start++
				}
				if f.start < 1 {
					f.start = 1
				}
			}
			byRank[lo-1] = &f
		} else if r.down != 0 {
			if byRank[lo].strand < 0 {
				f.start, f.end = e.start-r.down, e.start-1
			} else {
				f.start, f.end = e.end+1, e.end+r.down
			}
			byRank[hi+1] = &f
		}
		for _, k := range sortedRanks(byRank) {
			g.segs = append(g.segs, *byRank[k])
		}
	default: // gene_exon, transcript_exon: one location per row group
		l := r.location(rows[0])
		r.flank(l, 0, "")
		if l.ok() {
			g.segs = []loc{*l}
		}
	}
	if len(g.segs) == 0 && g.unavail == "" {
		g.unavail = unavailable
	}
	return g, nil
}

func sortedRanks(m map[int64]*loc) []int64 {
	ks := make([]int64, 0, len(m))
	for k := range m {
		ks = append(ks, k)
	}
	sort.Slice(ks, func(i, j int) bool { return ks[i] < ks[j] })
	return ks
}

var rcTable = func() (t [256]byte) {
	for i := range t {
		t[i] = byte(i)
	}
	from, to := "YABCDGHKMRSTUVyabcdghkmrstuv", "RTVGHCDMKYSAABrtvghcdmkysaab"
	for i := range from {
		t[from[i]] = to[i]
	}
	return
}()

func revcomp(s string) string {
	b := make([]byte, len(s))
	for i := 0; i < len(s); i++ {
		b[len(s)-1-i] = rcTable[s[i]]
	}
	return string(b)
}

// NCBI genetic codes 1-23, indexed by codon in tcag order.
var codonTables = []string{
	"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
	"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"", "",
	"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
	"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
	"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"", "", "", "",
	"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
	"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
	"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
}

var iupac = map[byte]string{'a': "a", 'c': "c", 'g': "g", 't': "t", 'u': "t", 'm': "ac", 'r': "ag", 'w': "at", 's': "cg",
	'y': "ct", 'k': "gt", 'v': "acg", 'h': "act", 'd': "agt", 'b': "cgt", 'x': "gatc", 'n': "gatc"}

func codonIndex(c string) int {
	n := 0
	for i := 0; i < 3; i++ {
		j := strings.IndexByte("tcag", c[i])
		if j < 0 {
			return -1
		}
		n = n*4 + j
	}
	return n
}

// aminoAcid translates one codon; ambiguous codons resolve when every
// expansion agrees (B and Z for D/N and E/Q), else X (” for a partial codon).
func aminoAcid(table, c string, partial bool) string {
	if i := codonIndex(c); i >= 0 {
		return table[i : i+1]
	}
	aas := map[byte]bool{}
	for _, x := range iupac[c[0]] {
		for _, y := range iupac[c[1]] {
			for _, z := range iupac[c[2]] {
				if i := codonIndex(string([]rune{x, y, z})); i >= 0 {
					aas[table[i]] = true
				}
			}
		}
	}
	switch {
	case len(aas) == 1:
		for a := range aas {
			return string(a)
		}
	case len(aas) == 2 && aas['D'] && aas['N']:
		return "B"
	case len(aas) == 2 && aas['E'] && aas['Q']:
		return "Z"
	}
	if partial {
		return ""
	}
	return "X"
}

func translate(seq string, codon int) string {
	if codon < 1 || codon > len(codonTables) || codonTables[codon-1] == "" {
		codon = 1
	}
	table := codonTables[codon-1]
	seq = strings.ReplaceAll(strings.ToLower(seq), "u", "t")
	strict := strings.Trim(seq, "actg") == ""
	var b strings.Builder
	for i := 0; i+2 < len(seq); i += 3 {
		c := seq[i : i+3]
		if j := codonIndex(c); j >= 0 {
			b.WriteByte(table[j])
		} else if strict || iupac[c[0]] == "" || iupac[c[1]] == "" || iupac[c[2]] == "" {
			b.WriteByte('X')
		} else {
			b.WriteString(aminoAcid(table, c, false))
		}
	}
	if len(seq)%3 == 2 { // two overhanging bases can still decide the residue
		c := seq[len(seq)-2:] + "n"
		if iupac[c[0]] != "" && iupac[c[1]] != "" {
			b.WriteString(aminoAcid(table, c, true))
		}
	}
	return b.String()
}

func applyEdits(seq, edits string) string {
	for _, e := range strings.Split(edits, ";") {
		p := strings.Split(e, ",")
		if len(p) < 3 {
			continue
		}
		start, _ := strconv.Atoi(p[0])
		end, _ := strconv.Atoi(p[1])
		if start < 1 || start-1 > len(seq) {
			continue
		}
		stop := end
		if stop > len(seq) {
			stop = len(seq)
		}
		if stop < start-1 {
			stop = start - 1
		}
		seq = seq[:start-1] + p[2] + seq[stop:]
	}
	return seq
}

// dna reads genomic sequence from the chunk table, caching chunks per batch.
type dna struct {
	s     *Server
	ds    *Dataset
	cache map[string]string
}

func chunkKey(chr string, start int64) string { return chr + "\x00" + strconv.FormatInt(start, 10) }

func (d *dna) chunkStart(pos int64) int64 {
	c := int64(d.ds.ChunkSize)
	return pos - (pos-1)%c
}

// prefetch loads every chunk the segments touch in one query.
func (d *dna) prefetch(segs []loc) error {
	need := map[string][]string{}
	for _, l := range segs {
		for cs := d.chunkStart(l.start); cs <= l.end; cs += int64(d.ds.ChunkSize) {
			if _, ok := d.cache[chunkKey(l.chr, cs)]; !ok {
				d.cache[chunkKey(l.chr, cs)] = ""
				need[l.chr] = append(need[l.chr], strconv.FormatInt(cs, 10))
			}
		}
	}
	if len(need) == 0 {
		return nil
	}
	var ors []string
	for chr, starts := range need {
		ors = append(ors, fmt.Sprintf("(chr_name = %s AND chr_start IN (%s))", quote(chr), strings.Join(starts, ",")))
	}
	sort.Strings(ors)
	rows, err := d.s.DB.Query(fmt.Sprintf("SELECT chr_name, chr_start, sequence FROM %s.%s WHERE %s", ident(d.ds.DB), ident(d.ds.DNATable), strings.Join(ors, " OR ")))
	if err != nil {
		return err
	}
	defer rows.Close()
	for rows.Next() {
		var chr, seq string
		var start int64
		if err := rows.Scan(&chr, &start, &seq); err != nil {
			return err
		}
		d.cache[chunkKey(chr, start)] = seq
	}
	return rows.Err()
}

// get returns [start,end] of chr: truncated where the chromosome ends, and
// all N when nothing is there at all (as BioMart's DNAAdaptor does).
func (d *dna) get(l loc) string {
	var b strings.Builder
	for pos := l.start; pos <= l.end; {
		cs := d.chunkStart(pos)
		chunk := d.cache[chunkKey(l.chr, cs)]
		off := pos - cs
		if off >= int64(len(chunk)) {
			break
		}
		stop := l.end - cs + 1
		if stop > int64(len(chunk)) {
			stop = int64(len(chunk))
		}
		b.WriteString(chunk[off:stop])
		pos = cs + stop
		if stop < int64(d.ds.ChunkSize) && pos <= l.end {
			break
		}
	}
	if b.Len() == 0 {
		return strings.Repeat("N", int(l.end-l.start+1))
	}
	return b.String()
}

func (d *dna) assemble(g *group) string {
	if g.unavail != "" {
		return g.unavail
	}
	var b strings.Builder
	first := true
	for _, l := range g.segs {
		s := d.get(l)
		if l.strand < 0 {
			s = revcomp(s)
		}
		if first && s != "" {
			if l.phase > 0 { // CDS starting mid-codon is padded to keep the frame
				b.WriteString(strings.Repeat("N", int(l.phase)))
			}
			first = false
		}
		b.WriteString(s)
	}
	seq := b.String()
	if g.translate {
		seq = translate(seq, g.codon)
	}
	if seq != "" && g.edits != "" {
		seq = applyEdits(seq, g.edits)
	}
	if seq == "" {
		return "Sequence unavailable"
	}
	return seq
}

// mergeRows is BioMart's attribute merge for sequences: one output row per
// group, each column holding its distinct values joined by ";". Empty and "0"
// values are skipped (Perl falsiness) and trailing empty columns are dropped.
func mergeRows(rows [][]sql.NullString, skip, n int) []string {
	if n == 0 {
		return nil
	}
	out := make([]string, n)
	seen := make([]map[string]bool, n)
	last := -1
	for _, row := range rows {
		for i := 0; i < n; i++ {
			v := row[skip+i].String
			if v == "" || v == "0" {
				continue
			}
			if seen[i] == nil {
				seen[i] = map[string]bool{}
				out[i] = v
			} else if !seen[i][v] {
				out[i] += ";" + v
			}
			seen[i][v] = true
			if i > last {
				last = i
			}
		}
	}
	if last < 0 {
		return []string{""}
	}
	return out[:last+1]
}

// runSeq answers a query that asks for a sequence type plus other attributes.
// The sequence is always the first output column.
func (s *Server) runSeq(out *bufio.Writer, p *part, sd *Dataset, seqAttr *Attr, others []*Attr, flanks map[string]int, distinct bool) error {
	linkName := seqAttr.Link
	if linkName == "" {
		linkName = seqAttr.Name
	}
	exp, imp := p.ds.Exp[linkName], sd.Imp[linkName]
	if exp == nil || imp == nil || len(exp.Names) != len(imp.Names) || !s.hasTable(sd.DB, sd.DNATable) {
		return usagef("Sequence type %s is not available on this server", seqAttr.Name)
	}
	run := &seqRun{name: seqAttr.Name, idx: map[string]int{}, up: int64(flanks["upstream_flank"]), down: int64(flanks["downstream_flank"]), codingSet: map[string]bool{}}
	resolve := func(n string) (string, error) {
		a := p.ds.Attrs[strings.ToLower(n)]
		if a == nil || a.PtrDataset != "" {
			return "", usagef("Sequence type %s is not available on this server (no attribute %s)", seqAttr.Name, n)
		}
		return p.col(a)
	}
	for i, n := range exp.Names {
		c, err := resolve(n)
		if err != nil {
			return err
		}
		p.sel = append(p.sel, c)
		run.idx[imp.Names[i]] = i
	}
	nLink := len(exp.Names)
	for _, a := range others {
		c, err := p.col(a)
		if err != nil {
			return err
		}
		p.sel = append(p.sel, c)
	}
	// Group rows by pkey; rank order matters to the CDS/UTR walk. upper()
	// approximates the marts' case-insensitive collation, which decides
	// which group comes last.
	p.orderBy = []string{"upper(" + p.sel[run.idx["pkey"]] + ")"}
	for _, n := range exp.OrderBy {
		c, err := resolve(n)
		if err != nil {
			return err
		}
		if a := p.ds.Attrs[strings.ToLower(n)]; !strings.Contains(p.mysqlType(a), "int") {
			c = "upper(" + c + ")"
		}
		p.orderBy = append(p.orderBy, c)
	}
	stmt := p.sql(false)
	rows, err := s.DB.Query(stmt)
	if err != nil {
		return fmt.Errorf("%w\nSQL: %s", err, stmt)
	}
	defer rows.Close()

	d := &dna{s: s, ds: sd, cache: map[string]string{}}
	var batch []*group
	chunks := 0
	seen := map[string]bool{}
	flush := func() error {
		var segs []loc
		for _, g := range batch {
			segs = append(segs, g.segs...)
		}
		if err := d.prefetch(segs); err != nil {
			return err
		}
		for _, g := range batch {
			seq := d.assemble(g)
			for _, r := range g.rows {
				row := append([]string{seq}, r...)
				if distinct {
					k := strings.Join(row, "\t")
					if seen[k] {
						continue
					}
					seen[k] = true
				}
				writeRow(out, row)
			}
		}
		batch, chunks, d.cache = nil, 0, map[string]string{}
		return out.Flush()
	}
	emit := func(cur [][]sql.NullString, final bool) error {
		if len(cur) == 0 {
			return nil
		}
		g, err := run.build(cur, final)
		if err != nil {
			return err
		}
		g.rows = [][]string{mergeRows(cur, nLink, len(others))}
		batch = append(batch, g)
		for _, l := range g.segs {
			chunks += int((l.end-l.start)/int64(sd.ChunkSize)) + 1
		}
		// ponytail: whole 100kb chunks are fetched; switch to SQL substr per
		// segment if chunk transfer shows up in profiles.
		if chunks >= 200 || len(batch) >= 2000 {
			return flush()
		}
		return nil
	}
	var cur [][]sql.NullString
	last := ""
	n := len(p.sel)
	for rows.Next() {
		row := make([]sql.NullString, n)
		ptrs := make([]any, n)
		for i := range row {
			ptrs[i] = &row[i]
		}
		if err := rows.Scan(ptrs...); err != nil {
			return err
		}
		pkey := row[run.idx["pkey"]].String
		if pkey == "" {
			pkey = "DUMMY"
		}
		if len(cur) > 0 && pkey != last {
			if err := emit(cur, false); err != nil {
				return err
			}
			cur = nil
		}
		cur, last = append(cur, row), pkey
	}
	if err := rows.Err(); err != nil {
		return err
	}
	if err := emit(cur, true); err != nil {
		return err
	}
	return flush()
}
