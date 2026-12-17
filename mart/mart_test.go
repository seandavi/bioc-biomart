package mart

import (
	"database/sql"
	"testing"
)

func TestTranslate(t *testing.T) {
	for _, c := range []struct {
		seq   string
		table int
		want  string
	}{
		{"ATGGCCTGA", 1, "MA*"},
		{"ATGTGA", 2, "MW"},     // vertebrate mitochondrial: TGA is Trp
		{"ATGGC", 1, "MA"},      // two overhanging bases still decide Ala
		{"ATGNNNAAR", 1, "MXK"}, // ambiguity: unknown codon, resolvable codon
		{"atggcc", 0, "MA"},     // unknown table falls back to the standard code
		{"ATGGAYTAA", 1, "MD*"}, // GAY is Asp either way
		{"ATGRAYTAA", 1, "MB*"}, // Asp or Asn
	} {
		if got := translate(c.seq, c.table); got != c.want {
			t.Errorf("translate(%q, %d) = %q, want %q", c.seq, c.table, got, c.want)
		}
	}
}

func TestRevcompAndEdits(t *testing.T) {
	if got := revcomp("AACGTN"); got != "NACGTT" {
		t.Errorf("revcomp = %q", got)
	}
	if got := applyEdits("MAC*K", "4,4,U"); got != "MACUK" { // selenocysteine edit
		t.Errorf("applyEdits = %q", got)
	}
}

func TestFlank(t *testing.T) {
	r := &seqRun{up: 10}
	fwd := &loc{start: 100, end: 200, strand: 1}
	r.flank(fwd, 1, "")
	if fwd.start != 90 || fwd.end != 99 {
		t.Errorf("forward upstream flank = %d..%d", fwd.start, fwd.end)
	}
	rev := &loc{start: 100, end: 200, strand: -1}
	r.flank(rev, 1, "")
	if rev.start != 201 || rev.end != 210 {
		t.Errorf("reverse upstream flank = %d..%d", rev.start, rev.end)
	}
	r.down = 5
	if err := r.flank(&loc{start: 1, end: 2, strand: 1}, 1, ""); err == nil {
		t.Error("both flanks on a flank-only sequence should be an error")
	}
	edge := &loc{start: 5, end: 50, strand: 1}
	r.flank(edge, 0, "")
	if edge.start != 1 || edge.end != 55 {
		t.Errorf("flank past the chromosome start = %d..%d", edge.start, edge.end)
	}
}

func TestMergeRows(t *testing.T) {
	ns := func(vs ...string) []sql.NullString {
		out := make([]sql.NullString, len(vs))
		for i, v := range vs {
			out[i] = sql.NullString{String: v, Valid: v != ""}
		}
		return out
	}
	rows := [][]sql.NullString{ns("k", "G1", "T1", ""), ns("k", "G1", "T2", ""), ns("k", "G1", "T1", "")}
	got := mergeRows(rows, 1, 3)
	if len(got) != 2 || got[0] != "G1" || got[1] != "T1;T2" {
		t.Errorf("mergeRows = %q", got)
	}
}

func TestDNAGet(t *testing.T) {
	d := &dna{ds: &Dataset{ChunkSize: 10}, cache: map[string]string{
		chunkKey("1", 1): "AAAAAAAAAA", chunkKey("1", 11): "CCCCCCCCCC", chunkKey("1", 21): "GGGG", // chromosome ends at 24
	}}
	for _, c := range []struct {
		start, end int64
		want       string
	}{
		{9, 12, "AACC"},
		{1, 10, "AAAAAAAAAA"},
		{19, 30, "CCGGGG"}, // truncated at the chromosome end
		{40, 43, "NNNN"},   // nothing there at all
	} {
		if got := d.get(loc{chr: "1", start: c.start, end: c.end}); got != c.want {
			t.Errorf("get(%d,%d) = %q, want %q", c.start, c.end, got, c.want)
		}
	}
}

func TestValidatePages(t *testing.T) {
	d := &Dataset{Pages: []attrPage{
		{Name: "feature_page", Names: map[string]bool{"gene": true, "xref1": true, "xref2": true},
			Groups: []attrGroup{{Colls: []attrColl{{Display: "External References", MaxSelect: 1, Names: []string{"xref1", "xref2"}}}}}},
		{Name: "structure", Names: map[string]bool{"gene": true, "exon": true}},
	}}
	if err := d.validate([]string{"gene", "exon"}); err != nil {
		t.Errorf("one page should pass: %v", err)
	}
	if err := d.validate([]string{"xref1", "exon"}); err == nil {
		t.Error("attributes from two pages should fail")
	}
	if err := d.validate([]string{"xref1", "xref2"}); err == nil || err.Error() != "Too many attributes selected for External References" {
		t.Errorf("maxSelect: %v", err)
	}
}
