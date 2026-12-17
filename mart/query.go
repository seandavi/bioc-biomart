package mart

import (
	"bufio"
	"database/sql"
	"encoding/xml"
	"fmt"
	"io"
	"regexp"
	"sort"
	"strconv"
	"strings"
)

// usageErr is reported to the client the way BioMart reports bad queries.
type usageErr string

func (e usageErr) Error() string { return string(e) }

func usagef(f string, a ...any) error { return usageErr(fmt.Sprintf(f, a...)) }

type qName struct {
	Name string `xml:"name,attr"`
}

type qFilter struct {
	Name     string  `xml:"name,attr"`
	Value    *string `xml:"value,attr"`
	Excluded *string `xml:"excluded,attr"`
}

type qDataset struct {
	Name    string    `xml:"name,attr"`
	Attrs   []qName   `xml:"Attribute"`
	Filters []qFilter `xml:"Filter"`
	Bool    []qFilter `xml:"BooleanFilter"`
	Value   []qFilter `xml:"ValueFilter"`
}

type Query struct {
	Header          string     `xml:"header,attr"`
	Unique          string     `xml:"uniqueRows,attr"`
	Count           string     `xml:"count,attr"`
	LimitStart      string     `xml:"limitStart,attr"`
	LimitSize       string     `xml:"limitSize,attr"`
	CompletionStamp string     `xml:"completionStamp,attr"`
	Formatter       string     `xml:"formatter,attr"`
	Datasets        []qDataset `xml:"Dataset"`
}

// part is the SQL being assembled for one dataset of a query.
type part struct {
	s       *Server
	ds      *Dataset
	sel     []string
	joins   map[string]string // dm table -> join key
	order   []string          // dm tables in first-use order
	mainIdx int
	where   []string
	orderBy []string
}

func (s *Server) newPart(ds *Dataset) *part {
	return &part{s: s, ds: ds, joins: map[string]string{}}
}

func ident(s string) string { return "`" + strings.ReplaceAll(s, "`", "") + "`" }

func quote(s string) string {
	return "'" + strings.NewReplacer(`\`, `\\`, `'`, `''`).Replace(s) + "'"
}

// col registers the table a column lives in and returns its SQL expression.
// The deepest key in use decides which main table the query runs against.
func (p *part) col(a *Attr) (string, error) {
	if a == nil || a.Field == "" || a.Table == "" {
		return "", usagef("Attribute %s has no column on this server", a.Name)
	}
	if i := p.ds.keyIndex(a.Key); i > p.mainIdx {
		p.mainIdx = i
	}
	if a.Table == "main" {
		return "main." + ident(a.Field), nil
	}
	if !p.s.hasTable(p.ds.DB, a.Table) {
		return "", usagef("%s is not available on this server (table %s is not loaded)", a.Name, a.Table)
	}
	if _, ok := p.joins[a.Table]; !ok {
		p.order = append(p.order, a.Table)
	}
	p.joins[a.Table] = a.Key
	return ident(a.Table) + "." + ident(a.Field), nil
}

func (p *part) mysqlType(a *Attr) string {
	t := a.Table
	if t == "main" {
		t = p.ds.Mains[p.ds.keyIndex(a.Key)]
	}
	return p.s.cols[p.ds.DB+"."+t][strings.ToLower(a.Field)]
}

// cmp renders "col op value" with MySQL's semantics: string comparison is
// case-insensitive (the marts are latin1_swedish_ci), numbers compare as numbers.
func (p *part) cmp(a *Attr, op string, vals []string) (string, error) {
	c, err := p.col(a)
	if err != nil {
		return "", err
	}
	lit := quote
	switch t := p.mysqlType(a); {
	case strings.Contains(t, "int"):
		lit = func(v string) string {
			if _, err := strconv.ParseFloat(v, 64); err == nil {
				return v
			}
			return quote(v)
		}
	case t == "float" || t == "double" || t == "decimal":
		c = "CAST(" + c + " AS DOUBLE)"
		lit = func(v string) string {
			if _, err := strconv.ParseFloat(v, 64); err == nil {
				return v
			}
			return quote(v)
		}
	default:
		c = "lower(" + c + ")"
		lit = func(v string) string { return quote(strings.ToLower(v)) }
	}
	if op == "" {
		op = "="
	}
	switch strings.ToLower(op) {
	case "=", "!=", "<", ">", "<=", ">=", "like":
	case "in":
		op = "="
	default:
		return "", usagef("Filter %s has unsupported qualifier %s", a.Name, op)
	}
	if op == "=" {
		if len(vals) == 1 {
			return c + " = " + lit(vals[0]), nil
		}
		var in []string
		for _, v := range vals {
			if v != "" && v != "0" { // BioMart drops false-y members of an IN list
				in = append(in, lit(v))
			}
		}
		if len(in) == 0 {
			in = []string{"''"}
		}
		return c + " IN (" + strings.Join(in, ",") + ")", nil
	}
	var ors []string
	for _, v := range vals {
		ors = append(ors, c+" "+op+" "+lit(v))
	}
	return strings.Join(ors, " OR "), nil
}

func splitValues(v string) []string {
	vals := strings.Split(v, ",")
	for len(vals) > 0 && vals[len(vals)-1] == "" { // Perl split drops trailing empties
		vals = vals[:len(vals)-1]
	}
	return vals
}

// addFilter turns one query filter into a WHERE condition. Flank filters
// (which point at the sequence dataset) are returned in flanks instead.
func (p *part) addFilter(qf qFilter, flanks map[string]int) error {
	f := p.ds.Filters[qf.Name]
	if f == nil {
		return usagef("Filter %s NOT FOUND", qf.Name)
	}
	if f.PtrDataset != "" {
		if sd := p.s.Datasets[f.PtrDataset]; sd != nil && sd.Type == "GenomicSequence" && qf.Value != nil {
			n, _ := strconv.Atoi(strings.TrimSpace(*qf.Value))
			flanks[f.PtrFilter] = n
			return nil
		}
		return usagef("Filter %s is not available on this server (it needs dataset %s)", qf.Name, f.PtrDataset)
	}
	if qf.Excluded == nil && qf.Value == nil {
		return usagef("Filter %s INVALID, FILTER NEEDS 'excluded' or 'value' attribute", qf.Name)
	}
	if f.Kind == kBool || f.Kind == kBoolNum {
		excluded := qf.Excluded != nil && *qf.Excluded == "1"
		if qf.Excluded == nil { // older clients send value="only" / "excluded"
			excluded = strings.EqualFold(*qf.Value, "excluded")
		}
		c, err := p.col(f.Col)
		if err != nil {
			return err
		}
		cond := map[[2]bool]string{{false, false}: " IS NOT NULL", {false, true}: " IS NULL", {true, false}: " > 0", {true, true}: " = 0"}
		p.where = append(p.where, c+cond[[2]bool{f.Kind == kBoolNum, excluded}])
		return nil
	}
	if qf.Value == nil {
		return usagef("Filter %s INVALID, FILTER NEEDS 'excluded' or 'value' attribute", qf.Name)
	}
	vals := splitValues(*qf.Value)
	if f.Kind == kList {
		var members []*Filter
		for _, n := range f.List {
			m := p.ds.Filters[n]
			if m == nil || m.Col == nil {
				return usagef("Filter %s NOT FOUND", n)
			}
			members = append(members, m)
		}
		var ors []string
		for _, v := range vals {
			var ands []string
			for i, x := range strings.Split(v, ":") {
				if i >= len(members) {
					return usagef("returning undef ... missing filters from your importable?")
				}
				c, err := p.cmp(members[i].Col, members[i].Op, []string{x})
				if err != nil {
					return err
				}
				ands = append(ands, "("+c+")")
			}
			ors = append(ors, "("+strings.Join(ands, " AND ")+")")
		}
		if len(ors) > 0 {
			p.where = append(p.where, "("+strings.Join(ors, " OR ")+")")
		}
		return nil
	}
	if len(vals) == 0 {
		return nil
	}
	if f.Regexp != "" {
		if re, err := regexp.Compile(f.Regexp); err == nil {
			for _, v := range vals {
				if !re.MatchString(v) {
					return usagef("Wrong format value for %s", f.Display)
				}
			}
		}
	}
	c, err := p.cmp(f.Col, f.Op, vals)
	if err != nil {
		return err
	}
	p.where = append(p.where, "("+c+")")
	return nil
}

func (p *part) addFilters(qd *qDataset, flanks map[string]int) error {
	for _, group := range [][]qFilter{qd.Filters, qd.Bool, qd.Value} {
		for _, qf := range group {
			if err := p.addFilter(qf, flanks); err != nil {
				return err
			}
		}
	}
	return nil
}

func (p *part) from() string {
	var b strings.Builder
	fmt.Fprintf(&b, " FROM %s.%s AS main", ident(p.ds.DB), ident(p.ds.Mains[p.mainIdx]))
	for _, t := range p.order {
		k := ident(p.joins[t])
		fmt.Fprintf(&b, " JOIN %s.%s ON main.%s = %s.%s", ident(p.ds.DB), ident(t), k, ident(t), k)
	}
	if len(p.where) > 0 {
		b.WriteString(" WHERE " + strings.Join(p.where, " AND "))
	}
	return b.String()
}

func (p *part) sql(distinct bool) string {
	s := "SELECT "
	if distinct {
		s += "DISTINCT "
	}
	s += strings.Join(p.sel, ", ") + p.from()
	if len(p.orderBy) > 0 {
		s += " ORDER BY " + strings.Join(p.orderBy, ", ")
	}
	return s
}

// Run executes a BioMart XML query and writes the TSV result.
func (s *Server) Run(w io.Writer, queryXML string) error {
	var q Query
	if err := xml.Unmarshal([]byte(queryXML), &q); err != nil {
		return usagef("Query XML could not be parsed: %v", err)
	}
	if q.Header != "" && q.Header != "0" && q.Header != "1" {
		return usagef("INVALID HEADER VALUE")
	}
	if n, _ := strconv.Atoi(q.Count); n > 1 {
		return usagef("INVALID COUNT VALUE")
	}
	if len(q.Datasets) == 0 {
		return usagef("Query Runner - Problematic Query: No dataset names in the Query")
	}
	var dss []*Dataset
	for _, qd := range q.Datasets {
		ds := s.Datasets[qd.Name]
		if ds == nil || ds.Type != "TableSet" {
			return usagef("WITHIN Virtual Schema : default, Dataset %s NOT FOUND", qd.Name)
		}
		dss = append(dss, ds)
	}
	if len(dss) > 2 {
		return usagef("Too many datasets in the query, only two can be linked")
	}

	out := bufio.NewWriterSize(w, 1<<16)
	defer out.Flush()

	// Split attributes into plain columns and (at most one) sequence type.
	parts := make([]*part, len(dss))
	attrs := make([][]*Attr, len(dss))
	var seq *Attr
	var header []string
	flanks := map[string]int{}
	for i, ds := range dss {
		parts[i] = s.newPart(ds)
		for _, qa := range q.Datasets[i].Attrs {
			a := ds.Attrs[qa.Name] // sic: case-sensitive, so mixed-case names are unreachable, as on Ensembl
			if a == nil {
				return usagef("Attribute %s NOT FOUND", qa.Name)
			}
			if a.PtrDataset != "" {
				sd := s.Datasets[a.PtrDataset]
				if sd == nil || sd.Type != "GenomicSequence" || sd.Attrs[a.PtrAttr] == nil {
					return usagef("Attribute %s is not available on this server (it needs dataset %s)", qa.Name, a.PtrDataset)
				}
				if seq != nil || len(dss) > 1 {
					return usagef("Only one sequence type can be requested per query, from a single dataset")
				}
				seq = a
				continue
			}
			attrs[i] = append(attrs[i], a)
			header = append(header, a.Display)
		}
		if err := parts[i].addFilters(&q.Datasets[i], flanks); err != nil {
			return err
		}
	}
	distinct := q.Unique == "1"
	if q.LimitSize == "" { // BioMart skips validation for limited (preview) queries
		if len(header) == 0 && seq == nil && q.Count != "1" {
			return usagef("No attributes selected, please select at least one")
		}
		for i, ds := range dss {
			names := make([]string, len(attrs[i]))
			for j, a := range attrs[i] {
				names[j] = a.Name
			}
			if err := ds.validate(names); err != nil {
				return err
			}
		}
	}

	if q.Count == "1" {
		if len(dss) > 1 {
			return usagef("count unavailable for this query\n")
		}
		return s.count(out, &q.Datasets[0], dss[0])
	}

	if seq != nil {
		sd := s.Datasets[seq.PtrDataset]
		if q.Header == "1" {
			writeRow(out, append([]string{sd.Attrs[seq.PtrAttr].Display}, header...))
		}
		if err := s.runSeq(out, parts[0], sd, sd.Attrs[seq.PtrAttr], attrs[0], flanks, distinct); err != nil {
			return err
		}
		if q.CompletionStamp == "1" {
			out.WriteString("[success]\n")
		}
		return nil
	}
	if len(flanks) > 0 {
		return usagef("upstream_flank / downstream_flank need a sequence attribute")
	}

	var stmt string
	if len(dss) == 1 {
		p := parts[0]
		for _, a := range attrs[0] {
			c, err := p.col(a)
			if err != nil {
				return err
			}
			p.sel = append(p.sel, c)
		}
		if len(p.sel) == 0 {
			return usagef("Query has no attributes")
		}
		stmt = p.sql(distinct)
	} else {
		var err error
		if stmt, err = s.linkSQL(parts, attrs, distinct); err != nil {
			return err
		}
	}
	if n, _ := strconv.Atoi(q.LimitSize); n > 0 && len(dss) == 1 {
		// BioMart limits the SQL (rows come in table order) and removes
		// duplicates afterwards, so a limited unique query can return fewer rows.
		p := parts[0]
		p.orderBy = []string{"main." + ident(p.ds.Keys[0])}
		st, _ := strconv.Atoi(q.LimitStart)
		stmt = fmt.Sprintf("%s LIMIT %d, %d", p.sql(false), max(st, 0), n)
		if distinct {
			stmt = "SELECT DISTINCT * FROM (" + stmt + ") t"
		}
	}
	rows, err := s.DB.Query(stmt)
	if err != nil {
		return fmt.Errorf("%w\nSQL: %s", err, stmt)
	}
	defer rows.Close()
	if q.Header == "1" {
		writeRow(out, header)
	}
	n := len(header)
	raw := make([]sql.RawBytes, n)
	ptrs := make([]any, n)
	for i := range raw {
		ptrs[i] = &raw[i]
	}
	row := make([]string, n)
	for rows.Next() {
		if err := rows.Scan(ptrs...); err != nil {
			return err
		}
		for i, v := range raw {
			row[i] = string(v)
		}
		writeRow(out, row)
	}
	if err := rows.Err(); err != nil {
		return err
	}
	if q.CompletionStamp == "1" {
		out.WriteString("[success]\n")
	}
	return nil
}

func writeRow(w *bufio.Writer, row []string) {
	for i, v := range row {
		if i > 0 {
			w.WriteByte('\t')
		}
		// BioMart's TSV formatter "escapes" tabs with this literal text.
		w.WriteString(strings.ReplaceAll(v, "\t", "$FIELD_DELIMITER"))
	}
	w.WriteByte('\n')
}

// count answers count="1": the number of focus-table entries passing the filters.
func (s *Server) count(out *bufio.Writer, qd *qDataset, ds *Dataset) error {
	p := s.newPart(ds)
	if err := p.addFilters(qd, map[string]int{}); err != nil {
		return err
	}
	sel := "COUNT(*)"
	if p.mainIdx != 0 {
		sel = "COUNT(DISTINCT main." + ident(ds.Keys[0]) + ")"
	}
	var n int64
	stmt := "SELECT " + sel + p.from()
	if err := s.DB.QueryRow(stmt).Scan(&n); err != nil {
		return fmt.Errorf("%w\nSQL: %s", err, stmt)
	}
	fmt.Fprintf(out, "%d\n", n)
	return nil
}

// linkSQL joins two datasets through a shared Importable/Exportable link
// (getLDS): one dataset exports ids, the other imports them as a filter.
func (s *Server) linkSQL(parts []*part, attrs [][]*Attr, distinct bool) (string, error) {
	a, b := parts[0], parts[1]
	exp, imp, name := b, a, pickLink(b.ds, a.ds)
	if name == "" {
		exp, imp, name = a, b, pickLink(a.ds, b.ds)
	}
	if name == "" {
		return "", usagef("LINK FROM %s TO %s NOT FOUND", b.ds.Name, a.ds.Name)
	}
	var on []string
	link := func(p *part, cols []*Attr) error {
		for i, c := range cols {
			e, err := p.col(c)
			if err != nil {
				return err
			}
			p.sel = append(p.sel, fmt.Sprintf("%s AS l%d", e, i))
		}
		return nil
	}
	var expCols, impCols []*Attr
	for _, n := range exp.ds.Exp[name].Names {
		expCols = append(expCols, exp.ds.Attrs[strings.ToLower(n)])
	}
	for _, n := range imp.ds.Imp[name].Names {
		f := imp.ds.Filters[n]
		if f == nil || f.Col == nil || (f.Op != "=" && f.Op != "") {
			return "", usagef("LINK %s cannot be used on this server", name)
		}
		impCols = append(impCols, f.Col)
	}
	if len(expCols) != len(impCols) || len(expCols) == 0 {
		return "", usagef("LINK %s cannot be used on this server", name)
	}
	var outer []string
	for pi, p := range parts {
		for i, c := range attrs[pi] {
			e, err := p.col(c)
			if err != nil {
				return "", err
			}
			p.sel = append(p.sel, fmt.Sprintf("%s AS c%d", e, i))
			outer = append(outer, fmt.Sprintf("d%d.c%d", pi, i))
		}
	}
	if len(outer) == 0 {
		return "", usagef("Query has no attributes")
	}
	if err := link(exp, expCols); err != nil {
		return "", err
	}
	if err := link(imp, impCols); err != nil {
		return "", err
	}
	for i := range expCols {
		on = append(on, fmt.Sprintf("d0.l%d = d1.l%d", i, i))
	}
	sel := "SELECT "
	if distinct {
		sel += "DISTINCT "
	}
	return sel + strings.Join(outer, ", ") + " FROM (" + a.sql(false) + ") d0 JOIN (" + b.sql(false) + ") d1 ON " + strings.Join(on, " AND "), nil
}

// pickLink returns the link name `from` exports and `to` imports, preferring
// the exporter's default.
func pickLink(from, to *Dataset) string {
	var names []string
	for n := range from.Exp {
		if to.Imp[n] != nil {
			names = append(names, n)
		}
	}
	sort.Slice(names, func(i, j int) bool {
		if di, dj := from.Exp[names[i]].Default, from.Exp[names[j]].Default; di != dj {
			return di
		}
		return names[i] < names[j]
	})
	if len(names) == 0 {
		return ""
	}
	return names[0]
}
