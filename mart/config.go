// Package mart answers BioMart 0.7 martservice queries from a StarRocks copy
// of the Ensembl mart tables. Dataset behaviour is driven entirely by the
// DatasetConfig XML recorded from the reference server.
package mart

import (
	"encoding/xml"
	"fmt"
	"strconv"
	"strings"
)

type node struct {
	XMLName xml.Name
	Attrs   []xml.Attr `xml:",any,attr"`
	Nodes   []node     `xml:",any"`
	Text    string     `xml:",chardata"`
}

func (n *node) a(k string) string {
	for _, a := range n.Attrs {
		if a.Name.Local == k {
			return a.Value
		}
	}
	return ""
}

func (n *node) hidden() bool { return n.a("hidden") == "true" }

// Attr is a selectable column. Ptr* are set for placeholders that point into
// another dataset (sequences).
type Attr struct {
	Name, Display, Table, Field, Key string
	Link                             string // datasetLink: which Importable/Exportable a sequence type uses
	PtrDataset, PtrAttr              string
}

const (
	kValue = iota
	kBool
	kBoolNum
	kList
)

type Filter struct {
	Name       string
	Display    string
	Regexp     string // values must match, else "Wrong format value"
	Col        *Attr
	Kind       int
	Op         string
	List       []string // member filters of a filterList (chromosomal_region)
	fromOption bool
	// PtrDataset/PtrFilter: the filter belongs to another dataset.
	PtrDataset, PtrFilter string
}

// Link is an Importable (Names are filters) or Exportable (Names are attributes).
type Link struct {
	LinkName string
	Names    []string
	OrderBy  []string
	Default  bool
}

// Attribute pages keep their group/collection shape because BioMart rejects
// queries that mix pages or exceed a group's or collection's maxSelect.
type attrColl struct {
	Display   string
	MaxSelect int
	Names     []string
}

type attrGroup struct {
	Display   string
	MaxSelect int
	Colls     []attrColl
}

type attrPage struct {
	Name        string
	HideDisplay bool
	Names       map[string]bool
	Groups      []attrGroup
}

type Dataset struct {
	Pages          []attrPage
	Name, Type, DB string
	Visible        bool
	Mains, Keys    []string
	Attrs          map[string]*Attr
	Filters        map[string]*Filter
	Imp, Exp       map[string]*Link
	// GenomicSequence only: dna table and chunk size.
	DNATable  string
	ChunkSize int
}

func parseDataset(raw []byte, db string) (*Dataset, error) {
	var root node
	if err := xml.Unmarshal(raw, &root); err != nil {
		return nil, err
	}
	d := &Dataset{
		Name: root.a("dataset"), Type: root.a("type"), DB: db, Visible: root.a("visible") == "1",
		Attrs: map[string]*Attr{}, Filters: map[string]*Filter{}, Imp: map[string]*Link{}, Exp: map[string]*Link{},
	}
	if p := strings.Split(root.a("optional_parameters"), ","); len(p) == 5 {
		d.DNATable = p[0]
		d.ChunkSize, _ = strconv.Atoi(p[4])
	}
	// Attribute pages first: filters borrow the column of a same-named attribute.
	for i := range root.Nodes {
		page := &root.Nodes[i]
		if page.XMLName.Local != "AttributePage" || page.hidden() {
			continue
		}
		ap := attrPage{Name: page.a("internalName"), HideDisplay: page.a("hideDisplay") == "true", Names: map[string]bool{}}
		for gi := range page.Nodes {
			g := &page.Nodes[gi]
			if g.hidden() {
				continue
			}
			ag := attrGroup{Display: g.a("displayName")}
			ag.MaxSelect, _ = strconv.Atoi(g.a("maxSelect"))
			for ci := range g.Nodes {
				c := &g.Nodes[ci]
				if c.hidden() {
					continue
				}
				ac := attrColl{Display: c.a("displayName")}
				ac.MaxSelect, _ = strconv.Atoi(c.a("maxSelect"))
				for li := range c.Nodes {
					l := &c.Nodes[li]
					// Placeholders for another dataset (sequences) are not this dataset's attributes.
					if l.XMLName.Local != "AttributeDescription" || l.hidden() || (l.a("pointerDataset") != "" && l.a("pointerDataset") != d.Name) {
						continue
					}
					n := strings.ToLower(l.a("internalName"))
					if l.a("pointerDataset") != "" {
						// A placeholder pointing back into this dataset stands for
						// the attribute it points at (structure page gene ids).
						if n = strings.ToLower(l.a("pointerAttribute")); n == "" {
							continue
						}
					}
					ac.Names = append(ac.Names, n)
					ap.Names[n] = true
				}
				ag.Colls = append(ag.Colls, ac)
			}
			ap.Groups = append(ap.Groups, ag)
		}
		d.Pages = append(d.Pages, ap)
		eachLeaf(page, "AttributeDescription", func(n *node) {
			name := strings.ToLower(n.a("internalName"))
			if n.a("pointerDataset") == d.Name {
				return
			}
			if n.a("pointerDataset") != "" && n.a("pointerInterface") != "" {
				if n.a("pointerFilter") != "" {
					if d.Filters[n.a("internalName")] == nil {
						d.Filters[n.a("internalName")] = &Filter{Name: n.a("internalName"), PtrDataset: n.a("pointerDataset"), PtrFilter: n.a("pointerFilter")}
					}
					return
				}
				if n.a("pointerAttribute") != "" {
					if d.Attrs[name] == nil {
						d.Attrs[name] = &Attr{Name: name, Display: n.a("displayName"), PtrDataset: n.a("pointerDataset"), PtrAttr: n.a("pointerAttribute")}
					}
					return
				}
			}
			if d.Attrs[name] == nil {
				d.Attrs[name] = &Attr{Name: name, Display: n.a("displayName"), Table: n.a("tableConstraint"), Field: n.a("field"), Key: strings.ToLower(n.a("key")), Link: n.a("datasetLink")}
			}
		})
	}
	col := func(n *node) *Attr {
		if a := d.Attrs[n.a("internalName")]; a != nil && a.PtrDataset == "" {
			return a
		}
		return &Attr{Name: n.a("internalName"), Table: n.a("tableConstraint"), Field: n.a("field"), Key: strings.ToLower(n.a("key"))}
	}
	mk := func(n *node) *Filter {
		f := &Filter{Name: n.a("internalName"), Display: n.a("displayName"), Regexp: n.a("regexp"), Col: col(n), Op: n.a("qualifier")}
		switch n.a("type") {
		case "boolean":
			f.Kind = kBool
		case "boolean_num":
			f.Kind = kBoolNum
		}
		return f
	}
	for i := range root.Nodes {
		page := &root.Nodes[i]
		if page.XMLName.Local != "FilterPage" || page.hidden() {
			continue
		}
		eachLeaf(page, "FilterDescription", func(n *node) {
			name := n.a("internalName")
			var f *Filter
			switch {
			case n.a("pointerDataset") != "" && n.a("pointerInterface") != "" && n.a("pointerFilter") != "":
				f = &Filter{Name: name, PtrDataset: n.a("pointerDataset"), PtrFilter: n.a("pointerFilter")}
			case n.a("filterList") != "":
				f = &Filter{Name: name, Kind: kList, List: strings.Split(n.a("filterList"), ",")}
			default:
				f = mk(n)
			}
			// A named filter beats an option of the same name.
			if old := d.Filters[name]; old == nil || old.fromOption {
				d.Filters[name] = f
			}
			for i := range n.Nodes {
				o := &n.Nodes[i]
				if o.XMLName.Local == "Option" && !o.hidden() && o.a("tableConstraint") != "" && o.a("field") != "" && d.Filters[o.a("internalName")] == nil {
					of := mk(o)
					of.fromOption = true
					d.Filters[o.a("internalName")] = of
				}
			}
		})
	}
	for i := range root.Nodes {
		n := &root.Nodes[i]
		switch n.XMLName.Local {
		case "MainTable":
			d.Mains = append(d.Mains, strings.TrimSpace(n.Text))
		case "Key":
			d.Keys = append(d.Keys, strings.ToLower(strings.TrimSpace(n.Text)))
		case "Importable":
			d.Imp[n.a("linkName")] = &Link{LinkName: n.a("linkName"), Names: strings.Split(n.a("filters"), ",")}
		case "Exportable":
			if n.a("pointer") == "true" {
				continue
			}
			l := &Link{LinkName: n.a("linkName"), Names: strings.Split(n.a("attributes"), ","), Default: n.a("default") == "1"}
			if ob := n.a("orderBy"); ob != "" {
				l.OrderBy = strings.Split(ob, ",")
			}
			d.Exp[n.a("linkName")] = l
		}
	}
	if d.Name == "" {
		return nil, fmt.Errorf("not a DatasetConfig")
	}
	return d, nil
}

// eachLeaf visits every non-hidden <tag> under a page's group/collection tree.
func eachLeaf(page *node, tag string, fn func(*node)) {
	for gi := range page.Nodes {
		g := &page.Nodes[gi]
		if g.hidden() {
			continue
		}
		for ci := range g.Nodes {
			c := &g.Nodes[ci]
			if c.hidden() {
				continue
			}
			for li := range c.Nodes {
				if l := &c.Nodes[li]; l.XMLName.Local == tag && !l.hidden() {
					fn(l)
				}
			}
		}
	}
}

func (d *Dataset) keyIndex(key string) int {
	for i, k := range d.Keys {
		if strings.EqualFold(k, key) {
			return i
		}
	}
	return 0
}

// validate applies BioMart's attribute rules (Query::validate): all of a
// dataset's attributes must sit on one attribute page, within maxSelect.
func (d *Dataset) validate(names []string) error {
	var page *attrPage
PAGE:
	for i := range d.Pages {
		p := &d.Pages[i]
	ATT:
		for _, n := range names {
			if p.Names[n] {
				continue
			}
			for j := range d.Pages {
				if h := &d.Pages[j]; h.HideDisplay && h.Name != p.Name && h.Names[n] {
					continue ATT
				}
			}
			continue PAGE
		}
		page = p
		break
	}
	if page == nil {
		return usagef("Attributes from multiple attribute pages are not allowed")
	}
	want := map[string]int{}
	for _, n := range names {
		want[n]++
	}
	for _, g := range page.Groups {
		groupSel := 0
		for _, c := range g.Colls {
			collSel := 0
			for _, n := range c.Names {
				for k := 0; k < want[n]; k++ {
					if collSel == 0 {
						groupSel++
					}
					collSel++
					if g.MaxSelect > 0 && groupSel > g.MaxSelect {
						return usagef("Too many attributes selected for %s", g.Display)
					}
					if c.MaxSelect > 0 && collSel > c.MaxSelect {
						return usagef("Too many attributes selected for %s", c.Display)
					}
				}
			}
		}
	}
	return nil
}
