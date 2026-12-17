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

type Dataset struct {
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
		eachLeaf(page, "AttributeDescription", func(n *node) {
			name := strings.ToLower(n.a("internalName"))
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
		f := &Filter{Name: n.a("internalName"), Col: col(n), Op: n.a("qualifier")}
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
