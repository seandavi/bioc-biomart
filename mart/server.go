package mart

import (
	"bytes"
	"compress/gzip"
	"database/sql"
	"fmt"
	"io"
	"io/fs"
	"log"
	"net/http"
	"path"
	"strings"
)

// Server serves /biomart/martservice. Metadata responses are the recorded
// reference responses in Meta (gzipped); queries run against DB.
type Server struct {
	DB       *sql.DB
	Meta     fs.FS
	Host     string // public host name advertised in the registry
	Datasets map[string]*Dataset
	cols     map[string]map[string]string // "db.table" -> column -> MySQL type
	marts    map[string]string            // mart name -> database
}

func (s *Server) hasTable(db, table string) bool { return s.cols[db+"."+table] != nil }

func (s *Server) meta(name string) ([]byte, error) {
	f, err := s.Meta.Open(name + ".gz")
	if err != nil {
		return nil, err
	}
	defer f.Close()
	gz, err := gzip.NewReader(f)
	if err != nil {
		return nil, err
	}
	return io.ReadAll(gz)
}

// New loads every recorded dataset configuration whose tables are present.
func New(db *sql.DB, meta fs.FS, host string) (*Server, error) {
	s := &Server{DB: db, Meta: meta, Host: host, Datasets: map[string]*Dataset{}, cols: map[string]map[string]string{},
		marts: map[string]string{"ENSEMBL_MART_ENSEMBL": "ensembl_mart_116", "ENSEMBL_MART_SEQUENCE": "sequence_mart_116"}}
	rows, err := db.Query("SELECT table_schema, table_name, column_name, column_comment FROM information_schema.columns WHERE table_schema IN ('ensembl_mart_116','sequence_mart_116')")
	if err != nil {
		return nil, err
	}
	defer rows.Close()
	for rows.Next() {
		var sch, t, c, typ string
		if err := rows.Scan(&sch, &t, &c, &typ); err != nil {
			return nil, err
		}
		k := sch + "." + t
		if s.cols[k] == nil {
			s.cols[k] = map[string]string{}
		}
		s.cols[k][strings.ToLower(c)] = typ
	}
	if err := rows.Err(); err != nil {
		return nil, err
	}
	files, err := fs.Glob(meta, "configuration.*.xml.gz")
	if err != nil {
		return nil, err
	}
	for _, f := range files {
		raw, err := s.meta(strings.TrimSuffix(f, ".gz"))
		if err != nil {
			return nil, err
		}
		dbName := "ensembl_mart_116"
		if strings.Contains(f, "_genomic_sequence") {
			dbName = "sequence_mart_116"
		}
		ds, err := parseDataset(raw, dbName)
		if err != nil {
			return nil, fmt.Errorf("%s: %w", f, err)
		}
		if (ds.Type == "TableSet" && len(ds.Mains) > 0 && s.hasTable(dbName, ds.Mains[0])) || (ds.Type == "GenomicSequence" && s.hasTable(dbName, ds.DNATable)) {
			s.Datasets[ds.Name] = ds
		}
	}
	log.Printf("serving %d datasets", len(s.Datasets))
	return s, nil
}

func (s *Server) ServeHTTP(w http.ResponseWriter, r *http.Request) {
	if path.Clean(r.URL.Path) != "/biomart/martservice" {
		http.NotFound(w, r)
		return
	}
	w.Header().Set("Content-Type", "text/plain; charset=UTF-8")
	r.Body = http.MaxBytesReader(w, r.Body, 64<<20)
	if err := r.ParseForm(); err != nil {
		http.Error(w, "bad request", http.StatusBadRequest)
		return
	}
	if q := r.Form.Get("query"); q != "" {
		w.Header().Set("Cache-Control", "no-store")
		cw := &countWriter{w: w}
		if err := s.Run(cw, q); err != nil {
			if _, ok := err.(usageErr); !ok {
				log.Printf("query failed: %v\nXML: %s", err, q)
				if cw.n > 0 {
					return // rows already sent; the missing [success] stamp tells the client
				}
				err = fmt.Errorf("query could not be executed")
				fmt.Fprintf(w, "Query ERROR: caught BioMart::Exception::Database: %v", err)
				return
			}
			fmt.Fprintf(w, "Query ERROR: caught BioMart::Exception::Usage: %v", err)
		}
		return
	}
	w.Header().Set("Cache-Control", "public, max-age=86400") // release 116 metadata never changes
	ds := r.Form.Get("dataset")
	switch typ := r.Form.Get("type"); typ {
	case "registry":
		fmt.Fprintf(w, "\n<MartRegistry>\n")
		for _, m := range []struct{ db, def, display, name, visible string }{
			{"ensembl_mart_116", "1", "Ensembl Genes 116", "ENSEMBL_MART_ENSEMBL", "1"},
			{"sequence_mart_116", "", "Sequence", "ENSEMBL_MART_SEQUENCE", ""},
		} {
			fmt.Fprintf(w, "  <MartURLLocation database=%q default=%q displayName=%q host=%q includeDatasets=\"\" martUser=\"\" name=%q path=\"/biomart/martservice\" port=\"443\" serverVirtualSchema=\"default\" visible=%q />\n",
				m.db, m.def, m.display, s.Host, m.name, m.visible)
		}
		fmt.Fprintf(w, "</MartRegistry>\n")
	case "version":
		if s.marts[r.Form.Get("mart")] == "" {
			fmt.Fprintf(w, "\nMart name %s not found on server for the serverVirtualSchema specified\n", r.Form.Get("mart"))
			return
		}
		fmt.Fprint(w, "0.7\n")
	case "datasets":
		// The recorded list covers all of Ensembl; keep the datasets loaded here.
		raw, err := s.meta("datasets." + r.Form.Get("mart") + ".txt")
		if err != nil {
			fmt.Fprintf(w, "Problem retrieving datasets for mart %s, check your parameters\n", r.Form.Get("mart"))
			return
		}
		for _, line := range bytes.Split(raw, []byte("\n")) {
			if f := bytes.Split(line, []byte("\t")); len(f) > 1 && s.Datasets[string(f[1])] != nil {
				w.Write([]byte(" \n"))
				w.Write(line)
				w.Write([]byte("\n"))
			}
		}
	case "attributes", "filters", "configuration":
		ext := ".txt"
		if typ == "configuration" {
			ext = ".xml"
		}
		raw, err := s.meta(typ + "." + ds + ext)
		if s.Datasets[ds] == nil || err != nil {
			what := typ
			if typ == "filters" {
				what = "attributes" // sic: BioMart's message for filters says attributes
			}
			if typ == "configuration" {
				fmt.Fprintf(w, "Problem retrieving configuration for dataset %s in mart %s and schema %s, check your parameters\n", ds, r.Form.Get("mart"), r.Form.Get("virtualSchema"))
				return
			}
			fmt.Fprintf(w, "Problem retrieving %s for dataset %s in schema %s, check your parameters\n", what, ds, r.Form.Get("virtualSchema"))
			return
		}
		w.Write(raw)
	default:
		fmt.Fprint(w, "BioMart martservice for Ensembl 116 (biomart.cancerdatasci.org). Pass type=registry|datasets|attributes|filters|configuration|version, or query=<Query XML>.\n")
	}
}

type countWriter struct {
	w io.Writer
	n int
}

func (c *countWriter) Write(p []byte) (int, error) {
	n, err := c.w.Write(p)
	c.n += n
	return n, err
}
