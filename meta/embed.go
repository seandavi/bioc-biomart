// Package meta holds the martservice metadata responses recorded from
// jun2026.archive.ensembl.org (Ensembl 116), gzipped.
package meta

import "embed"

//go:embed 116/*.gz
var FS embed.FS
