CBLAST (Compact BLAST) is a small, dependency-free build of the NCBI BLAST+
2.17.0 search programs: `makeblastdb`, `blastdbcmd`, `blastn`, `blastp`,
`blastx`, `tblastn` and `tblastx` in one 1-2 MB executable. It runs the NCBI
BLAST+ 2.17.0 search engine, and its output (pairwise, XML, tabular and JSON)
is byte-for-byte identical to NCBI BLAST+'s on the test data, with any number
of threads.

## Changes in 2.17.0-3

- `makeblastdb` writes version 5 databases by default, as NCBI does, so
  cblast-built databases can be filtered by taxid (`-taxids`, `-taxidlist`,
  alias files with `TAXIDLIST`). `-blastdb_version 4` writes version 4, which
  every BLAST+ version reads. The version 5 files have the same contents as
  NCBI's (the LMDB files `.pdb`/`.ndb` and `.ptf` are laid out by cblast's own
  writer, not byte for byte as NCBI's); NCBI's tools read them alike.
- Fixed on version 5 databases (also NCBI-built ones): an id shared by
  several sequences (a PDB molecule, say) could be missed in lookups, and a
  `-seqidlist` entry that is a bare number was taken for a gi (NCBI reads it
  as a local id).
- A `-seqidlist` on a version 5 database warns about `gi|N` entries, which a
  version 5 accession table cannot look up (use `-gilist`), and stops when
  only such entries are given (NCBI then searches the whole database).

See README.md, "Known differences", for where cblast deliberately differs
from NCBI BLAST+.

## Features

- Output formats `-outfmt 0` (pairwise, the default), `5` (XML), `6`, `7` and
  `10` (tabular, all fields) and `15` (JSON).
- FASTA subjects (`-subject`, `-subject_loc`) as well as databases; reads
  version 4 and 5 databases, multi-volume databases and alias files.
- Hit filters: `-culling_limit`, `-best_hit_overhang`, `-best_hit_score_edge`,
  `-subject_besthit`.
- Taxonomy names (`ssciname`, `scomname`, ... and `blastdbcmd`'s `%S %L ...`)
  from NCBI's `taxdb`.
- Restricting a search: `-gilist`, `-seqidlist`, `-taxids`, `-taxidlist`, their
  `-negative_` forms, and alias files with `GILIST`, `SEQIDLIST`, `TAXIDLIST`,
  `OIDLIST` and `FIRST_OID`/`LAST_OID`.
- `makeblastdb` from FASTA (plain or gzipped) or from BLAST databases
  (`-input_type blastdb`), writing version 5 (the default) or 4.
- `blastdbcmd`: `-info`, `-entry`, `-entry_batch`, `-tax_info`,
  `-taxids`/`-taxidlist`, FASTA and `-outfmt` output.
- Threads (`-num_threads`, `-mt_mode`) without OpenMP or any other dependency.

CBLAST is an independent project, not affiliated with or endorsed by the NCBI
or the NLM. BLAST® is a registered trademark of the National Library of
Medicine. Please cite BLAST+ (Camacho et al. 2009, *BMC Bioinformatics*
10:421) in published work.

## Downloads

| file | platform |
|---|---|
| `cblast-*-linux-x86_64.tar.gz` | Linux x86-64 (static, any distribution) |
| `cblast-*-linux-arm64.tar.gz` | Linux arm64, e.g. Raspberry Pi 4/5, Graviton (static) |
| `cblast-*-macos-arm64.tar.gz` | macOS 11 or newer on Apple Silicon |
| `cblast-*-macos-x86_64.tar.gz` | macOS 11 or newer on Intel |
| `cblast-*-windows-x86_64.zip` | Windows 10/11 x86-64 (static, no runtime needed) |

Each archive holds `bin/cblast` with the tool names (`blastn`, `blastp`, ...)
as links to it (on Windows, copies: `blastn.exe`, ...), and `LICENSE`,
`NOTICE` and `README.md`. `SHA256SUMS` lists the checksums. On macOS, a
downloaded binary may need `xattr -d com.apple.quarantine bin/cblast` before
it runs (it is not signed).

## Not supported

Output formats other than 0, 5, 6, 7, 10 and 15 (XML2, SAM, ASN.1, HTML,
query-anchored); `-remote`; PSI-BLAST and RPS-BLAST; `-query_loc`,
`-entrez_query`, `-parse_deflines`. See README.md.
