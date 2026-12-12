CBLAST (Compact BLAST) is a small, dependency-free build of the NCBI BLAST+
2.17.0 search programs: `makeblastdb`, `blastdbcmd`, `blastn`, `blastp`,
`blastx`, `tblastn` and `tblastx` in one 1-2 MB executable. It runs the NCBI
BLAST+ 2.17.0 search engine, and its output (pairwise, XML, tabular and JSON)
is byte-for-byte identical to NCBI BLAST+'s on the test data, with any number
of threads.

## Changes in 2.17.0-4

- `makeblastdb -taxid_map FILE` gives each sequence its own taxid (lines
  `ID TAXID`), for taxid filtering (`-taxids`, `-taxidlist`). Ids are matched
  as NCBI matches them, and the databases are byte-identical to NCBI's
  (version 4 and 5). Unlike NCBI, cblast also reads fields separated by several
  spaces, does not crash on a line of spaces, and reports bad lines.
- Each search program takes the options NCBI's takes: blastp no longer accepts
  `-sum_stats`, nor tblastx (which is ungapped) the gap costs and gapped
  X-dropoffs, which it ignored. A search the engine rejects reports the reason
  as the error.
- Tested: every search option of every search program against NCBI BLAST+
  (547 comparisons: the same output, or the same refusal of options NCBI
  does not accept).
- Benchmark on real data (`bench/`, README "Performance"): makeblastdb 3 to 6
  times faster than NCBI's, searches 3 to 15% faster, the same output.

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
  (`-input_type blastdb`), writing version 5 (the default) or 4, with a
  taxid per sequence (`-taxid_map`).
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
