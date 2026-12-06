CBLAST (Compact BLAST) is a small, dependency-free build of the NCBI BLAST+
2.17.0 search programs: `makeblastdb`, `blastdbcmd`, `blastn`, `blastp`,
`blastx`, `tblastn` and `tblastx` in one 1-2 MB executable. It runs the NCBI
BLAST+ 2.17.0 search engine, and its output (pairwise, tabular and JSON) is
byte-for-byte identical to NCBI BLAST+'s on the test data, with any number of
threads.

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

Output formats other than 0, 6, 7, 10 and 15; `-subject`; `-remote`;
PSI-BLAST and RPS-BLAST; taxonomy names. `makeblastdb` writes version 4
databases, which every BLAST+ version reads. See README.md.
