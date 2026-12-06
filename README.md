# CBLAST — Compact BLAST

[![CI](https://github.com/smikkelsendk/CBLAST/actions/workflows/ci.yml/badge.svg)](https://github.com/smikkelsendk/CBLAST/actions/workflows/ci.yml)

Local BLAST in a single 1 MB program, `cblast`, that provides `makeblastdb`,
`blastdbcmd`, `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`. It is built
on the NCBI BLAST+ 2.17.0 search engine (`algo/blast/core` and
`composition_adjustment`, about 82k lines of C in `ncbi/`) with a thin C layer
(about 10k lines in `src/`) in place of the NCBI C++ Toolkit. The NCBI sources
carry a few small changes (speed-ups, threads without OpenMP, the same sort
order on every platform, a fix for undefined behaviour) that do not change results; see `ncbi/MODIFICATIONS.md`.

On the test data it produces byte-identical pairwise, tabular, XML and JSON output and
byte-identical database files compared to NCBI BLAST+ 2.17.0 (see "Accuracy").

CBLAST is an independent project. It is not affiliated with or endorsed by the
NCBI or the National Library of Medicine. BLAST® is a registered trademark of
the National Library of Medicine.

## Versions and downloads

A CBLAST version is the NCBI BLAST+ version it is built on and a release
number: `2.17.0-1` is the first CBLAST release on NCBI BLAST+ 2.17.0. Ready-made
executables for Linux (x86-64, arm64), macOS (Apple Silicon, Intel) and
Windows are on the [releases](https://github.com/smikkelsendk/CBLAST/releases)
page.

## Build

    make            # builds ./cblast and the tool links (blastn, blastp, ...)
    make check      # compares the output with NCBI BLAST+'s on the test data
    make install PREFIX=/usr/local

All it needs is a C compiler (gcc or clang) and `make`; there are no libraries to
install, and the program uses only the C library and the system's threads.
It builds and is tested on:

* Linux (x86-64 and ARM64; gcc and clang)
* macOS (Apple clang)
* Windows (MinGW-w64 gcc, e.g. in [MSYS2](https://www.msys2.org/):
  `pacman -S make mingw-w64-ucrt-x86_64-gcc`, then `make CC=gcc`). The result
  is a static `cblast.exe` that runs without any extra DLLs; `make` also copies
  it to `blastn.exe`, `blastp.exe`, ...

The Makefile always adds `-ffp-contract=off`, also when `CFLAGS` is given on
the command line: without it a build with `-march=native` (or for ARM64) fuses
multiply-adds, and e-values and bit scores can differ from NCBI BLAST+ in the
last digit.

## Use

The tools take the NCBI options for the supported features:

    makeblastdb -in prot.fa -dbtype prot -out mydb [-parse_seqids] [-title T] [-taxid N] [-max_file_sz 1GB]
    blastp  -query q.fa -db mydb -evalue 1e-5 -num_threads 8 > report.txt
    blastp  -query q.fa -db mydb -outfmt "6 std qcovs" -out hits.tsv
    blastn  -query q.fa -db nt -task megablast|dc-megablast|blastn|blastn-short
    blastx  -query cds.fa -db prot -query_gencode 11
    tblastn -query p.fa -db genome
    tblastx -query q.fa -db genome
    blastn  -query q.fa -subject s.fa [-subject_loc 101-5000]    # FASTA subjects, no database
    blastdbcmd -db mydb -info
    blastdbcmd -db mydb -entry all > all.fa
    blastdbcmd -db mydb -entry NP_000001,P12345 -range 10-80 -strand minus
    blastdbcmd -db mydb -entry_batch ids.txt -outfmt '%a %l %t'
    blastp  -query q.fa -db nr -taxids 9606 -seqidlist ids.txt   # restricted searches
    blastdbcmd -db nr -tax_info -outfmt '%T %S %n'

`cblast <tool> ...` works as well as the links. Run any tool with `-help` for the
option list. Options and defaults are those of NCBI BLAST+, so scripts written
for it work unchanged for the supported features.

* Databases: reads NCBI version 4 and version 5 databases (including multi-volume
  databases and `.pal`/`.nal` alias files); writes version 4, which every BLAST+
  version reads (NCBI's `makeblastdb` writes version 5 by default;
  `-blastdb_version` is accepted and ignored).
* Output: the pairwise report (`-outfmt 0`, the default, with
  `-num_descriptions`, `-num_alignments` and `-line_length`), BLAST XML
  (`-outfmt 5`), single-file BLAST JSON (`-outfmt 15`), and the tabular formats `-outfmt 6`, `7` and `10` with all
  the tabular fields. Output has `\n` line ends on every platform.
* Taxonomy names: the tabular fields `ssciname`, `scomname`, `sblastname`,
  `sskingdom` (and their plural forms), the JSON `sciname` and `blastdbcmd`'s
  `%L %S %B %K %C %N` come from NCBI's taxonomy database (`taxdb.bti` and
  `taxdb.btd` from `taxdb.tar.gz`), looked up as NCBI BLAST+ does: in the
  current directory, then in each `BLASTDB` directory (`.ncbirc` is not read).
  Without it they print `N/A`, with NCBI's warning.
* `blastdbcmd`: `-info` (with `-exact_length`), `-entry` (ids, comma lists or
  `all`), `-entry_batch` (per-line range and strand), `-taxids`/`-taxidlist`
  (with `-no_taxid_expansion`), `-tax_info`, FASTA output and the
  `-outfmt` fields `%s %a %g %o %i %t %l %h %T %X %L %S %B %K %C %N %e %P %n %m`, `-range`,
  `-strand`, `-line_length`, `-target_only`, `-get_dups`, `-ctrl_a`, `-out`.
  Ids are looked up in the database's id indices: the ISAM files of version 4
  databases and the LMDB accession table (`.pdb`/`.ndb`, read by a small
  built-in reader) of version 5 ones, plus the gi index. A lookup is a binary
  search; 20,000 ids in a 500,000-sequence database take 0.03 s.
* Restricting a search: `-gilist`, `-seqidlist`, `-taxids`, `-taxidlist`, their
  `-negative_` forms and `-no_taxid_expansion`, and alias files with `GILIST`,
  `SEQIDLIST`, `TAXIDLIST`, `OIDLIST` and `FIRST_OID`/`LAST_OID`, applied as
  NCBI SeqDB applies them: the same sequences searched, the same search space
  (scanned totals), the same deflines in the report (only the listed ids'), and
  the same errors and warnings. Text and binary lists (`blastdb_aliastool`) are
  read. Taxids are expanded to their descendants with NCBI's
  `taxonomy4blast.sqlite3` (read by a small built-in reader); taxid filtering
  needs version 5 databases, as in NCBI BLAST+.
* Search options: tasks, word size, thresholds, scoring and gap costs, matrices,
  composition-based statistics, DUST and SEG, soft/hard masking, strands, genetic
  codes, `-evalue`, `-max_target_seqs`, `-max_hsps`, `-perc_identity`,
  `-qcov_hsp_perc`, `-sum_stats`, `-lcase_masking`, the hit filters `-culling_limit`,
  `-best_hit_overhang`, `-best_hit_score_edge` and `-subject_besthit`, `-num_threads`
  and `-mt_mode`. With threads,
  `-mt_mode 0` (the default) chooses like NCBI BLAST+: a large query file and a
  small database give each thread whole query batches (`-mt_mode 1`), otherwise the
  threads share the database (`-mt_mode 2`).
* FASTA subjects: `-subject` (with `-subject_loc`) searches the sequences of a
  FASTA file instead of a database, as NCBI BLAST+ does: they are searched as a
  small database (the same statistics and e-values), with their lower-case
  letters masked under `-lcase_masking`. As in NCBI BLAST+, `-num_threads` is
  ignored with `-subject`, and tblastn/tblastx translate the subjects with
  genetic code 1 whatever `-db_gencode` says (the alignments are shown with
  `-db_gencode`).

## Not supported

* Output formats 1-4, 8, 9, 11-14, 16-18: query-anchored, ASN.1, XML2, multi-file
  JSON, SAM; HTML (`-html`).
* `-query_loc`, `-entrez_query`, `-import_search_strategy`.
* `-remote`, PSI-BLAST, RPS-BLAST, masking databases, `-parse_deflines` (FASTA ids are kept as text:
  `Query_1`, `Subject_1` and the deflines, as NCBI does without it).
* Alias-file keys `TILIST`, `SIDLIST`, `MEMB_BIT` and a nonzero `OID_MASK_TYPE`
  (cblast stops with an error).
* `blastdbcmd`: `-ipg`, `-metadata`, masks (`-mask_sequence_with`, `%m` prints
  `none`), `-list`, ASN.1 output (`%b`, `%d`).

## Accuracy

`make check` (`tests/check.sh`) runs the cases in `tests/cases.txt` on the small
data in `tests/data` and compares the output with `tests/expected`, the output
of NCBI BLAST+ 2.17.0 for the same commands (`tests/make_expected.sh`). It
covers every program and output format, `blastdbcmd`, and threads; it needs
only a POSIX shell, and CI runs it on Linux, macOS and Windows.

`make compare REF_BIN=/path/to/ncbi-blast-2.17.0+/bin` (`tests/run_tests.sh`,
needs bash and python3) generates larger synthetic data and compares the output
of every program with NCBI BLAST+ binaries. The comparison covers default and
non-default tasks, composition-based statistics modes, matrices, masking options,
strands, genetic codes, the hit filters (culling, best hit, subject best hit),
taxonomy names (a generated taxdb, several taxids per sequence), gi, seqid and
taxid lists and filtering alias files,
4 threads in both `-mt_mode` splits, NCBI-built (v5) and cblast-built (v4)
databases, multi-volume databases, every tabular field, and the pairwise, XML and
JSON output of every program.

With BLAST+ 2.17.0, 126 of 127 comparisons are byte-identical (the other is the
query splitting difference below). `makeblastdb` output
is byte-identical to `makeblastdb -blastdb_version 4` apart from the creation date,
including the id index files written with `-parse_seqids` (`.?si/.?sd` strings,
`.?ni/.?nd` gis, `.?og` OID to gi), so NCBI tools can look up ids in cblast
databases (`blastdbcmd -entry`, `-seqidlist`). cblast does not write the
`.?js` JSON metadata file, which BLAST does not need.
`tests/compare_dbcmd.sh` runs 762 `blastdbcmd` comparisons (info, export, ranges,
strands, output fields, about 60 id forms on version 4 and 5 databases, multi-volume
databases, batch files); all are identical, stdout and exit status.
`tests/compare_lists.sh` runs 646 comparisons of restricted searches and
databases (gi, seqid and taxid lists, positive and negative, text and binary;
filtering alias files, nested and combined with lists and other databases;
`blastdbcmd -tax_info` and `-taxids`; error cases) on version 4 and 5, protein
and nucleotide, single- and multi-volume databases; stdout, stderr and the exit
status are identical (apart from the path of NCBI's source file in exception
messages).

Known differences:

* **Query splitting.** NCBI splits a single query longer than the program's chunk
  size and searches the pieces separately. cblast searches the whole query.
  Chunk sizes:

  | program   | chunk size      |
  |-----------|-----------------|
  | blastx    | 10 kb           |
  | tblastx   | 10 kb           |
  | blastp    | 10,000 residues |
  | tblastn   | 20,000 residues |
  | blastn    | 1 Mb            |
  | megablast | 5 Mb            |

  On real data (Swiss-Prot, *E. coli*, *Salmonella* and *Pseudomonas* genomes)
  long tblastx, tblastn, blastn and megablast queries (up to 6.3 Mb) gave
  identical output. blastx (12-100 kb of *E. coli* against Swiss-Prot) and
  blastp (the 12 longest Swiss-Prot proteins) differed: a few bit scores by up
  to 3, and extra HSPs from cblast, nearly all weak (e >= 1e-3) and all
  for subjects NCBI also reports. Splitting can also lose alignments that cross
  a piece boundary: for mouse against human titin, NCBI misses the
  1-10,775 alignment (18,842 bits) that cblast reports, and shows
  fragments of it instead.
* **Non-ASCII titles in XML.** NCBI BLAST+ cannot write a title with non-ASCII
  characters to `-outfmt 5` (it stops with a conversion error and leaves the XML
  unfinished). cblast writes such characters as character references (`&#xE9;`).
* **Hit filters with threads sharing the database.** With `-culling_limit` or
  `-best_hit_*` and `-mt_mode 2`, the filter sees the HSPs in the order the
  threads find them, so the results can vary from run to run; NCBI BLAST+ varies
  too. `-mt_mode 1` and single-threaded searches give fixed results.
* **Error messages.** A database that is not found, a conflict between options
  and a broken alias file opened without `-dbtype` give cblast's own messages
  (NCBI prints its usage text or tries the other molecule type first).
* **Bare accessions with `-parse_seqids`.** A bare GenBank/EMBL/DDBJ accession such
  as `>AB123456.1` is stored as a local id. NCBI classifies it as `dbj|AB123456.1|`
  using its accession table. RefSeq accessions (`NM_...`, `NP_...`, `NZ_...`, ...)
  and prefixed ids (`gb|...`, `emb|...`, `sp|...`) are handled as in NCBI.

## License

CBLAST's own code is under the MIT license (`LICENSE`). It includes the NCBI
BLAST+ 2.17.0 sources in `ncbi/`, a "United States Government Work" in the
public domain, and one small file (`boost_erf.c`) under the Boost Software
License; see `NOTICE` for these notices. The changes made to the NCBI sources are listed in
`ncbi/MODIFICATIONS.md`.

If you use CBLAST in published work, please also cite BLAST+:
Camacho C. et al. BLAST+: architecture and applications.
*BMC Bioinformatics* 10:421 (2009).
