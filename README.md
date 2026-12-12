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
database files with the same contents as NCBI BLAST+ 2.17.0's (byte-identical
apart from the LMDB files of version 5; see "Accuracy").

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
    makeblastdb -in "db1 db2" -input_type blastdb -dbtype prot -out merged -title M   # from BLAST databases
    makeblastdb -in prot.fa -dbtype prot -out mydb -parse_seqids -taxid_map taxids.txt  # a taxid per sequence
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
  databases and `.pal`/`.nal` alias files). `makeblastdb` writes version 5 by
  default, as NCBI does, which taxid filtering (`-taxids`, `-taxidlist`) needs;
  `-blastdb_version 4` writes version 4, which every BLAST+ version reads.
  The LMDB files of version 5 (`.pdb`/`.ndb` accession table, `.ptf` taxid
  index) are written by a small built-in writer.
* FASTA input (`makeblastdb -in`, `-query`, `-subject`; `-` or a left-out
  `-query` reads standard input) is read as NCBI reads it: lines may end in
  LF, CRLF or CR; lines starting with `!`, `#` or `;` are comments, as is the
  rest of a line after `;`; characters that are not residues are left out
  (with a warning), not replaced; makeblastdb refuses sequence data before the
  first `>` line. Gzip-compressed files are decompressed (recognized by their
  content, not the name); bzip2, xz and zstd files give an error, so
  decompress those first (NCBI's makeblastdb reads `.bz2` and `.zst` too).
* `makeblastdb -taxid_map FILE` gives each sequence its own taxid, for taxid
  filtering (`-taxids`, `-taxidlist`): one `ID TAXID` line per id, the ids
  written as in the deflines or without version (`NP_000001`, `P12345`,
  `5XY4_A`, a gi number, a local id). Ids are matched as NCBI matches them;
  a sequence whose ids are not in the map gets taxid 0. It needs
  `-parse_seqids` for FASTA input, and cannot be combined with `-taxid`.
* `makeblastdb -in` takes one or more names separated by spaces; a name in
  double quotes may contain spaces (`-in '"/my dir/a.fa" b.fa'`), as in NCBI.
  With no `-title` the title is `-in` as given, quotes included, as in NCBI.
* `makeblastdb -input_type`: `fasta` (the default) or `blastdb`, which builds a
  database from one or more existing ones (version 4 or 5, alias files with
  their filters applied), for example to merge databases or turn a version 5
  database into a version 4 one (`-blastdb_version 4`) or the other way. Sequences are copied as stored, deflines
  are kept (with `-taxid` replacing their taxids), ids are always indexed and
  the title defaults to the source's; `-randomize` shuffles the sequence order.
  The ASN.1 input types (`asn1_bin`, `asn1_txt`) are not supported, and neither
  are masking data and columns of the source database, which NCBI copies.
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
  and `-mt_mode`. Each program takes the options NCBI's takes (so not
  `-sum_stats` in blastp, nor gap costs and gapped X-dropoffs in tblastx, which
  is ungapped). With threads,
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
* `makeblastdb`: masking data (`-mask_data`, `-mask_id`, `-mask_desc`,
  `-gi_mask`, `-gi_mask_name`; the searches do not use database masks),
  `-oid_masks`, `-hash_index`, `-metadata_output_prefix` (the `.?js` file),
  `-logfile`.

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
4 threads in both `-mt_mode` splits, NCBI-built (v5) and cblast-built (v5 and v4)
databases, multi-volume databases, every tabular field, and the pairwise, XML and
JSON output of every program.

With BLAST+ 2.17.0, 170 of 171 comparisons are byte-identical (the other is the
query splitting difference below). `makeblastdb` output
is byte-identical to NCBI's for the same `-blastdb_version` apart from the creation
date: the sequence and header files, the id index files written with `-parse_seqids`
(version 4: `.?si/.?sd` strings; both: `.?ni/.?nd` gis, `.?og` OID to gi) and the
version 5 tables `.?os` (OID to ids), `.?ot` (OID to taxids) and `.?to` (taxid to
OIDs). The version 5 LMDB files (`.?db` accession table and volume list, `.?tf`
taxid index) hold the same keys and values as NCBI's (compared with
`tests/lmdbdump.py`) in a different page layout; NCBI's tools read them and find
the same sequences (`blastdbcmd -entry`, `-taxids`, `-seqidlist`, `-taxidlist`).
cblast does not write the `.?js` JSON metadata file, which BLAST does not need.
`tests/compare_dbcmd.sh` runs 1057 `blastdbcmd` comparisons (info, export, ranges,
strands, output fields, about 60 id forms on version 4 and 5 databases, multi-volume
databases, batch files); all are identical, stdout and exit status.
`tests/compare_lists.sh` runs 785 comparisons of restricted searches and
databases (gi, seqid and taxid lists, positive and negative, text and binary;
filtering alias files, nested and combined with lists and other databases;
`blastdbcmd -tax_info` and `-taxids`; error cases) on version 4 and 5, protein
and nucleotide, single- and multi-volume databases, NCBI- and cblast-built;
stdout, stderr and the exit status are identical (apart from the path of NCBI's
source file in exception messages). It also checks that NCBI's programs give
the same results on cblast-built version 5 databases as on NCBI-built ones, and
cblast's warning and error for gi entries in a version 5 seqid list (below).
`tests/compare_input_type.sh` runs 79 comparisons of `makeblastdb -input_type
blastdb` (NCBI- and cblast-built version 4 and 5 sources, several at once,
volumes, `-taxid`, filtering alias files, error cases; quoted `-in` names and
several FASTA files), each writing version 4 and version 5; the files written are
the same as NCBI's as described above. In 10 more cases NCBI stops writing
version 5 because a record has only a gi (below), and cblast writes it.
`tests/compare_inputs.sh` runs 55 checks of FASTA input edge cases (gzip in
every deflate mode and multi-member, CR and CRLF line ends, comment lines,
invalid residues in databases, queries and subjects of every program, input
without a defline, standard input) and of `makeblastdb -taxid_map` files
against NCBI, and of the differences listed below.
`tests/compare_params.sh` runs 547 comparisons of every search option of every
search program, each with one or two values other than the default, in the
pairwise and a tabular report (output limits and hit filters, scoring and gap
costs, matrices, word sizes and thresholds, X-dropoffs, SEG, DUST and masking,
composition-based statistics, genetic codes, strands, tasks, threads, `-subject`
and `-subject_loc`, `-out`, gi, seqid and taxid lists); stdout, stderr and the
exit status are identical. Where both refuse the options (an option the
program does not have, a combination the search engine rejects) the exit
status is compared, not the wording of the error.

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
* **Output with `-mt_mode 1`.** NCBI BLAST+ gives each query batch its own
  formatter, so with `-mt_mode 1` (which `-mt_mode 0`, the default, also picks for
  a large query file and a small database) it writes one complete report per
  batch: several XML (`-outfmt 5`) or JSON (`-outfmt 15`) documents in one file,
  which XML and JSON parsers reject, repeated headers and query numbers starting
  again at 1 in `-outfmt 0`, and a "BLAST processed" line per batch in
  `-outfmt 7`. cblast writes one report, byte-identical to its (and NCBI's)
  `-mt_mode 2` and single-threaded output. Warnings are still tagged with the
  batch's queries (`[Query 1-25]`), as in NCBI.
* **Gzipped queries and subjects.** NCBI BLAST+ reads a gzipped `-query` or
  `-subject` file as text and stops with an error; cblast decompresses it, as
  makeblastdb does.
* **Byte order mark.** A UTF-8 byte order mark at the start of a FASTA file
  (Windows editors write one) is skipped. NCBI's makeblastdb refuses such a
  file, and its searches read the mark as residues.
* **Empty query file.** NCBI BLAST+ warns "Query is Empty!" and writes no
  output at all, not even with `-outfmt 5` or `15`. cblast warns the same and
  writes a report with no results (valid XML and JSON documents).
* **Missing list files and bad taxids.** For a `-gilist`, `-seqidlist` or
  `-taxidlist` file (or an alias file's list) that does not exist, and for a
  `blastdbcmd -taxids` value that is not a number, NCBI BLAST+ exits with
  status 255 and an internal C++ exception dump that does not name the file.
  cblast names it in a plain error and exits with status 1.
* **`-db` paths with spaces.** NCBI splits `-db` at spaces, so a path with a
  space works only in quotes (`-db '"/my dir/db"'`). cblast does the same, but
  when the parts are not all databases and the whole value is one, it uses
  the whole value.
* **Quoted `-out`, and spaces in it.** NCBI `makeblastdb` uses `-out` as given:
  `-out '"/tmp/db"'` makes files whose names contain the quotes and then fails,
  and a name with a space is refused. cblast removes quotes around the whole
  name and accepts spaces (search such a database with `-db '"/my dir/db"'`).
* **Version 5 databases from `makeblastdb`.** The `.?os` table covers every
  sequence (NCBI's ends at the last one with an id other than a gi). A record
  whose only id is a gi (`>gi|123`) is stored; NCBI's makeblastdb 2.17.0 stops
  with "Input id list not in ascending oid order". An id longer than 511 bytes
  (the LMDB key limit) is an error in version 5; use `-blastdb_version 4`.
* **gi entries in a seqid list on a version 5 database.** A version 5
  accession table has no gis, so NCBI drops `gi|N` entries of a `-seqidlist`
  without a word, and a list of gis only then searches the whole database.
  cblast drops them too but warns, pointing to `-gilist`, and stops with an
  error when no entry is left. On version 4 databases gi entries are looked up,
  in both.
* **Lower-case ids on version 5 databases in `blastdbcmd`.** NCBI's
  `blastdbcmd -entry`/`-entry_batch` does not find some ids written in lower
  case on version 5 databases (`1abc_b1`, `np_9.2`), though it finds them on
  version 4. cblast finds them on both.
* **`makeblastdb -taxid_map` files.** NCBI reads a line only when exactly one
  space or tab separates the id from the taxid, ignores other lines without a
  word (so `ID  9606` with two spaces gives taxid 0), crashes on a line of
  only spaces, does not end a line at a lone CR, and stops with an internal
  exception dump on a taxid that is not a number. cblast reads fields
  separated by any number of spaces and tabs, skips blank lines, ends lines at
  CR, LF or CRLF, warns about lines without two fields, and names the file and
  line of a bad number. With `-input_type blastdb` cblast does not need
  `-parse_seqids` (the ids are always parsed). A map that matches no sequence
  gives a warning (NCBI prints "Error" and also exits with status 0).
* **Bare accessions with `-parse_seqids`.** A bare GenBank/EMBL/DDBJ accession such
  as `>AB123456.1` is stored as a local id. NCBI classifies it as `dbj|AB123456.1|`
  using its accession table. RefSeq accessions (`NM_...`, `NP_...`, `NZ_...`, ...)
  and prefixed ids (`gb|...`, `emb|...`, `sp|...`) are handled as in NCBI.

## Performance

Real data, against NCBI BLAST+ 2.17.0 (the static build), on an Intel
i9-13900K (Linux); the median of 3 runs, and the peak memory. The searches use
the same NCBI-built version 5 databases, and every run wrote the same output as
NCBI's (`bench/prepare.sh` fetches the data, `bench/run.sh` runs it).

| | NCBI BLAST+ | cblast | memory NCBI / cblast |
|---|---:|---:|---:|
| makeblastdb Swiss-Prot (576,073 proteins) | 3.8 s | 0.6 s | 27 / 28 MB |
| makeblastdb Swiss-Prot -parse_seqids | 4.6 s | 1.0 s | 103 / 225 MB |
| makeblastdb Swiss-Prot -parse_seqids -taxid_map | 5.4 s | 1.5 s | 151 / 246 MB |
| makeblastdb Swiss-Prot -parse_seqids, version 4 | 5.2 s | 1.2 s | 198 / 248 MB |
| makeblastdb 12 bacterial genomes (43 Mb) -parse_seqids | 0.6 s | 0.1 s | 37 / 16 MB |
| makeblastdb human chr21 + chr22 (97 Mb) | 0.9 s | 0.2 s | 230 / 111 MB |
| start-up (blastp, 1 protein against itself) | 0.5 s | 0.0 s | 23 / 4 MB |
| blastp 200 proteins vs Swiss-Prot, 1 thread | 252.1 s | 222.5 s | 402 / 295 MB |
| blastp 200 proteins vs Swiss-Prot, 8 threads | 38.0 s | 32.9 s | 426 / 291 MB |
| blastx 100 x 1.5 kb of E. coli vs Swiss-Prot, 8 threads | 38.2 s | 37.0 s | 295 / 258 MB |
| tblastn 1000 proteins vs 12 genomes, 8 threads | 11.9 s | 10.2 s | 344 / 156 MB |
| tblastx 60 x 2 kb of E. coli vs 12 genomes, 8 threads | 13.5 s | 12.7 s | 243 / 188 MB |
| megablast 12 genomes vs 12 genomes, 8 threads | 3.3 s | 3.0 s | 867 / 1049 MB |
| dc-megablast E. coli genome vs 12 genomes, 8 threads | 22.1 s | 20.6 s | 598 / 574 MB |
| blastn 3000 x 1 kb of E. coli vs 12 genomes, 8 threads | 6.7 s | 6.1 s | 179 / 85 MB |
| megablast 12 human mRNAs vs chr21 + chr22, 8 threads | 2.4 s | 1.4 s | 208 / 98 MB |

The search engine is NCBI's, so the searches themselves take about as long;
cblast saves NCBI's start-up (about half a second per run, which dominates
small searches) and some of the time around the engine: database reading,
formatting, threads. makeblastdb is 3 to 6 times faster. With `-parse_seqids`
it holds the id tables in memory to sort them, which takes about twice
NCBI's memory.

## License

CBLAST's own code is under the MIT license (`LICENSE`). It includes the NCBI
BLAST+ 2.17.0 sources in `ncbi/`, a "United States Government Work" in the
public domain, and one small file (`boost_erf.c`) under the Boost Software
License; see `NOTICE` for these notices. The changes made to the NCBI sources are listed in
`ncbi/MODIFICATIONS.md`.

If you use CBLAST in published work, please also cite BLAST+:
Camacho C. et al. BLAST+: architecture and applications.
*BMC Bioinformatics* 10:421 (2009).
