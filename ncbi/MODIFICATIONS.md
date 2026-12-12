# Changes to the NCBI BLAST+ 2.17.0 core

The files under `ncbi/` are the NCBI sources (`algo/blast/core`,
`algo/blast/composition_adjustment`, the score matrix table) with the small
changes below. Each is marked with a `cblast:` comment and none changes
search results: the comparison tests against NCBI BLAST+ 2.17.0 give the
same output before and after.

## 1. Query offset to context table (speed)

`BSearchContextInfo()` maps a position in the concatenated queries to its
query context. It runs for every two-hit extension in the protein word
finders and the nucleotide extension code, and cost about 10% of a blastp
search with 40 queries (two integer divisions and a binary search per call).

* `blast_query_info.h`: `BlastQueryInfo` has two new fields,
  `context_map` and `context_map_len`, and a new function
  `BlastQueryInfoBuildContextMap()`.
* `blast_query_info.c`: `BlastQueryInfoBuildContextMap()` fills the table by
  calling the original binary search (now `s_BSearchContextInfo()`) for every
  offset, so its answers are the same by construction. `BSearchContextInfo()`
  reads the table when it is set, and searches as before otherwise.
  `BlastQueryInfoFree()` frees it and `BlastQueryInfoDup()` copies it.
* The table is built only for more than 8 contexts (fewer: the search is
  already cheap) and up to 2^23 offsets (32 MB; each search thread holds a
  copy).
* `blast_traceback.c`: the shallow `BlastQueryInfo` copy made for RPS-BLAST
  clears the table, which would not match its contexts.
* `src/search.c` builds the table after `BLAST_MainSetUp()`; the search
  threads only read it.

Effect: blastp -9%, tblastn -5% (40 queries against 30 M residues / 20 Mb).

## 2. Signed shift overflow (correctness)

UndefinedBehaviorSanitizer reported left shifts that overflow `int`: a byte
of packed nucleotides shifted left by 24 (`s[0] << 24`, the byte is promoted
to signed `int`), and the 2-bit packing loop in `BLAST_PackDNA`. The results
were masked or truncated afterwards, so GCC (which defines these shifts as
two's complement) computed the intended values; the C standard leaves them
undefined and another compiler need not.

* `blast_nascan.c`, `na_ungapped.c`: `(Uint4)s[0] << 24`.
* `blast_nascan.c`: `init_index`, into which the scanners shift one byte
  after another (`init_index << 8 | s[i]`), is `Uint4`.
* `blast_util.c`: `curr_letter` is `Uint4`.

With these changes the test suite runs clean under AddressSanitizer and
UndefinedBehaviorSanitizer.

## 3. Greedy alignment: 8 bases per comparison (speed)

`s_FindFirstMismatch()` (`greedy_align.c`) counts the matching bases from a
starting point, one base per loop iteration. For unpacked sequences
(`rem == 4`, both directions) it now first compares 8 bytes at a time: a byte
is "bad" when the query base is ambiguous (>= 4) or differs from the subject
base, which is exactly the condition that ends the byte loop, and the first
bad byte is found with count-trailing/leading-zeros. The byte loop then
continues from that position and stops where it stopped before, so the
fence-sentry check that follows is unchanged. Little-endian GCC/Clang
targets only; elsewhere the byte loop runs as before.

Effect: megablast, human mRNAs against GRCh38, -10%.

## 4. HSP linking: skip HSPs that cannot join the set (speed)

`s_BlastUnevenGapLinkHSPs()` (`link_hsps.c`, tblastn and blastx sum
statistics) tries every HSP whose query range is near the current set and
calls `s_LinkedHSPSetsAdmissible()`, which walks to the head of the other
set, merges the two sets (with a `malloc`) and checks the order of every
neighbouring pair. Against a chromosome nearly every pair of a query's HSPs
is tried. In an admissible set the subject offsets increase and neighbours
are at most `gap_s` (the longest intron for tblastn) apart, so an unlinked
HSP that lies more than `gap_s` beyond the current set's subject extent
always fails the check. Such HSPs are now skipped before the call. The
extent is taken from the set's members once per set.

Effect: tblastn of mouse proteins against GRCh38 -20%, fly proteins -8%.

## 5. Discontiguous megablast scan (speed)

* `blast_nalookup.h`, `blast_nalookup.c`: `BlastMBLookupTable` has three new
  fields (`occ`, `occ_rank`, `occ_first`), a copy of `hashtable` that fits
  in cache: one bit per entry that is non-zero, the number of set bits
  before each 64-bit block, and the non-zero entries in index order.
  `s_MBLookupBuildCompact()` builds it when the table is complete;
  `BlastMBLookupTableDestruct()` frees it. On allocation failure it stays
  unset and the plain table is used.
* `blast_nascan.c`: `s_BlastMBLookupRetrieve()` reads the first query
  offset from the copy, which holds the same values (a 16 MB table for
  11-letter words otherwise costs a cache miss per hit).
* `blast_nascan.c`: `s_MB_DiscWordScanSubject_11_18_1_bmi2()`, a copy of the
  scan for the default dc-megablast template (11 of 18, coding) that
  gathers each word index with one BMI2 `pext` instead of seven mask and
  shift terms. The four masks are exactly the bits those terms select, in
  the same order, so the index is the same (also checked on 2 x 10^8
  random inputs). It is chosen at run time on x86-64 CPUs with BMI2,
  except AMD before Zen 3 (families 15h-17h), where `pext` is microcoded
  and slow (`s_FastPext()`).

Effect: dc-megablast, mouse mRNAs against GRCh38, -34% (1.55 -> 1.02 s).

Changes 3-5 were checked with the comparison tests, under AddressSanitizer
and UndefinedBehaviorSanitizer, and on GRCh38 (megablast, dc-megablast,
blastn, tblastn) and Swiss-Prot (blastp, blastx) with all tabular fields
including `qseq`, `sseq` and `btop`: identical to NCBI BLAST+ 2.17.0.

## 6. Threads without OpenMP (portability)

NCBI BLAST+ runs two loops of the core in parallel with OpenMP. OpenMP needs
compiler support and a runtime library (libgomp, libomp), which Apple's clang
and many other toolchains do not provide. CBLAST runs these loops with its own
small thread layer (`include/cblast/cb_thread.h`, `src/shim/cb_thread.c`:
POSIX threads, or the Windows API) and builds without `-fopenmp`.

* `blast_traceback.c`: the body of the `parallel for` over HSP batches in
  `BLAST_ComputeTraceback_MT()` is now the function `s_TracebackBatch()`,
  with the loop's shared variables in `STracebackLoop`, run by
  `cb_parallel_for()`. Each batch writes only its own result slot, so the
  order in which threads take batches (OpenMP: `schedule(guided)`) does not
  matter. `critical(retval)` and `critical(tback_gen_code)` are process-wide
  locks (`cb_critical_enter/leave`), and `has_been_interrupted` is read under
  the `retval` lock (OpenMP: `flush`).
* `blast_kappa.c`: likewise the `parallel` region with its
  `for schedule(static)` in `Blast_RedoAlignmentCore_MT()` is
  `s_RedoAlignMatch()` with `SRedoAlignLoop`. Here the split matters: the
  early termination test reads the heap of the thread that runs the match, so
  `cb_parallel_for()` gives each thread the same contiguous block of matches
  as libgomp's `schedule(static)` (`gomp_iter_static_next`), and multithreaded
  results stay identical to NCBI BLAST+'s. `actual_num_threads` is the
  requested number of threads (it was 1 unless `_OPENMP` was defined).
* `blast_nalookup.c`: the `parallel for` that counts database words for the
  read-mapping hash table runs in one thread; CBLAST does not do read mapping.
* `src/shim/mt_lock.c` (the `MT_LOCK` of the HSP stream) uses the same layer.

Checked with the comparison tests with 2, 3, 4 and 8 threads (`-mt_mode 2`,
which runs these loops in parallel) for blastp, blastp with
`-max_target_seqs 5`, blastx, tblastn, blastn and tblastx: identical to NCBI
BLAST+ 2.17.0, and as fast as the OpenMP build.

## 7. Unused code removed

* `ncbi_erf.c` (`BLAST_Erf`, `BLAST_ErfC`, from fdlibm), which `ncbi_math.c`
  included, is removed with its declarations in `ncbi_math.h`: nothing calls
  these functions. E-values use `ErfC()` from `boost_erf.c`, which is kept.

## 8. The same qsort on every platform (portability)

`include/algo/blast/core/ncbi_std.h` includes `cblast/cb_qsort.h`, which
makes every `qsort()` of the core a call to `cb_qsort()`
(`src/shim/cb_qsort.c`). Several comparison functions of the core return 0
for different items (HSPs with equal scores, for example), and the order of
such items decides, among other things, the seed a gapped alignment is
started from and so where its gaps are placed. NCBI BLAST+ is released built
against glibc, whose `qsort` is a merge sort; the C libraries of Windows and
macOS sort differently. With them, dc-megablast placed the gaps of an
alignment differently from NCBI (same score and ends). `cb_qsort` follows
glibc's algorithm (`msort_with_tmp`: top-down, the left item first when two
are equal), so it makes the same comparisons and gives the same order on
every platform; on 60,000 random arrays, with ties, 64-byte items and a
comparison that is not transitive, its order was the same as glibc's.

The Windows thread layer also starts each thread with the floating-point
state (x87 control word, SSE control bits) of the thread that creates it.
Windows starts threads with x87 53-bit precision, while the MinGW-w64
start-up code gives the main thread 64-bit precision; MinGW's `exp`, `log`
and `pow` use the x87 unit, so e-values differed in the last bit between
threads, and with them the order of hits with equal e-values.

Both were found by running the Windows build under Wine; with them, its
output, with 1 to 8 threads, is identical to the Linux build's.
