/* cblast: one qsort for every platform.
 *
 * The NCBI core sorts with comparison functions that can return 0 for items
 * that differ (equal scores or e-values), and which of them comes first then
 * decides, for example, the seed a gapped alignment starts from, and so where
 * its gaps are placed. NCBI BLAST+ is released built against glibc, whose
 * qsort is a merge sort; the C libraries of Windows and macOS sort
 * differently and give other alignments. cb_qsort is glibc's algorithm
 * (msort_with_tmp: top-down, the left item first when equal), so it makes the
 * same comparisons and gives the same order on every platform. */
#ifndef CBLAST_CB_QSORT_H
#define CBLAST_CB_QSORT_H

#include <stddef.h>
#include <stdlib.h>

#ifdef __cplusplus
extern "C" {
#endif

void cb_qsort(void* base, size_t n, size_t size,
              int (*cmp)(const void*, const void*));

#ifdef __cplusplus
}
#endif

#ifndef CB_QSORT_IMPL
#  undef qsort
#  define qsort cb_qsort
#endif

#endif
