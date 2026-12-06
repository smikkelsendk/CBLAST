/* cblast: glibc's qsort algorithm on every platform (see cb_qsort.h).
 *
 * Written for CBLAST after the algorithm of glibc's msort_with_tmp: split
 * n items into n/2 and n - n/2, sort both halves, merge them taking the left
 * item unless the right one is strictly smaller. glibc sorts large items
 * through an array of pointers with the same comparisons; that gives the
 * same order, so it is not repeated here. */
#define CB_QSORT_IMPL
#include <cblast/cb_qsort.h>

#include <string.h>

typedef int (*CbCmp)(const void*, const void*);

static void s_MergeSort(char* b, size_t n, size_t size, CbCmp cmp, char* tmp)
{
    if (n <= 1) return;
    size_t n1 = n / 2;
    size_t n2 = n - n1;
    char* b1 = b;
    char* b2 = b + n1 * size;
    s_MergeSort(b1, n1, size, cmp, tmp);
    s_MergeSort(b2, n2, size, cmp, tmp);

    char* t = tmp;
    while (n1 > 0 && n2 > 0) {
        if (cmp(b1, b2) <= 0) {
            memcpy(t, b1, size);
            b1 += size;
            n1--;
        } else {
            memcpy(t, b2, size);
            b2 += size;
            n2--;
        }
        t += size;
    }
    /* the rest of the right half is already in place */
    if (n1 > 0) memcpy(t, b1, n1 * size);
    memcpy(b, tmp, (n - n2) * size);
}

void cb_qsort(void* base, size_t n, size_t size, CbCmp cmp)
{
    if (n <= 1 || size == 0) return;
    char stack_tmp[1024];
    char* tmp = n * size <= sizeof stack_tmp ? stack_tmp : (char*)malloc(n * size);
    if (!tmp) abort();
    s_MergeSort((char*)base, n, size, cmp, tmp);
    if (tmp != stack_tmp) free(tmp);
}
