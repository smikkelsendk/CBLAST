/* cblast: port of the NCBI C++ Toolkit's CRandom lagged-Fibonacci
 * generator (util/random_gen.cpp). makeblastdb and DUST both draw from it,
 * so reproducing it exactly keeps databases and masks byte-identical. */
#ifndef CBLAST_NCBI_RANDOM_H
#define CBLAST_NCBI_RANDOM_H

#include <stdint.h>

typedef struct {
    uint32_t state[33];
    int rj, rk;
} NcbiRandom;

void     ncbi_random_reset(NcbiRandom* r);              /* CRandom() */
void     ncbi_random_seed(NcbiRandom* r, uint32_t seed); /* CRandom(seed) */
uint32_t ncbi_random_get(NcbiRandom* r);                 /* GetRand() */

#endif
