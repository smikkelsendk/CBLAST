/* cblast: symmetric DUST (port of NCBI CSymDustMasker) */
#ifndef CBLAST_DUST_H
#define CBLAST_DUST_H

#include <stdint.h>

typedef struct {
    uint32_t from, to; /* inclusive, 0-based */
} DustRange;

typedef struct {
    DustRange* r;
    int n, cap;
} DustMasks;

/* seq: uppercase IUPAC nucleotide letters */
void dust_sequence(const char* seq, uint32_t len, int level, int window, int linker,
                   DustMasks* out);
void dust_add(DustMasks* m, uint32_t from, uint32_t to);
void dust_free(DustMasks* m);

#endif
