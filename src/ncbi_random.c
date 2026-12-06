/* cblast: port of NCBI CRandom (lagged Fibonacci generator) */
#include "ncbi_random.h"

enum { kStateSize = 33, kStateOffset = 12 };

static const uint32_t kInitialState[kStateSize] = {
    0xd53f1852, 0xdfc78b83, 0x4f256096, 0xe643df7,  0x82c359bf, 0xc7794dfa,
    0xd5e9ffaa, 0x2c8cb64a, 0x2f07b334, 0xad5a7eb5, 0x96dc0cde, 0x6fc24589,
    0xa5853646, 0xe71576e2, 0xdae30df,  0xb09ce711, 0x5e56ef87, 0x4b4b0082,
    0x6f4f340e, 0xc5bb17e8, 0xd788d765, 0x67498087, 0x9d7aba26, 0x261351d4,
    0x411ee7ea, 0x393a263,  0x2c5a5835, 0xc115fcd8, 0x25e9132c, 0xd0c6e906,
    0xc2bc5b2d, 0x6c065c98, 0x6e37bd55};

static uint32_t rand32(NcbiRandom* r)
{
    uint32_t v = r->state[r->rk] + r->state[r->rj--];
    r->state[r->rk--] = v;
    if (r->rk < 0)
        r->rk = kStateSize - 1;
    else if (r->rj < 0)
        r->rj = kStateSize - 1;
    return v;
}

uint32_t ncbi_random_get(NcbiRandom* r)
{
    return rand32(r) >> 1;
}

void ncbi_random_reset(NcbiRandom* r)
{
    for (int i = 0; i < kStateSize; i++) r->state[i] = kInitialState[i];
    r->rj = kStateOffset;
    r->rk = kStateSize - 1;
}

void ncbi_random_seed(NcbiRandom* r, uint32_t seed)
{
    r->state[0] = seed;
    for (int i = 1; i < kStateSize; i++)
        r->state[i] = 1103515245u * r->state[i - 1] + 12345u;
    r->rj = kStateOffset;
    r->rk = kStateSize - 1;
    for (int i = 0; i < 10 * kStateSize; i++) ncbi_random_get(r);
}
