/* cblast: streaming gzip decompression (RFC 1952 members holding RFC 1951
 * deflate data), so FASTA input may be gzipped without an external zlib.
 *
 * Concatenated members (as gzip -c a b, or bgzip, writes them) are read one
 * after the other; data after the last member that is not a gzip member is
 * ignored, as gzip does. Every member's CRC-32 and length are checked.
 */
#include "gzip.h"
#include "util.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { kInBuf = 1 << 16, kWindow = 1 << 15, kFastBits = 10 };

typedef struct {
    uint16_t fast[1 << kFastBits]; /* sym | len << 9; 0: longer code */
    uint16_t count[16];
    uint16_t symbol[288];
} Huff;

enum { ST_MEMBER, ST_BLOCK, ST_STORED, ST_CODES, ST_TRAILER, ST_DONE };

struct GzReader {
    FILE* f;
    const char* name;
    unsigned char in[kInBuf];
    size_t ipos, ilen;
    int in_eof;
    uint64_t bits;
    int nbits;
    int pad;               /* zero bytes added past the end of the input */
    int state, final;
    uint32_t stored_left;
    int copy_len, copy_dist;
    unsigned char window[kWindow];
    uint32_t wpos;         /* total output, the window is wpos % kWindow */
    uint32_t crc, size;
    Huff lit, dist;
};

static uint32_t g_crc_table[256];

static void crc_init(void)
{
    if (g_crc_table[1]) return;
    for (uint32_t n = 0; n < 256; n++) {
        uint32_t c = n;
        for (int k = 0; k < 8; k++) c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1;
        g_crc_table[n] = c;
    }
}

static void corrupt(GzReader* g, const char* what)
{
    die("'%s': corrupt or truncated gzip data (%s)", g->name, what);
}

/* next input byte, -1 at the end */
static int in_byte(GzReader* g)
{
    if (g->ipos == g->ilen) {
        if (g->in_eof) return -1;
        g->ilen = fread(g->in, 1, kInBuf, g->f);
        g->ipos = 0;
        if (g->ilen == 0) {
            g->in_eof = 1;
            return -1;
        }
    }
    return g->in[g->ipos++];
}

static void need(GzReader* g, int n)
{
    while (g->nbits < n) {
        int c = in_byte(g);
        if (c < 0) { /* pad with zeros; an error only if they are used */
            c = 0;
            g->pad++;
        }
        g->bits |= (uint64_t)c << g->nbits;
        g->nbits += 8;
    }
}

static void drop(GzReader* g, int n)
{
    g->bits >>= n;
    g->nbits -= n;
    if (g->pad && g->nbits < 8 * g->pad) corrupt(g, "unexpected end of input");
}

static uint32_t getbits(GzReader* g, int n)
{
    if (n == 0) return 0;
    need(g, n);
    uint32_t v = (uint32_t)(g->bits & ((1ull << n) - 1));
    drop(g, n);
    return v;
}

/* a byte of the gzip header or trailer: from the bit buffer first */
static int byte_aligned(GzReader* g)
{
    if (g->nbits >= 8) return (int)getbits(g, 8);
    return in_byte(g);
}

static int build(Huff* h, const uint8_t* lens, int n)
{
    uint16_t offs[16];
    memset(h->count, 0, sizeof h->count);
    for (int i = 0; i < n; i++) h->count[lens[i]]++;
    h->count[0] = 0;
    int left = 1;
    for (int len = 1; len < 16; len++) {
        left = (left << 1) - h->count[len];
        if (left < 0) return -1; /* over-subscribed */
    }
    offs[1] = 0;
    for (int len = 1; len < 15; len++) offs[len + 1] = offs[len] + h->count[len];
    for (int i = 0; i < n; i++)
        if (lens[i]) h->symbol[offs[lens[i]]++] = (uint16_t)i;
    /* the fast table, indexed by the next kFastBits input bits (LSB first) */
    memset(h->fast, 0, sizeof h->fast);
    int code = 0, k = 0;
    for (int len = 1; len < 16; len++) {
        for (int j = 0; j < h->count[len]; j++, k++, code++) {
            if (len > kFastBits) continue;
            int rev = 0;
            for (int b = 0; b < len; b++) rev |= ((code >> b) & 1) << (len - 1 - b);
            for (int idx = rev; idx < (1 << kFastBits); idx += 1 << len)
                h->fast[idx] = (uint16_t)(h->symbol[k] | (len << 9));
        }
        code <<= 1;
    }
    return 0;
}

static int decode(GzReader* g, const Huff* h)
{
    need(g, kFastBits);
    uint16_t e = h->fast[g->bits & ((1u << kFastBits) - 1)];
    if (e) {
        drop(g, e >> 9);
        return e & 0x1ff;
    }
    /* canonical decoding bit by bit (codes longer than kFastBits) */
    int code = 0, first = 0, index = 0;
    for (int len = 1; len < 16; len++) {
        code |= (int)getbits(g, 1);
        int count = h->count[len];
        if (code - count < first) return h->symbol[index + (code - first)];
        index += count;
        first = (first + count) << 1;
        code <<= 1;
    }
    corrupt(g, "bad Huffman code");
    return -1;
}

static const uint16_t kLenBase[29] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,
                                      15, 17, 19, 23, 27, 31, 35, 43, 51,  59,
                                      67, 83, 99, 115, 131, 163, 195, 227, 258};
static const uint8_t kLenExtra[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                                      2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
static const uint16_t kDistBase[30] = {1,    2,    3,    4,    5,    7,     9,     13,
                                       17,   25,   33,   49,   65,   97,    129,   193,
                                       257,  385,  513,  769,  1025, 1537,  2049,  3073,
                                       4097, 6145, 8193, 12289, 16385, 24577};
static const uint8_t kDistExtra[30] = {0, 0, 0, 0, 1, 1, 2, 2,  3,  3,  4,  4,  5,  5,  6,
                                       6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

static void block_header(GzReader* g)
{
    g->final = (int)getbits(g, 1);
    int type = (int)getbits(g, 2);
    if (type == 0) {
        drop(g, g->nbits & 7);
        uint32_t len = getbits(g, 16), nlen = getbits(g, 16);
        if ((len ^ 0xFFFF) != nlen) corrupt(g, "stored block length");
        g->stored_left = len;
        g->state = ST_STORED;
        return;
    }
    uint8_t lens[320];
    if (type == 1) {
        int i = 0;
        for (; i < 144; i++) lens[i] = 8;
        for (; i < 256; i++) lens[i] = 9;
        for (; i < 280; i++) lens[i] = 7;
        for (; i < 288; i++) lens[i] = 8;
        build(&g->lit, lens, 288);
        for (i = 0; i < 30; i++) lens[i] = 5;
        build(&g->dist, lens, 30);
    } else if (type == 2) {
        static const uint8_t kOrder[19] = {16, 17, 18, 0, 8,  7, 9,  6, 10, 5,
                                           11, 4,  12, 3, 13, 2, 14, 1, 15};
        int nlen = (int)getbits(g, 5) + 257, ndist = (int)getbits(g, 5) + 1;
        int ncode = (int)getbits(g, 4) + 4;
        if (nlen > 286 || ndist > 30) corrupt(g, "code counts");
        uint8_t cl[19] = {0};
        for (int i = 0; i < ncode; i++) cl[kOrder[i]] = (uint8_t)getbits(g, 3);
        Huff lencode;
        if (build(&lencode, cl, 19) != 0) corrupt(g, "code lengths");
        int i = 0;
        while (i < nlen + ndist) {
            int sym = decode(g, &lencode), rep = 0, val = 0;
            if (sym < 16) {
                lens[i++] = (uint8_t)sym;
                continue;
            }
            if (sym == 16) {
                if (i == 0) corrupt(g, "repeat without a length");
                val = lens[i - 1];
                rep = 3 + (int)getbits(g, 2);
            } else if (sym == 17) {
                rep = 3 + (int)getbits(g, 3);
            } else {
                rep = 11 + (int)getbits(g, 7);
            }
            if (i + rep > nlen + ndist) corrupt(g, "too many lengths");
            while (rep--) lens[i++] = (uint8_t)val;
        }
        if (lens[256] == 0) corrupt(g, "no end-of-block code");
        if (build(&g->lit, lens, nlen) != 0 || build(&g->dist, lens + nlen, ndist) != 0)
            corrupt(g, "Huffman tables");
    } else {
        corrupt(g, "block type");
    }
    g->state = ST_CODES;
}

static int member_header(GzReader* g)
{
    int id1 = byte_aligned(g);
    if (id1 < 0) return 0;
    int id2 = byte_aligned(g);
    if (id1 != 0x1f || id2 != 0x8b) return 0; /* trailing data: ignored */
    if (byte_aligned(g) != 8) corrupt(g, "not deflate");
    int flg = byte_aligned(g);
    for (int i = 0; i < 6; i++) byte_aligned(g); /* mtime, xfl, os */
    if (flg & 4) {
        int xlen = byte_aligned(g);
        xlen |= byte_aligned(g) << 8;
        while (xlen-- > 0)
            if (byte_aligned(g) < 0) corrupt(g, "header");
    }
    for (int bit = 8; bit <= 16; bit <<= 1) { /* file name, comment */
        if (!(flg & bit)) continue;
        int c;
        while ((c = byte_aligned(g)) > 0) {}
        if (c < 0) corrupt(g, "header");
    }
    if (flg & 2) {
        byte_aligned(g);
        byte_aligned(g);
    }
    g->crc = 0xFFFFFFFFu;
    g->size = 0;
    g->state = ST_BLOCK;
    return 1;
}

GzReader* gz_open(FILE* f, const char* name, const unsigned char* pre, size_t npre)
{
    crc_init();
    GzReader* g = xcalloc(1, sizeof *g);
    g->f = f;
    g->name = name;
    memcpy(g->in, pre, npre);
    g->ilen = npre;
    g->state = ST_MEMBER;
    return g;
}

void gz_close(GzReader* g)
{
    free(g);
}

static inline void put(GzReader* g, unsigned char* out, size_t* n, unsigned char c)
{
    out[(*n)++] = c;
    g->window[g->wpos++ & (kWindow - 1)] = c;
    g->crc = g_crc_table[(g->crc ^ c) & 0xFF] ^ (g->crc >> 8);
    g->size++;
}

size_t gz_read(GzReader* g, unsigned char* out, size_t cap)
{
    size_t n = 0;
    while (n < cap) {
        switch (g->state) {
        case ST_MEMBER:
            if (!member_header(g)) {
                g->state = ST_DONE;
                return n;
            }
            break;
        case ST_BLOCK:
            block_header(g);
            break;
        case ST_STORED:
            while (g->stored_left && n < cap) {
                int c = byte_aligned(g);
                if (c < 0) corrupt(g, "unexpected end of input");
                put(g, out, &n, (unsigned char)c);
                g->stored_left--;
            }
            if (!g->stored_left) g->state = g->final ? ST_TRAILER : ST_BLOCK;
            break;
        case ST_CODES:
            while (n < cap) {
                if (g->copy_len) {
                    uint32_t from = g->wpos - (uint32_t)g->copy_dist;
                    while (g->copy_len && n < cap) {
                        put(g, out, &n, g->window[from++ & (kWindow - 1)]);
                        g->copy_len--;
                    }
                    continue;
                }
                int sym = decode(g, &g->lit);
                if (sym < 256) {
                    put(g, out, &n, (unsigned char)sym);
                } else if (sym == 256) {
                    g->state = g->final ? ST_TRAILER : ST_BLOCK;
                    break;
                } else {
                    sym -= 257;
                    if (sym >= 29) corrupt(g, "length code");
                    g->copy_len = kLenBase[sym] + (int)getbits(g, kLenExtra[sym]);
                    int d = decode(g, &g->dist);
                    if (d >= 30) corrupt(g, "distance code");
                    g->copy_dist = kDistBase[d] + (int)getbits(g, kDistExtra[d]);
                    if ((uint32_t)g->copy_dist > g->size) corrupt(g, "distance too far back");
                }
            }
            break;
        case ST_TRAILER: {
            drop(g, g->nbits & 7);
            uint32_t crc = 0, size = 0;
            for (int i = 0; i < 4; i++) {
                int c = byte_aligned(g);
                if (c < 0) corrupt(g, "unexpected end of input");
                crc |= (uint32_t)c << (8 * i);
            }
            for (int i = 0; i < 4; i++) {
                int c = byte_aligned(g);
                if (c < 0) corrupt(g, "unexpected end of input");
                size |= (uint32_t)c << (8 * i);
            }
            if (crc != (g->crc ^ 0xFFFFFFFFu)) corrupt(g, "CRC mismatch");
            if (size != g->size) corrupt(g, "length mismatch");
            g->state = ST_MEMBER;
            break;
        }
        default:
            return n;
        }
    }
    return n;
}
