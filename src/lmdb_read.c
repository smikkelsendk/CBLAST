/* cblast: minimal read-only LMDB reader (see lmdb_read.h)
 *
 * Layout (liblmdb mdb.c, 64-bit): every page starts with a 16-byte header
 *   pgno u64 | pad u16 | flags u16 | lower u16 | upper u16
 * followed by u16 node offsets ((lower - 16) / 2 of them).  A node is
 *   lo u16 | hi u16 | flags u16 | ksize u16 | key | data
 * where a leaf's data size is lo | hi << 16 and a branch's child page is
 * lo | hi << 16 | flags << 32.  Pages 0 and 1 are meta pages; the one with
 * the larger transaction id is current.
 */
#define _POSIX_C_SOURCE 200809L
#include "lmdb_read.h"

#include <string.h>

enum {
    kPageHdr = 16,
    P_BRANCH = 0x01, P_LEAF = 0x02, P_OVERFLOW = 0x04, P_META = 0x08,
    P_LEAF2 = 0x20, P_SUBP = 0x40,
    F_BIGDATA = 0x01, F_SUBDATA = 0x02, F_DUPDATA = 0x04,
    kMagic = 0xBEEFC0DE,
};

static uint16_t u16(const unsigned char* p) { return (uint16_t)(p[0] | p[1] << 8); }
static uint32_t u32(const unsigned char* p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}
static uint64_t u64(const unsigned char* p) { return u32(p) | (uint64_t)u32(p + 4) << 32; }

/* MDB_db fields */
static uint32_t db_pad(const unsigned char* d) { return u32(d); }
static uint16_t db_depth(const unsigned char* d) { return u16(d + 6); }
static uint64_t db_entries(const unsigned char* d) { return u64(d + 32); }
static uint64_t db_root(const unsigned char* d) { return u64(d + 40); }

#define P_INVALID UINT64_MAX

int lmdb_open(LmdbFile* f, const char* path)
{
    memset(f, 0, sizeof *f);
    if (pf_map(path, &f->pm) != 0) return -1;
    if (f->pm.len < 2 * 4096) {
        pf_unmap(&f->pm);
        return -1;
    }
    f->map = f->pm.data;
    f->size = f->pm.len;
    /* meta page 0: the free-list db's pad field holds the page size */
    const unsigned char* meta0 = f->map + kPageHdr;
    if (u32(meta0) != kMagic) {
        lmdb_close(f);
        return -1;
    }
    f->psize = db_pad(meta0 + 24);
    if (f->psize < 512 || f->psize > 65536 || 2 * (size_t)f->psize > f->size) {
        lmdb_close(f);
        return -1;
    }
    const unsigned char* meta1 = f->map + f->psize + kPageHdr;
    const unsigned char* best = meta0;
    /* mm_txnid follows mm_dbs[2] (2 x 48) and mm_last_pg */
    if (u32(meta1) == kMagic && u64(meta1 + 24 + 96 + 8) > u64(meta0 + 24 + 96 + 8)) best = meta1;
    memcpy(f->main_db, best + 24 + 48, 48);
    return 0;
}

void lmdb_close(LmdbFile* f)
{
    pf_unmap(&f->pm);
    memset(f, 0, sizeof *f);
}

static const unsigned char* page(const LmdbFile* f, uint64_t pgno)
{
    if (pgno == P_INVALID || (pgno + 1) * f->psize > f->size) return NULL;
    return f->map + pgno * f->psize;
}

static int numkeys(const unsigned char* pg) { return (u16(pg + 12) - kPageHdr) >> 1; }

static const unsigned char* node(const unsigned char* pg, int i)
{
    return pg + u16(pg + kPageHdr + 2 * i);
}

/* LMDB's default comparison: memcmp, then length */
static int keycmp(const void* a, size_t la, const void* b, size_t lb)
{
    size_t n = la < lb ? la : lb;
    int c = memcmp(a, b, n);
    if (c) return c;
    return la < lb ? -1 : la > lb;
}

/* leaf node holding key, or NULL */
static const unsigned char* find_leaf_node(const LmdbFile* f, const unsigned char* db,
                                           const void* key, size_t klen)
{
    if (db_entries(db) == 0) return NULL;
    const unsigned char* pg = page(f, db_root(db));
    for (int depth = 0; pg && depth < 64; depth++) {
        uint16_t flags = u16(pg + 10);
        int n = numkeys(pg);
        if (flags & P_BRANCH) {
            /* the last child whose key <= target; key 0 is implicit */
            int lo = 1, hi = n - 1, idx = 0;
            while (lo <= hi) {
                int mid = (lo + hi) / 2;
                const unsigned char* nd = node(pg, mid);
                int c = keycmp(nd + 8, u16(nd + 6), key, klen);
                if (c <= 0) {
                    idx = mid;
                    lo = mid + 1;
                } else {
                    hi = mid - 1;
                }
            }
            const unsigned char* nd = node(pg, idx);
            uint64_t child = (uint64_t)u16(nd) | (uint64_t)u16(nd + 2) << 16 | (uint64_t)u16(nd + 4) << 32;
            pg = page(f, child);
            continue;
        }
        if (!(flags & P_LEAF) || (flags & P_LEAF2)) return NULL;
        int lo = 0, hi = n - 1;
        while (lo <= hi) {
            int mid = (lo + hi) / 2;
            const unsigned char* nd = node(pg, mid);
            int c = keycmp(nd + 8, u16(nd + 6), key, klen);
            if (c == 0) return nd;
            if (c < 0) lo = mid + 1;
            else hi = mid - 1;
        }
        return NULL;
    }
    return NULL;
}

int lmdb_named_db(const LmdbFile* f, const char* name, LmdbDb* db)
{
    const unsigned char* nd = find_leaf_node(f, f->main_db, name, strlen(name));
    if (!nd || !(u16(nd + 4) & F_SUBDATA)) return -1;
    uint32_t dsize = (uint32_t)u16(nd) | (uint32_t)u16(nd + 2) << 16;
    if (dsize != 48) return -1;
    memcpy(db->raw, nd + 8 + u16(nd + 6), 48);
    return 0;
}

/* all keys of a LEAF2 page (fixed size) or leaf page, in order */
static int walk_values(const LmdbFile* f, const unsigned char* pg, uint32_t ksize,
                       LmdbValueFn fn, void* arg, int depth)
{
    if (!pg || depth > 64) return -1;
    uint16_t flags = u16(pg + 10);
    int n = numkeys(pg), count = 0;
    if (flags & P_BRANCH) {
        for (int i = 0; i < n; i++) {
            const unsigned char* nd = node(pg, i);
            uint64_t child = (uint64_t)u16(nd) | (uint64_t)u16(nd + 2) << 16 | (uint64_t)u16(nd + 4) << 32;
            int c = walk_values(f, page(f, child), ksize, fn, arg, depth + 1);
            if (c < 0) return -1;
            count += c;
        }
        return count;
    }
    if (flags & P_LEAF2) {
        for (int i = 0; i < n; i++) fn(pg + kPageHdr + (size_t)i * ksize, ksize, arg);
        return n;
    }
    for (int i = 0; i < n; i++) {
        const unsigned char* nd = node(pg, i);
        fn(nd + 8, u16(nd + 6), arg); /* in a dup tree the values are the keys */
    }
    return n;
}

int lmdb_get(const LmdbFile* f, const LmdbDb* db, const void* key, size_t klen,
             LmdbValueFn fn, void* arg)
{
    const unsigned char* nd = find_leaf_node(f, db->raw, key, klen);
    if (!nd) return 0;
    uint16_t nflags = u16(nd + 4);
    uint32_t dsize = (uint32_t)u16(nd) | (uint32_t)u16(nd + 2) << 16;
    const unsigned char* data = nd + 8 + u16(nd + 6);
    if (nflags & F_DUPDATA) {
        if (nflags & F_SUBDATA) { /* a sub-database of values */
            if (dsize != 48) return -1;
            return walk_values(f, page(f, db_root(data)), db_pad(data), fn, arg, 0);
        }
        /* an inline sub-page: its mp_pad holds the value size (the
           database's md_pad is 0 in the files NCBI writes) */
        if (dsize < kPageHdr) return -1;
        return walk_values(f, data, u16(data + 8), fn, arg, 0);
    }
    if (nflags & F_BIGDATA) {
        const unsigned char* ov = page(f, u64(data));
        if (!ov || (size_t)(ov - f->map) + kPageHdr + dsize > f->size) return -1;
        fn(ov + kPageHdr, dsize, arg);
        return 1;
    }
    fn(data, dsize, arg);
    return 1;
}

static int walk_keys(const LmdbFile* f, const unsigned char* pg, LmdbKeyFn fn, void* arg,
                     int depth)
{
    if (!pg || depth > 64) return -1;
    uint16_t flags = u16(pg + 10);
    int n = numkeys(pg), count = 0;
    for (int i = 0; i < n; i++) {
        const unsigned char* nd = node(pg, i);
        if (flags & P_BRANCH) {
            uint64_t child = (uint64_t)u16(nd) | (uint64_t)u16(nd + 2) << 16 | (uint64_t)u16(nd + 4) << 32;
            int c = walk_keys(f, page(f, child), fn, arg, depth + 1);
            if (c < 0) return -1;
            count += c;
        } else {
            fn(nd + 8, u16(nd + 6), arg);
            count++;
        }
    }
    return count;
}

int lmdb_keys(const LmdbFile* f, const LmdbDb* db, LmdbKeyFn fn, void* arg)
{
    if (db_entries(db->raw) == 0) return 0;
    (void)db_depth;
    return walk_keys(f, page(f, db_root(db->raw)), fn, arg, 0);
}
