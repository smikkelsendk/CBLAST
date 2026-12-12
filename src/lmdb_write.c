/* cblast: minimal LMDB writer (see lmdb_write.h)
 *
 * Layout (liblmdb mdb.c, 64-bit; see also lmdb_read.c): pages 0 and 1 are
 * meta pages; the current one (larger transaction id) holds the free-list
 * and main database records.  The main database maps each name to the
 * 48-byte record (MDB_db) of a named database.  Leaf nodes are
 *   lo u16 | hi u16 | flags u16 | ksize u16 | key | data
 * (data size lo | hi << 16); branch nodes hold the child page number in
 * lo, hi and flags, and the first branch node has an empty key.  A key
 * with several values (MDB_DUPSORT | MDB_DUPFIXED) keeps them in an inline
 * sub-page (P_LEAF2 | P_SUBP: the values side by side after the page
 * header) while that fits in a node, else in a sub-database: a tree of
 * P_LEAF2 pages whose record is the node's data.
 */
#define _POSIX_C_SOURCE 200809L
#include "lmdb_write.h"

#include "util.h"

#include <errno.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    kPsize = 4096,
    kHdr = 16,      /* page header */
    kNode = 8,      /* node header */
    kDbSize = 48,   /* MDB_db */
    /* me_nodemax: ((psize - header) / MDB_MINKEYS & -2) - sizeof(indx_t) */
    kNodeMax = (((kPsize - kHdr) / 2) & -2) - 2,
    P_BRANCH = 0x01, P_LEAF = 0x02, P_META = 0x08, P_LEAF2 = 0x20, P_SUBP = 0x40,
    F_SUBDATA = 0x02, F_DUPDATA = 0x04,
    kMagic = 0xBEEFC0DE,
    kDataVersion = 1,
    /* the free-list database's flags in NCBI's files: MDB_INTEGERKEY and
       the environment's MDB_NOSUBDIR */
    kFreeDbFlags = 0x4008,
};
#define P_INVALID UINT64_MAX
#define EVEN(n) (((n) + 1) & ~(size_t)1)

static void w16(unsigned char* p, uint32_t v)
{
    p[0] = (unsigned char)v;
    p[1] = (unsigned char)(v >> 8);
}
static void w32(unsigned char* p, uint32_t v)
{
    w16(p, v & 0xFFFF);
    w16(p + 2, v >> 16);
}
static void w64(unsigned char* p, uint64_t v)
{
    w32(p, (uint32_t)v);
    w32(p + 4, (uint32_t)(v >> 32));
}
static uint32_t r16(const unsigned char* p) { return (uint32_t)p[0] | (uint32_t)p[1] << 8; }
static uint32_t r32(const unsigned char* p) { return r16(p) | r16(p + 2) << 16; }

typedef struct {
    uint32_t pad;
    uint16_t flags, depth;
    uint64_t branch, leaf, overflow, entries, root;
} Db;

static void db_init(Db* d, unsigned flags)
{
    memset(d, 0, sizeof *d);
    d->flags = (uint16_t)flags;
    d->root = P_INVALID;
}

static void db_put(unsigned char* p, const Db* d)
{
    w32(p, d->pad);
    w16(p + 4, d->flags);
    w16(p + 6, d->depth);
    w64(p + 8, d->branch);
    w64(p + 16, d->leaf);
    w64(p + 24, d->overflow);
    w64(p + 32, d->entries);
    w64(p + 40, d->root);
}

typedef struct {
    FILE* f;
    uint64_t next; /* the next page number */
    int ioerr;
} Writer;

/* write a finished page as the next one; returns its number */
static uint64_t emit(Writer* w, unsigned char* pg)
{
    uint64_t pgno = w->next++;
    w64(pg, pgno);
    if (fwrite(pg, 1, kPsize, w->f) != kPsize) w->ioerr = 1;
    return pgno;
}

static void page_init(unsigned char* pg, uint32_t flags)
{
    memset(pg, 0, kPsize);
    w16(pg + 10, flags);
    w16(pg + 12, kHdr);  /* lower: end of the node offsets */
    w16(pg + 14, kPsize); /* upper: start of the nodes */
}

static size_t page_left(const unsigned char* pg) { return r16(pg + 14) - r16(pg + 12); }

/* room for a node of nsize bytes (even) at the bottom of the free space */
static unsigned char* page_add(unsigned char* pg, size_t nsize)
{
    uint32_t lower = r16(pg + 12), upper = r16(pg + 14) - (uint32_t)nsize;
    w16(pg + lower, upper);
    w16(pg + 12, lower + 2);
    w16(pg + 14, upper);
    return pg + upper;
}

/* the pages of one tree level: each page's first key and number */
typedef struct {
    const unsigned char* key;
    uint32_t klen;
    uint64_t pgno;
} Child;

typedef struct {
    Child* v;
    size_t n, cap;
} Children;

static void child_add(Children* c, const void* key, uint32_t klen)
{
    if (c->n == c->cap) {
        c->cap = c->cap ? c->cap * 2 : 64;
        c->v = xrealloc(c->v, c->cap * sizeof *c->v);
    }
    c->v[c->n].key = key;
    c->v[c->n].klen = klen;
    c->v[c->n].pgno = 0;
    c->n++;
}

/* Branch levels over the pages of a level until one page is left: the
   root.  Takes the level's array. */
static uint64_t build_branches(Writer* w, Children* level, Db* db)
{
    unsigned char pg[kPsize];
    while (level->n > 1) {
        Children up = {0};
        size_t i = 0;
        while (i < level->n) {
            size_t room = kPsize - kHdr, j = i;
            while (j < level->n) {
                size_t s = EVEN(kNode + (j == i ? 0 : level->v[j].klen)) + 2;
                if (s > room) break;
                room -= s;
                j++;
            }
            /* no page with a single child: leave the next page two */
            if (level->n - j == 1 && j - i > 2) j--;
            page_init(pg, P_BRANCH);
            for (size_t k = i; k < j; k++) {
                uint32_t kl = k == i ? 0 : level->v[k].klen;
                unsigned char* nd = page_add(pg, EVEN(kNode + kl));
                uint64_t c = level->v[k].pgno;
                w16(nd, (uint32_t)(c & 0xFFFF));
                w16(nd + 2, (uint32_t)((c >> 16) & 0xFFFF));
                w16(nd + 4, (uint32_t)((c >> 32) & 0xFFFF));
                w16(nd + 6, kl);
                memcpy(nd + kNode, level->v[k].key, kl);
            }
            child_add(&up, level->v[i].key, level->v[i].klen);
            up.v[up.n - 1].pgno = emit(w, pg);
            db->branch++;
            i = j;
        }
        free(level->v);
        *level = up;
        db->depth++;
    }
    uint64_t root = level->v[0].pgno;
    free(level->v);
    memset(level, 0, sizeof *level);
    return root;
}

/* the sub-database of the m values of a key: P_LEAF2 pages */
static void build_dup_tree(Writer* w, const LmdbPair* v, size_t m, uint32_t vs, Db* sd)
{
    unsigned char pg[kPsize];
    db_init(sd, LMDB_DUPFIXED);
    sd->pad = vs;
    sd->depth = 1;
    sd->entries = m;
    size_t per = (kPsize - kHdr) / vs;
    Children leaves = {0};
    for (size_t i = 0; i < m; i += per) {
        size_t n = m - i < per ? m - i : per;
        page_init(pg, P_LEAF | P_LEAF2);
        w16(pg + 8, vs); /* LEAF2 pages keep the value size in mp_pad */
        for (size_t k = 0; k < n; k++) memcpy(pg + kHdr + k * vs, v[i + k].val, vs);
        /* each LEAF2 key counts as an offset (lower) and ksize - 2 (upper) */
        w16(pg + 12, (uint32_t)(kHdr + 2 * n));
        w16(pg + 14, (uint32_t)(kPsize - n * (vs - 2)));
        child_add(&leaves, v[i].val, vs);
        leaves.v[leaves.n - 1].pgno = emit(w, pg);
        sd->leaf++;
    }
    sd->root = build_branches(w, &leaves, sd);
}

static int keycmp(unsigned flags, const LmdbPair* a, const LmdbPair* b)
{
    if (flags & LMDB_INTEGERKEY) {
        uint32_t x = r32(a->key), y = r32(b->key);
        return (x > y) - (x < y);
    }
    size_t n = a->klen < b->klen ? a->klen : b->klen;
    int c = memcmp(a->key, b->key, n);
    if (c) return c;
    return (a->klen > b->klen) - (a->klen < b->klen);
}

static int fail(char* err, size_t errsize, const char* fmt, ...) CB_PRINTF(3, 4);
static int fail(char* err, size_t errsize, const char* fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(err, errsize, fmt, ap);
    va_end(ap);
    return -1;
}

static int check_table(const LmdbTable* t, char* err, size_t errsize)
{
    int dup = (t->flags & LMDB_DUPSORT) != 0;
    if (dup && !(t->flags & LMDB_DUPFIXED))
        return fail(err, errsize, "LMDB database %s: only fixed-size duplicates are supported",
                    t->name);
    for (size_t i = 0; i < t->n; i++) {
        const LmdbPair* p = &t->pairs[i];
        if (p->klen == 0 || p->klen > LMDB_MAX_KEY)
            return fail(err, errsize, "LMDB database %s: key of %u bytes (1 to %d allowed)",
                        t->name, (unsigned)p->klen, LMDB_MAX_KEY);
        if ((t->flags & LMDB_INTEGERKEY) && p->klen != 4)
            return fail(err, errsize, "LMDB database %s: integer key of %u bytes", t->name,
                        (unsigned)p->klen);
        if (dup && p->vlen != t->pairs[0].vlen)
            return fail(err, errsize, "LMDB database %s: values of different sizes", t->name);
        if (dup && (p->vlen < 2 || p->vlen > LMDB_MAX_KEY))
            return fail(err, errsize, "LMDB database %s: duplicate value of %u bytes",
                        t->name, (unsigned)p->vlen);
        if (!i) continue;
        int c = keycmp(t->flags, &t->pairs[i - 1], p);
        if (c == 0 && dup) c = memcmp(t->pairs[i - 1].val, p->val, p->vlen);
        if (c >= 0)
            return fail(err, errsize, "LMDB database %s: keys not sorted or repeated",
                        t->name);
    }
    return 0;
}

/* the leaves of one database, then its branches; node_flags marks plain
   values (F_SUBDATA for the main database's records) */
static int build_table(Writer* w, const LmdbTable* t, unsigned node_flags, Db* db,
                       char* err, size_t errsize)
{
    db_init(db, t->flags);
    if (t->n == 0) return 0;
    if (check_table(t, err, errsize)) return -1;
    db->depth = 1;
    int dup = (t->flags & LMDB_DUPSORT) != 0;
    unsigned char pg[kPsize];
    size_t sub_off[kPsize / kNode]; /* the inline sub-pages of the open page */
    int nsub = 0, open = 0;
    Children leaves = {0};
    for (size_t i = 0; i < t->n;) {
        const LmdbPair* p = &t->pairs[i];
        size_t j = i + 1;
        if (dup)
            while (j < t->n && !keycmp(t->flags, p, &t->pairs[j])) j++;
        size_t m = j - i, dlen;
        uint32_t nflags = node_flags, vs = p->vlen;
        unsigned char rec[kDbSize];
        const void* data = p->val;
        int subpage = 0;
        if (m == 1) {
            dlen = p->vlen;
        } else if (kNode + p->klen + kHdr + m * vs <= kNodeMax) {
            subpage = 1;
            nflags = F_DUPDATA;
            dlen = kHdr + m * vs;
        } else {
            Db sd;
            build_dup_tree(w, p, m, vs, &sd);
            db_put(rec, &sd);
            nflags = F_DUPDATA | F_SUBDATA;
            data = rec;
            dlen = kDbSize;
        }
        if (kNode + p->klen + dlen > kNodeMax)
            return fail(err, errsize, "LMDB database %s: value of %zu bytes is too large",
                        t->name, dlen);
        size_t nsize = EVEN(kNode + p->klen + dlen);
        if (open && page_left(pg) < nsize + 2) {
            uint64_t pgno = w->next;
            for (int s = 0; s < nsub; s++) w64(pg + sub_off[s], pgno);
            leaves.v[leaves.n - 1].pgno = emit(w, pg);
            db->leaf++;
            open = 0;
        }
        if (!open) {
            page_init(pg, P_LEAF);
            child_add(&leaves, p->key, p->klen);
            open = 1;
            nsub = 0;
        }
        unsigned char* nd = page_add(pg, nsize);
        w16(nd, (uint32_t)(dlen & 0xFFFF));
        w16(nd + 2, (uint32_t)(dlen >> 16));
        w16(nd + 4, nflags);
        w16(nd + 6, p->klen);
        memcpy(nd + kNode, p->key, p->klen);
        unsigned char* d = nd + kNode + p->klen;
        if (subpage) {
            /* as liblmdb keeps them: the page number is the leaf's, mp_pad
               the value size, lower = upper (no room left) */
            memset(d, 0, kHdr);
            w16(d + 8, vs);
            w16(d + 10, P_LEAF | P_LEAF2 | P_SUBP);
            w16(d + 12, (uint32_t)(kHdr + 2 * m));
            w16(d + 14, (uint32_t)(kHdr + 2 * m));
            for (size_t k = 0; k < m; k++) memcpy(d + kHdr + k * vs, t->pairs[i + k].val, vs);
            sub_off[nsub++] = (size_t)(d - pg);
        } else {
            memcpy(d, data, dlen);
        }
        db->entries += m;
        i = j;
    }
    uint64_t pgno = w->next;
    for (int s = 0; s < nsub; s++) w64(pg + sub_off[s], pgno);
    leaves.v[leaves.n - 1].pgno = emit(w, pg);
    db->leaf++;
    db->root = build_branches(w, &leaves, db);
    return 0;
}

static void meta_page(unsigned char* pg, uint64_t pgno, uint64_t mapsize, const Db* main_db,
                      uint64_t last_pg, uint64_t txnid)
{
    memset(pg, 0, kPsize);
    w64(pg, pgno);
    w16(pg + 10, P_META);
    unsigned char* m = pg + kHdr;
    w32(m, kMagic);
    w32(m + 4, kDataVersion);
    /* m + 8: mm_address, 0 */
    w64(m + 16, mapsize);
    Db free_db;
    db_init(&free_db, kFreeDbFlags);
    free_db.pad = kPsize; /* mm_psize */
    db_put(m + 24, &free_db);
    db_put(m + 24 + kDbSize, main_db);
    w64(m + 24 + 2 * kDbSize, last_pg);
    w64(m + 24 + 2 * kDbSize + 8, txnid);
}

typedef struct {
    const LmdbTable* t;
    unsigned char rec[kDbSize];
} Named;

static int cmp_named(const void* a, const void* b)
{
    const char* x = ((const Named*)a)->t->name;
    const char* y = ((const Named*)b)->t->name;
    return strcmp(x, y); /* bytes, then length */
}

int lmdb_write(const char* path, uint64_t mapsize, const LmdbTable* tables, int ntables,
               char* err, size_t errsize)
{
    Writer w = {0};
    w.f = fopen(path, "wb");
    if (!w.f) return fail(err, errsize, "cannot create '%s': %s", path, strerror(errno));
    unsigned char pg[kPsize];
    memset(pg, 0, kPsize);
    /* the meta pages are written last */
    if (fwrite(pg, 1, kPsize, w.f) != kPsize || fwrite(pg, 1, kPsize, w.f) != kPsize)
        w.ioerr = 1;
    w.next = 2;

    int rc = 0;
    Named* named = xcalloc((size_t)(ntables ? ntables : 1), sizeof *named);
    LmdbPair* main_pairs = xcalloc((size_t)(ntables ? ntables : 1), sizeof *main_pairs);
    for (int i = 0; i < ntables && !rc; i++) {
        Db db;
        named[i].t = &tables[i];
        rc = build_table(&w, &tables[i], 0, &db, err, errsize);
        db_put(named[i].rec, &db);
    }
    Db main_db;
    db_init(&main_db, 0);
    if (!rc) {
        qsort(named, (size_t)ntables, sizeof *named, cmp_named);
        for (int i = 0; i < ntables; i++) {
            main_pairs[i].key = named[i].t->name;
            main_pairs[i].klen = (uint32_t)strlen(named[i].t->name);
            main_pairs[i].val = named[i].rec;
            main_pairs[i].vlen = kDbSize;
        }
        LmdbTable main_table = {"main", 0, main_pairs, (size_t)ntables};
        rc = build_table(&w, &main_table, F_SUBDATA, &main_db, err, errsize);
    }
    free(named);
    free(main_pairs);
    if (rc) {
        fclose(w.f);
        remove(path);
        return -1;
    }

    uint64_t last = w.next - 1;
    uint64_t size = w.next * (uint64_t)kPsize;
    if (mapsize < size) mapsize = size;
    Db empty;
    db_init(&empty, 0);
    /* meta 0: the empty environment (transaction 0); meta 1: the data */
    if (fseek(w.f, 0, SEEK_SET) != 0) w.ioerr = 1;
    meta_page(pg, 0, mapsize, &empty, 1, 0);
    if (fwrite(pg, 1, kPsize, w.f) != kPsize) w.ioerr = 1;
    meta_page(pg, 1, mapsize, &main_db, last, 1);
    if (fwrite(pg, 1, kPsize, w.f) != kPsize) w.ioerr = 1;
    if (fclose(w.f) != 0) w.ioerr = 1;
    if (w.ioerr) {
        remove(path);
        return fail(err, errsize, "error writing '%s' (disk full?)", path);
    }
    return 0;
}
