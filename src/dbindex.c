/* cblast: id lookup through the database indices (see dbindex.h)
 *
 * String ISAM (CSeqDBIsam, writer: CWriteDB_IsamIndex):
 *   index file: 9 x u32 header (version, type 2, data size, terms, samples,
 *   page size, max line, sparse, 0), samples+1 page offsets into the data
 *   file, samples+1 offsets of the sample keys in the index file, then the
 *   sample keys ("key\002oid", NUL-terminated).
 *   data file: records "key\002oid\n" sorted as bytes.
 * Numeric ISAM: data file of (id, oid) pairs sorted by id, u32 big-endian
 * (type 0) or u64 id + u32 oid (type 5).
 */
#define _POSIX_C_SOURCE 200809L
#include "dbindex.h"
#include "lmdb_read.h"
#include "util.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const unsigned char* p;
    size_t n;
    PfMap pm;
} Map;

typedef struct {
    Map si, sd, ni, nd;
    int oid_base;
} VolIndex;

typedef struct {
    LmdbFile file;
    LmdbDb acc2oid;
    int oid_base;
} LmdbIndex;

struct DbIndex {
    VolIndex* vols;
    int nvols;
    LmdbIndex* lmdbs;
    int nlmdb;
};

static int map_file(const char* path, Map* m)
{
    m->p = NULL;
    m->n = 0;
    if (pf_map(path, &m->pm) != 0) return -1;
    if (m->pm.len == 0) {
        pf_unmap(&m->pm);
        return -1;
    }
    m->p = m->pm.data;
    m->n = m->pm.len;
    return 0;
}

static void unmap(Map* m)
{
    pf_unmap(&m->pm);
    m->p = NULL;
    m->n = 0;
}

static uint32_t be32(const unsigned char* p)
{
    return (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3];
}

static char* path_ext(const char* base, char mol, const char* ext)
{
    size_t n = strlen(base) + 6;
    char* s = xmalloc(n);
    snprintf(s, n, "%s.%c%s", base, mol, ext);
    return s;
}

/* the LMDB file of a version 5 volume: "<db>.?db" where the volume is
   "<db>" or "<db>.NN" */
char* dbindex_lmdb_path(const char* vol, char mol)
{
    char* p = path_ext(vol, mol, "db");
    if (file_exists(p)) return p;
    free(p);
    const char* dot = strrchr(vol, '.');
    const char* slash = pf_last_dir_sep(vol);
    if (!dot || (slash && dot < slash) || !dot[1]) return NULL;
    for (const char* c = dot + 1; *c; c++)
        if (!isdigit((unsigned char)*c)) return NULL;
    char* db = xstrndup(vol, (size_t)(dot - vol));
    p = path_ext(db, mol, "db");
    free(db);
    if (file_exists(p)) return p;
    free(p);
    return NULL;
}

DbIndex* dbindex_open(const BlastDb* db)
{
    char mol = db->is_prot ? 'p' : 'n';
    DbIndex* ix = xcalloc(1, sizeof *ix);
    ix->vols = xcalloc((size_t)(db->nvols ? db->nvols : 1), sizeof *ix->vols);
    ix->nvols = db->nvols;
    int any = 0;
    char* last_lmdb = NULL;
    for (int i = 0; i < db->nvols; i++) {
        const DbVolume* v = &db->vols[i];
        VolIndex* vi = &ix->vols[i];
        vi->oid_base = v->oid_base;
        char* p;
        if (v->version == 4) {
            p = path_ext(v->base, mol, "si");
            if (!map_file(p, &vi->si)) {
                free(p);
                p = path_ext(v->base, mol, "sd");
                if (map_file(p, &vi->sd)) unmap(&vi->si);
                else any = 1;
            }
            free(p);
        } else {
            char* lp = dbindex_lmdb_path(v->base, mol);
            /* consecutive volumes of one database share its LMDB file */
            if (lp && !(last_lmdb && !strcmp(lp, last_lmdb))) {
                LmdbIndex li;
                memset(&li, 0, sizeof li);
                if (!lmdb_open(&li.file, lp)) {
                    if (!lmdb_named_db(&li.file, "acc2oid", &li.acc2oid)) {
                        li.oid_base = v->oid_base;
                        ix->lmdbs = xrealloc(ix->lmdbs, (size_t)(ix->nlmdb + 1) * sizeof *ix->lmdbs);
                        ix->lmdbs[ix->nlmdb++] = li;
                        any = 1;
                    } else {
                        lmdb_close(&li.file);
                    }
                }
            }
            if (lp) {
                free(last_lmdb);
                last_lmdb = lp;
            }
        }
        p = path_ext(v->base, mol, "ni");
        if (!map_file(p, &vi->ni)) {
            free(p);
            p = path_ext(v->base, mol, "nd");
            if (map_file(p, &vi->nd)) unmap(&vi->ni);
            else any = 1;
        }
        free(p);
    }
    free(last_lmdb);
    if (!any) {
        dbindex_close(ix);
        return NULL;
    }
    return ix;
}

void dbindex_close(DbIndex* ix)
{
    if (!ix) return;
    for (int i = 0; i < ix->nvols; i++) {
        unmap(&ix->vols[i].si);
        unmap(&ix->vols[i].sd);
        unmap(&ix->vols[i].ni);
        unmap(&ix->vols[i].nd);
    }
    for (int i = 0; i < ix->nlmdb; i++) lmdb_close(&ix->lmdbs[i].file);
    free(ix->vols);
    free(ix->lmdbs);
    free(ix);
}

static void push(int** oids, int* n, int oid)
{
    *oids = xrealloc(*oids, (size_t)(*n + 1) * sizeof **oids);
    (*oids)[(*n)++] = oid;
}

/* compare a record or sample "key\002..." with the key q (as "q\002") */
static int rec_cmp(const unsigned char* r, size_t rlen, const char* q, size_t qlen)
{
    for (size_t i = 0; i <= qlen; i++) {
        unsigned char a = i < rlen ? r[i] : 0;
        unsigned char b = i < qlen ? (unsigned char)q[i] : 2;
        if (a != b) return a < b ? -1 : 1;
    }
    return 0;
}

static int isam_string_find(const VolIndex* v, const char* q, int** oids, int* n)
{
    const Map* si = &v->si;
    const Map* sd = &v->sd;
    if (si->n < 36 || be32(si->p + 4) != 2) return 0;
    uint32_t nsamples = be32(si->p + 16);
    if (36 + (size_t)(nsamples + 1) * 8 > si->n) return 0;
    const unsigned char* page_off = si->p + 36;
    const unsigned char* key_off = page_off + (size_t)(nsamples + 1) * 4;
    size_t qlen = strlen(q);
    /* last sample whose key is below q */
    long lo = 0, hi = (long)nsamples - 1, start = 0;
    while (lo <= hi) {
        long mid = (lo + hi) / 2;
        uint32_t ko = be32(key_off + 4 * mid);
        if (ko >= si->n) return 0;
        const unsigned char* k = si->p + ko;
        size_t kl = strnlen((const char*)k, si->n - ko);
        if (rec_cmp(k, kl, q, qlen) < 0) {
            start = mid;
            lo = mid + 1;
        } else {
            hi = mid - 1;
        }
    }
    size_t pos = be32(page_off + 4 * start);
    int found = 0;
    while (pos < sd->n) {
        const unsigned char* r = sd->p + pos;
        const unsigned char* nl = memchr(r, '\n', sd->n - pos);
        size_t rl = nl ? (size_t)(nl - r) : sd->n - pos;
        int c = rec_cmp(r, rl, q, qlen);
        if (c > 0) break;
        if (c == 0) {
            push(oids, n, v->oid_base + atoi((const char*)r + qlen + 1));
            found++;
        }
        pos += rl + 1;
    }
    return found;
}

typedef struct {
    int** oids;
    int* n;
    int base;
} LmdbCollect;

static void lmdb_value(const unsigned char* val, size_t len, void* arg)
{
    LmdbCollect* c = arg;
    if (len != 4) return;
    int oid = (int)((uint32_t)val[0] | (uint32_t)val[1] << 8 | (uint32_t)val[2] << 16 |
                    (uint32_t)val[3] << 24);
    push(c->oids, c->n, c->base + oid);
}

int dbindex_find_string(DbIndex* ix, const char* key, int** oids, int* n)
{
    int found = 0;
    if (ix->nlmdb) {
        char* upper = xstrdup(key);
        for (char* c = upper; *c; c++) *c = (char)toupper((unsigned char)*c);
        for (int i = 0; i < ix->nlmdb; i++) {
            LmdbCollect c = {oids, n, ix->lmdbs[i].oid_base};
            int k = lmdb_get(&ix->lmdbs[i].file, &ix->lmdbs[i].acc2oid, key, strlen(key),
                             lmdb_value, &c);
            if (k <= 0 && strcmp(upper, key))
                k = lmdb_get(&ix->lmdbs[i].file, &ix->lmdbs[i].acc2oid, upper, strlen(upper),
                             lmdb_value, &c);
            if (k > 0) found += k;
        }
        free(upper);
        return found;
    }
    char* lower = xstrdup(key);
    for (char* c = lower; *c; c++) *c = (char)tolower((unsigned char)*c);
    for (int i = 0; i < ix->nvols; i++)
        if (ix->vols[i].si.p) found += isam_string_find(&ix->vols[i], lower, oids, n);
    free(lower);
    return found;
}

int dbindex_find_gi(DbIndex* ix, int64_t gi)
{
    for (int i = 0; i < ix->nvols; i++) {
        int oid = dbindex_find_gi_vol(ix, i, gi);
        if (oid >= 0) return ix->vols[i].oid_base + oid;
    }
    return -1;
}

int dbindex_find_string_vol(const DbIndex* ix, int vol, const char* key)
{
    if (!dbindex_vol_has_si(ix, vol) || !*key) return -1;
    int* oids = NULL;
    int n = 0;
    isam_string_find(&ix->vols[vol], key, &oids, &n);
    /* x_TranslateGiList: the last of equal keys */
    int oid = n ? oids[n - 1] - ix->vols[vol].oid_base : -1;
    free(oids);
    return oid;
}

int dbindex_find_gi_vol(const DbIndex* ix, int vol, int64_t gi)
{
    {
        const VolIndex* v = &ix->vols[vol];
        if (!v->ni.p || v->ni.n < 36) return -1;
        int int8 = be32(v->ni.p + 4) == 5;
        size_t rs = int8 ? 12 : 8;
        size_t count = v->nd.n / rs;
        size_t lo = 0, hi = count;
        while (lo < hi) { /* first record with id >= gi */
            size_t mid = (lo + hi) / 2;
            const unsigned char* r = v->nd.p + mid * rs;
            int64_t id = int8 ? (int64_t)((uint64_t)be32(r) << 32 | be32(r + 4))
                              : (int64_t)be32(r);
            if (id < gi) lo = mid + 1;
            else hi = mid;
        }
        if (lo < count) {
            const unsigned char* r = v->nd.p + lo * rs;
            int64_t id = int8 ? (int64_t)((uint64_t)be32(r) << 32 | be32(r + 4))
                              : (int64_t)be32(r);
            if (id == gi) return (int)be32(r + rs - 4);
        }
    }
    return -1;
}

int dbindex_vol_has_gi(const DbIndex* ix, int vol)
{
    return ix && vol < ix->nvols && ix->vols[vol].ni.p && ix->vols[vol].ni.n >= 36;
}

int dbindex_vol_has_si(const DbIndex* ix, int vol)
{
    return ix && vol < ix->nvols && ix->vols[vol].si.p && ix->vols[vol].si.n >= 36 &&
           be32(ix->vols[vol].si.p + 4) == 2;
}

void dbindex_each_gi(const DbIndex* ix, int vol, DbIndexGiFn fn, void* arg)
{
    if (!dbindex_vol_has_gi(ix, vol)) return;
    const VolIndex* v = &ix->vols[vol];
    int int8 = be32(v->ni.p + 4) == 5;
    size_t rs = int8 ? 12 : 8;
    size_t count = v->nd.n / rs;
    for (size_t i = 0; i < count; i++) {
        const unsigned char* r = v->nd.p + i * rs;
        int64_t id = int8 ? (int64_t)((uint64_t)be32(r) << 32 | be32(r + 4)) : (int64_t)be32(r);
        fn(id, (int)be32(r + rs - 4), arg);
    }
}

void dbindex_each_string(const DbIndex* ix, int vol, DbIndexStrFn fn, void* arg)
{
    if (!dbindex_vol_has_si(ix, vol)) return;
    const VolIndex* v = &ix->vols[vol];
    uint32_t page = be32(v->si.p + 20);
    if (!page) page = 1;
    size_t pos = 0;
    uint64_t i = 0;
    while (pos < v->sd.n) {
        const unsigned char* r = v->sd.p + pos;
        const unsigned char* nl = memchr(r, '\n', v->sd.n - pos);
        size_t rl = nl ? (size_t)(nl - r) : v->sd.n - pos;
        const unsigned char* sep = memchr(r, 2, rl);
        if (sep) {
            /* does the next record start a new page (or is there none)? */
            size_t next = pos + rl + 1;
            int last = next >= v->sd.n || (i + 1) % page == 0;
            fn((const char*)r, (size_t)(sep - r), atoi((const char*)sep + 1), last, arg);
        }
        i++;
        pos += rl + 1;
    }
}
