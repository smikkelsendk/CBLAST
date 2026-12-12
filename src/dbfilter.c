/* cblast: database id-list filtering (see dbfilter.h)
 *
 * NCBI sources mirrored: objtools/blast/seqdb_reader/seqdboidlist.cpp
 * (the OID mask), seqdbgilistset.cpp (list resolution), seqdbisam.cpp
 * (negative lists over the ISAM indices), seqdb_lmdb.cpp (version 5
 * lookups), seqdbvol.cpp (header filtering), seqdbcommon.cpp (FindId,
 * SeqDB_SimplifySeqid) and seqdbimpl.cpp (totals, IdSet). */
#include "dbfilter.h"

#include <algo/blast/core/blast_hits.h>

#include <ctype.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#include "dbindex.h"
#include "idkey.h"
#include "idlist.h"
#include "lmdb_read.h"
#include "platform.h"
#include "util.h"

enum { LK_NONE, LK_GI, LK_SI, LK_TAX };

typedef struct DbFilter {
    unsigned char* incl; /* per OID: 1 included */
    int kind;            /* of the user list */
    int negative;
    int64_t* gis;        /* sorted, unique */
    int ngis;
    char** sis;          /* sorted (bytes), unique */
    int nsis;
    int64_t* taxids;     /* sorted, unique: the taxids found in the database */
    int ntaxids;
    int idset;           /* the traceback checks for excluded sequences */
    int have_user;       /* a user list (id filtering of the deflines) */
    /* alias-file lists attached to the volumes (AttachVolumeGiList) */
    struct NodeList** lists;
    int nlists;
    struct NodeList*** vol_lists;
    int* vol_nlists;
    /* CSeqDBImpl::x_GetOidList: a single top-level alias node whose only
       filter is an OID range also sets the iteration range */
    int range_cond, range_b, range_e;
    int restricted;      /* the range limits the iteration (no totals scan
                            ran in the constructor, which resets it) */
} DbFilter;

/* an alias file's id list (CSeqDBNodeFileIdList): its ids, and the OIDs
   they translate to (once, in the first volume that has them) */
typedef struct NodeList {
    char* path;
    int type;            /* AM_GILIST, AM_SILIST, AM_TAXIDLIST */
    int64_t* gis;        /* sorted, unique */
    int ngis;
    char** sis;          /* sorted, unique */
    int nsis;
    int64_t* taxids;     /* sorted, unique */
    int ntaxids;
    int* oid;            /* per gi / si: global OID, -1 */
} NodeList;

static DbFilter* F(const BlastDb* db) { return (DbFilter*)db->filter; }

int dblist_opts_any(const DbListOpts* o)
{
    return o->gilist || o->seqidlist || o->taxids || o->taxidlist || o->negative_gilist ||
           o->negative_seqidlist || o->negative_taxids || o->negative_taxidlist;
}

/* ------------------------------------------------------------------ */
/* messages                                                            */
/* ------------------------------------------------------------------ */

static void db_error(const char* fmt, ...) CB_NORETURN CB_PRINTF(1, 2);
static void db_error(const char* fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fputs("BLAST Database error: ", stderr);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    va_end(ap);
    exit(2);
}

static void opt_error(const char* msg) CB_NORETURN;
static void opt_error(const char* msg)
{
    fprintf(stderr, "BLAST query/options error: %s\nPlease refer to the BLAST+ user manual.\n",
            msg);
    exit(1);
}

/* A list file that does not exist. NCBI BLAST+ does not catch the
   CMemoryFile exception here and exits with status 255 and a C++ exception
   dump that does not even name the file; cblast says which file is
   missing (README, "Known differences"). */
static void map_error(const char* what, const char* path) CB_NORETURN;
static void map_error(const char* what, const char* path)
{
    die("cannot read %s '%s' (no such file)", what, path);
}

/* ------------------------------------------------------------------ */
/* small helpers                                                       */
/* ------------------------------------------------------------------ */

static int cmp_i64(const void* a, const void* b)
{
    int64_t x = *(const int64_t*)a, y = *(const int64_t*)b;
    return (x > y) - (x < y);
}

static int cmp_str(const void* a, const void* b)
{
    return strcmp(*(char* const*)a, *(char* const*)b);
}

static void uniq_i64(int64_t* v, int* n)
{
    if (*n < 2) return;
    qsort(v, (size_t)*n, sizeof *v, cmp_i64);
    int u = 1;
    for (int i = 1; i < *n; i++)
        if (v[i] != v[u - 1]) v[u++] = v[i];
    *n = u;
}

static void uniq_str(char** v, int* n)
{
    if (*n < 2) return;
    qsort(v, (size_t)*n, sizeof *v, cmp_str);
    int u = 1;
    for (int i = 1; i < *n; i++) {
        if (strcmp(v[i], v[u - 1])) v[u++] = v[i];
        else free(v[i]);
    }
    *n = u;
}

static int has_i64(const int64_t* v, int n, int64_t x)
{
    return n > 0 && bsearch(&x, v, (size_t)n, sizeof *v, cmp_i64) != NULL;
}

static int has_str(char* const* v, int n, const char* s)
{
    return n > 0 && bsearch(&s, v, (size_t)n, sizeof *v, cmp_str) != NULL;
}

static char* lower_dup(const char* s)
{
    char* r = xstrdup(s);
    for (char* c = r; *c; c++) *c = (char)tolower((unsigned char)*c);
    return r;
}

static uint64_t le64(const unsigned char* p)
{
    uint64_t v = 0;
    for (int i = 7; i >= 0; i--) v = v << 8 | p[i];
    return v;
}

static uint32_t le32(const unsigned char* p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

/* ------------------------------------------------------------------ */
/* version 5 lookup files (one set per LMDB database)                  */
/* ------------------------------------------------------------------ */

typedef struct {
    char* path;     /* <db>.pdb */
    int oid_base, oid_end;
    LmdbFile lmdb;
    LmdbDb acc2oid;
    int have_lmdb, have_acc;
} Lmdb;

typedef struct {
    Lmdb* e;
    int n;
} LmdbSet;

static void lmdb_set_open(const BlastDb* db, LmdbSet* s)
{
    memset(s, 0, sizeof *s);
    char mol = db->is_prot ? 'p' : 'n';
    for (int i = 0; i < db->nvols; i++) {
        const DbVolume* v = &db->vols[i];
        char* lp = dbindex_lmdb_path(v->base, mol);
        if (!lp) continue;
        if (s->n && !strcmp(s->e[s->n - 1].path, lp)) {
            s->e[s->n - 1].oid_end = v->oid_base + v->num_oids;
            free(lp);
            continue;
        }
        s->e = xrealloc(s->e, (size_t)(s->n + 1) * sizeof *s->e);
        Lmdb* l = &s->e[s->n++];
        memset(l, 0, sizeof *l);
        l->path = lp;
        l->oid_base = v->oid_base;
        l->oid_end = v->oid_base + v->num_oids;
        if (!lmdb_open(&l->lmdb, lp)) {
            l->have_lmdb = 1;
            l->have_acc = !lmdb_named_db(&l->lmdb, "acc2oid", &l->acc2oid);
        }
    }
}

static void lmdb_set_close(LmdbSet* s)
{
    for (int i = 0; i < s->n; i++) {
        if (s->e[i].have_lmdb) lmdb_close(&s->e[i].lmdb);
        free(s->e[i].path);
    }
    free(s->e);
}

/* "<db>.p<ext>" next to the LMDB file */
static char* side_path(const Lmdb* l, const char* ext)
{
    size_t n = strlen(l->path);
    char* p = xmalloc(n + 4);
    memcpy(p, l->path, n - 2);
    strcpy(p + n - 2, ext);
    return p;
}

/* GetDBFileNames: the LMDB databases' names, as the message gives them */
static char* lmdb_names(const LmdbSet* s)
{
    Buf b = {0};
    for (int i = 0; i < s->n; i++) {
        const char* p = s->e[i].path;
        const char* base = pf_last_dir_sep(p);
        base = base ? base + 1 : p;
        if (i) buf_putc(&b, ' ');
        buf_put(&b, base, strlen(base) - 4);
    }
    buf_putc(&b, 0);
    return (char*)b.data;
}

static void first_value(const unsigned char* val, size_t len, void* arg)
{
    int* oid = arg;
    if (*oid < 0 && len == 4) *oid = (int)le32(val);
}

/* CSeqDBLMDB::GetOids: the first OID of an exact key, -1 if absent */
static int acc_to_oid(const Lmdb* l, const char* key)
{
    int oid = -1;
    if (l->have_acc) lmdb_get(&l->lmdb, &l->acc2oid, key, strlen(key), first_value, &oid);
    return oid;
}

/* CLookupTaxIds over <db>.pot: Uint8 count, Uint8 end index per OID (in
   Int4 units), then the Int4 taxids */
typedef struct {
    PfMap m;
    uint64_t n;
    const unsigned char* data;
    uint64_t ndata;
} OidTax;

static int oidtax_open(const Lmdb* l, OidTax* t)
{
    char* p = side_path(l, "ot");
    int rc = pf_map(p, &t->m);
    free(p);
    if (rc) return -1;
    if (t->m.len < 8) {
        pf_unmap(&t->m);
        return -1;
    }
    t->n = le64(t->m.data);
    if (t->n > (t->m.len - 8) / 8) {
        pf_unmap(&t->m);
        return -1;
    }
    t->data = t->m.data + 8 + 8 * t->n;
    t->ndata = (t->m.len - 8 - 8 * t->n) / 4;
    return 0;
}

/* the taxids of a local OID: [*b, *e) in Int4 units */
static void oidtax_range(const OidTax* t, uint64_t oid, uint64_t* b, uint64_t* e)
{
    *b = *e = 0;
    if (oid >= t->n) return;
    uint64_t end = le64(t->m.data + 8 + 8 * oid);
    uint64_t beg = oid ? le64(t->m.data + 8 + 8 * (oid - 1)) : 0;
    if (end > t->ndata) end = t->ndata;
    if (beg > end) beg = end;
    *b = beg;
    *e = end;
}

static int32_t oidtax_at(const OidTax* t, uint64_t i) { return (int32_t)le32(t->data + 4 * i); }

/* CLookupSeqIds over <db>.pos: Uint8 count, Uint8 end offset per OID,
   then per id a length byte (0xFF: a Uint4 length follows) and the id */
typedef struct {
    PfMap m;
    uint64_t n;
    const unsigned char* data;
    size_t ndata;
} OidIds;

static int oidids_open(const Lmdb* l, OidIds* t)
{
    char* p = side_path(l, "os");
    int rc = pf_map(p, &t->m);
    free(p);
    if (rc) return -1;
    if (t->m.len < 8) {
        pf_unmap(&t->m);
        return -1;
    }
    t->n = le64(t->m.data);
    if (t->n > (t->m.len - 8) / 8) {
        pf_unmap(&t->m);
        return -1;
    }
    t->data = t->m.data + 8 + 8 * t->n;
    t->ndata = t->m.len - 8 - 8 * t->n;
    return 0;
}

static void oidids_get(const OidIds* t, uint64_t oid, StrList* out)
{
    if (oid >= t->n) return;
    uint64_t end = le64(t->m.data + 8 + 8 * oid);
    uint64_t pos = oid ? le64(t->m.data + 8 + 8 * (oid - 1)) : 0;
    if (end > t->ndata) end = t->ndata;
    while (pos < end) {
        uint32_t len = t->data[pos++];
        if (len == 0xFF) {
            if (pos + 4 > end) break;
            len = le32(t->data + pos);
            pos += 4;
        }
        if (pos + len > end) break;
        strlist_add(out, xstrndup((const char*)t->data + pos, len));
        pos += len;
    }
}

/* ------------------------------------------------------------------ */
/* ids as NCBI compares them                                           */
/* ------------------------------------------------------------------ */

static int is_textseq(int t)
{
    switch (t) {
    case SID_GENBANK: case SID_EMBL: case SID_DDBJ: case SID_TPG: case SID_TPE: case SID_TPD:
    case SID_OTHER: case SID_SWISSPROT: case SID_GPIPE: case SID_PIR: case SID_PRF:
        return 1;
    }
    return 0;
}

/* GetBlastSeqIdString */
static char* blast_seqid_string(const SeqId* id, int with_version)
{
    Buf b = {0};
    if (id->type == SID_PIR || id->type == SID_PRF) seqid_fasta_string(id, &b);
    else seqid_label_content(id, with_version, &b);
    buf_putc(&b, 0);
    return (char*)b.data;
}

/* SeqDB_SimplifySeqid(id, NULL): the string key, "" if none */
static char* simplify_seqid(const SeqId* id)
{
    Buf b = {0};
    char tmp[32];
    switch (id->type) {
    case SID_GI:
        break;
    case SID_GIBBSQ:
        snprintf(tmp, sizeof tmp, "%lld", (long long)id->num);
        buf_put(&b, tmp, strlen(tmp));
        break;
    case SID_GENERAL:
        if (id->db && (!strcmp(id->db, "BL_ORD_ID") || !strcmp(id->db, "PIG") ||
                       !strcmp(id->db, "ti")))
            break;
        if ((id->db && !strcasecmp(id->db, "GNOMON")) || id->is_num) {
            /* AsFastaString / the FASTA label, lower case */
            seqid_fasta_string(id, &b);
        } else {
            buf_put(&b, id->str ? id->str : "", id->str ? strlen(id->str) : 0);
        }
        break;
    case SID_LOCAL:
        if (id->is_num) {
            snprintf(tmp, sizeof tmp, "lcl|%lld", (long long)id->num);
            buf_put(&b, tmp, strlen(tmp));
        } else if (id->str) {
            buf_put(&b, id->str, strlen(id->str));
        }
        break;
    default:
        if (is_textseq(id->type)) {
            if (id->acc && *id->acc) {
                buf_put(&b, id->acc, strlen(id->acc));
                if (id->has_version) {
                    snprintf(tmp, sizeof tmp, ".%d", id->version);
                    buf_put(&b, tmp, strlen(tmp));
                }
            } else if (id->name && *id->name) {
                buf_put(&b, id->name, strlen(id->name));
            }
        } else {
            seqid_fasta_string(id, &b);
        }
        break;
    }
    buf_putc(&b, 0);
    char* s = (char*)b.data;
    for (char* c = s; *c; c++) *c = (char)tolower((unsigned char)*c);
    return s;
}

static int is_ti(const SeqId* id)
{
    return id->type == SID_GENERAL && id->db && !strcmp(id->db, "ti");
}

/* CSeqDBGiList::FindId / CSeqDBNegativeList::FindId */
static int list_find_id(char* const* sis, int nsis, const int64_t* gis, int ngis,
                        const SeqId* id, int* match_type)
{
    if (id->type == SID_GI) {
        *match_type = ngis > 0;
        return has_i64(gis, ngis, id->num);
    }
    if (is_ti(id)) {
        *match_type = 0; /* no ti lists */
        return 0;
    }
    *match_type = nsis > 0;
    if (!nsis) return 0;
    int found = 0;
    char* s = blast_seqid_string(id, 1);
    found = has_str(sis, nsis, s);
    free(s);
    if (found) return 1;
    s = blast_seqid_string(id, 0);
    found = has_str(sis, nsis, s);
    free(s);
    if (found) return 1;
    s = simplify_seqid(id);
    found = has_str(sis, nsis, s);
    if (!found) {
        char* dot = strchr(s, '.');
        if (dot) {
            *dot = 0;
            found = has_str(sis, nsis, s);
        }
    }
    free(s);
    return found;
}

/* s_IncludeDefline_Taxid */
static int defline_has_taxid(const Defline* d, const int64_t* taxids, int n)
{
    if (d->has_taxid && has_i64(taxids, n, d->taxid)) return 1;
    for (int i = 0; i < d->nlinks; i++)
        if (has_i64(taxids, n, d->links[i])) return 1;
    return 0;
}

/* s_IncludeDefline_NegativeTaxid: some taxid of the defline (GetTaxIds:
   taxid and links, 0 dropped from a set of several) is not listed */
static int defline_keeps_negative_taxid(const Defline* d, const int64_t* taxids, int n)
{
    int64_t* set = xmalloc((size_t)(d->nlinks + 1) * sizeof *set);
    int k = 0;
    if (d->has_taxid) set[k++] = d->taxid;
    for (int i = 0; i < d->nlinks; i++) set[k++] = d->links[i];
    uniq_i64(set, &k);
    if (k > 1) {
        int u = 0;
        for (int i = 0; i < k; i++)
            if (set[i] != 0) set[u++] = set[i];
        k = u;
    }
    int keep = k > n;
    for (int i = 0; i < k && !keep; i++)
        if (!has_i64(taxids, n, set[i])) keep = 1;
    free(set);
    return keep;
}

/* ------------------------------------------------------------------ */
/* header filtering and exclusion                                      */
/* ------------------------------------------------------------------ */

int dbfilter_included(const BlastDb* db, int oid)
{
    const DbFilter* f = F(db);
    if (!f) return 1;
    if (f->restricted && (oid < f->range_b || oid >= f->range_e)) return 0;
    return f->incl[oid];
}

/* The OIDs a loop "for (oid = 0; CheckOrFindOID(oid); oid++)" visits over
   a mask of n OIDs with the iteration range [b, e): when the first call
   sets the OID list up, it is checked against the whole range, and a jump
   over excluded OIDs may land on e. */
typedef void (*OidFn)(int oid, void* arg);

static void walk_oids(const unsigned char* incl, int n, int b, int e, int first, OidFn fn,
                      void* arg)
{
    int oid = 0;
    for (;;) {
        int lo = first ? 0 : b, hi = first ? n : e;
        if (oid < lo) oid = lo;
        if (oid >= hi) break;
        while (oid < n && !incl[oid]) oid++;
        if (oid >= n || oid > e) break;
        fn(oid, arg);
        oid++;
        first = 0;
    }
}

static void add_oid(int oid, void* arg)
{
    unsigned char* set = arg;
    set[oid] = 1;
}

unsigned char* dbfilter_walk(const BlastDb* db, int first)
{
    const DbFilter* f = F(db);
    if (!f || !f->restricted) return NULL;
    unsigned char* set = xcalloc((size_t)db->num_oids + 1, 1);
    walk_oids(f->incl, db->num_oids, f->range_b, f->range_e, first, add_oid, set);
    return set;
}

void dbfilter_deflines(const BlastDb* db, int oid, DeflineSet* ds)
{
    const DbFilter* f = F(db);
    if (!f) return;
    int vol = 0;
    if (f->vol_nlists) {
        int local;
        vol = (int)(blastdb_volume(db, oid, &local) - db->vols);
    }
    int nvl = f->vol_nlists ? f->vol_nlists[vol] : 0;
    NodeList* const* vl = nvl ? f->vol_lists[vol] : NULL;
    /* x_HaveIdFilter: a user list or lists attached to the volume */
    if (!f->have_user && !nvl) return;
    int user_ids = f->have_user && !f->negative && (f->ngis || f->nsis);
    int neg_ids = f->have_user && f->negative && (f->ngis || f->nsis);
    int k = 0;
    for (int i = 0; i < ds->n; i++) {
        Defline* d = &ds->lines[i];
        int have_user = 0;
        int have_vol = 0;
        for (int j = 0; j < d->nids && !(have_user && have_vol); j++) {
            const SeqId* id = &d->ids[j];
            int match_type = 0;
            if (!have_user) {
                if (user_ids) {
                    have_user = list_find_id(f->sis, f->nsis, f->gis, f->ngis, id, &match_type);
                } else if (neg_ids) {
                    int found = list_find_id(f->sis, f->nsis, f->gis, f->ngis, id, &match_type);
                    have_user = !found && match_type;
                } else {
                    have_user = 1;
                }
            }
            if (!have_vol) {
                if (!nvl) have_vol = 1;
                for (int l = 0; l < nvl && !have_vol; l++)
                    have_vol = list_find_id(vl[l]->sis, vl[l]->nsis, vl[l]->gis, vl[l]->ngis, id,
                                            &match_type);
            }
        }
        int keep = have_user && have_vol;
        if (keep && f->have_user && !f->negative && f->ntaxids)
            keep = defline_has_taxid(d, f->taxids, f->ntaxids);
        /* a volume's taxid list may take a defline in */
        for (int l = 0; l < nvl && !keep; l++)
            if (vl[l]->ntaxids) keep = defline_has_taxid(d, vl[l]->taxids, vl[l]->ntaxids);
        if (keep && f->have_user && f->negative && f->ntaxids)
            keep = defline_keeps_negative_taxid(d, f->taxids, f->ntaxids);
        if (keep) ds->lines[k++] = *d;
        else defline_free(d);
    }
    ds->n = k;
}

void dbfilter_drop_unnamed(const BlastDb* db, BlastHSPResults* results)
{
    const DbFilter* f = F(db);
    if (!f || !results) return;
    for (int q = 0; q < results->num_queries; q++) {
        BlastHitList* hl = results->hitlist_array[q];
        if (!hl) continue;
        int k = 0;
        for (int i = 0; i < hl->hsplist_count; i++) {
            BlastHSPList* hsps = hl->hsplist_array[i];
            DeflineSet ds;
            int unnamed = 0;
            if (blastdb_deflines(db, hsps->oid, &ds) == 0) {
                unnamed = ds.n == 0;
                defline_set_free(&ds);
            }
            if (unnamed) Blast_HSPListFree(hsps);
            else hl->hsplist_array[k++] = hsps;
        }
        hl->hsplist_count = k;
    }
}

int dbfilter_excluded(const BlastDb* db, int oid)
{
    const DbFilter* f = F(db);
    if (!f || !f->idset) return 0;
    DeflineSet ds;
    if (blastdb_deflines(db, oid, &ds)) return 0;
    int excluded = ds.n == 0;
    defline_set_free(&ds);
    return excluded;
}

/* ------------------------------------------------------------------ */
/* building the mask                                                   */
/* ------------------------------------------------------------------ */

static void read_list(const char* name, int kind, IdList* l, int text_only)
{
    char* path = blastdb_resolve_file(name);
    if (!path)
        map_error(kind == LK_GI ? "the gi list" : kind == LK_TAX ? "the taxid list"
                                                                 : "the seqid list", name);
    char* err = NULL;
    int rc = kind == LK_GI ? idlist_read_gis(path, l, &err) : idlist_read_sis(path, text_only, l, &err);
    free(path);
    if (rc) db_error("%s", err);
}

/* the user's positive gi list: GiToOid per gi */
static void positive_gis(const BlastDb* db, DbFilter* f, DbIndex* ix)
{
    for (int v = 0; v < db->nvols; v++)
        if (!dbindex_vol_has_gi(ix, v)) {
            char* abs = pf_absolute_path(db->vols[v].base);
            db_error("GI list specified but no ISAM file found for GI in %s",
                     abs ? abs : db->vols[v].base);
        }
    unsigned char* hit = xcalloc((size_t)db->num_oids + 1, 1);
    for (int i = 0; i < f->ngis; i++) {
        int oid = dbindex_find_gi(ix, f->gis[i]);
        if (oid >= 0 && oid < db->num_oids) hit[oid] = 1;
    }
    for (int o = 0; o < db->num_oids; o++) f->incl[o] &= hit[o];
    free(hit);
}

/* the negative gi or (version 4) seqid list over the ISAM indices: an OID
   is dropped when an indexed id of it is listed and none is unlisted; OIDs
   past the last indexed one are dropped too (CSeqDBNegativeList) */
typedef struct {
    unsigned char *vis, *inc;
    int max;
    int base;
    const DbFilter* f;
    /* string index records of the volume, for the version lookahead */
    char** keys;
    int* oids;
    unsigned char* page_end;
    size_t n, cap;
} NegScan;

static void neg_mark(NegScan* s, int oid, int listed)
{
    oid += s->base;
    if (oid + 1 > s->max) s->max = oid + 1;
    if (listed) s->vis[oid] = 1;
    else s->inc[oid] = 1;
}

static void neg_gi(int64_t gi, int oid, void* arg)
{
    NegScan* s = arg;
    neg_mark(s, oid, has_i64(s->f->gis, s->f->ngis, gi));
}

static void neg_str(const char* key, size_t klen, int oid, int page_end, void* arg)
{
    NegScan* s = arg;
    if (s->n == s->cap) {
        s->cap = s->cap ? 2 * s->cap : 1024;
        s->keys = xrealloc(s->keys, s->cap * sizeof *s->keys);
        s->oids = xrealloc(s->oids, s->cap * sizeof *s->oids);
        s->page_end = xrealloc(s->page_end, s->cap);
    }
    s->keys[s->n] = xstrndup(key, klen);
    s->oids[s->n] = oid;
    s->page_end[s->n] = (unsigned char)page_end;
    s->n++;
}

/* s_IsSameAccession(next, cur): cur has no version and next is cur.N */
static int same_accession(const char* next, const char* cur)
{
    if (strchr(cur, '.')) return 0;
    const char* dot = strchr(next, '.');
    if (!dot) return 0;
    return (size_t)(dot - next) == strlen(cur) && !strncmp(next, cur, strlen(cur));
}

static void negative_isam(const BlastDb* db, DbFilter* f, DbIndex* ix)
{
    NegScan s;
    memset(&s, 0, sizeof s);
    s.vis = xcalloc((size_t)db->num_oids + 1, 1);
    s.inc = xcalloc((size_t)db->num_oids + 1, 1);
    s.f = f;
    for (int v = 0; v < db->nvols; v++) {
        s.base = db->vols[v].oid_base;
        if (f->ngis) {
            if (!dbindex_vol_has_gi(ix, v)) {
                char* abs = pf_absolute_path(db->vols[v].base);
                db_error("GI list specified but no ISAM file found for GI in %s",
                         abs ? abs : db->vols[v].base);
            }
            dbindex_each_gi(ix, v, neg_gi, &s);
            continue;
        }
        s.n = 0;
        dbindex_each_string(ix, v, neg_str, &s);
        for (size_t i = 0; i < s.n; i++) {
            int found = has_str(f->sis, f->nsis, s.keys[i]);
            int same_next = !s.page_end[i] && i + 1 < s.n && same_accession(s.keys[i + 1], s.keys[i]);
            if (found) {
                neg_mark(&s, s.oids[i], 1);
                if (same_next) i++;
            } else if (!same_next) {
                neg_mark(&s, s.oids[i], 0);
            }
        }
        for (size_t i = 0; i < s.n; i++) free(s.keys[i]);
    }
    for (int o = 0; o < db->num_oids; o++)
        if (o >= s.max || (s.vis[o] && !s.inc[o])) f->incl[o] = 0;
    free(s.keys);
    free(s.oids);
    free(s.page_end);
    free(s.vis);
    free(s.inc);
}

/* the user's seqid list on a version 4 database: one OID per id through
   the string indices (the largest volume first) */
static void positive_sis_v4(const BlastDb* db, DbFilter* f, DbIndex* ix)
{
    unsigned char* hit = xcalloc((size_t)db->num_oids + 1, 1);
    if (ix) {
        for (int i = 0; i < f->nsis; i++) {
            if (!*f->sis[i]) continue;
            int* oids = NULL;
            int n = 0;
            dbindex_find_string(ix, f->sis[i], &oids, &n);
            if (n) {
                /* within the first volume found, the last record */
                int dummy;
                const DbVolume* v0 = blastdb_volume(db, oids[0], &dummy);
                int pick = oids[0];
                for (int k = 1; k < n; k++)
                    if (blastdb_volume(db, oids[k], &dummy) == v0) pick = oids[k];
                if (pick < db->num_oids) hit[pick] = 1;
            }
            free(oids);
        }
    }
    for (int o = 0; o < db->num_oids; o++) f->incl[o] &= hit[o];
    free(hit);
}

/* the user's seqid list on a version 5 database: acc2oid, a later LMDB
   database's OID winning */
static void positive_sis_v5(const BlastDb* db, DbFilter* f, const LmdbSet* ls)
{
    unsigned char* hit = xcalloc((size_t)db->num_oids + 1, 1);
    for (int i = 0; i < f->nsis; i++) {
        int pick = -1;
        for (int e = 0; e < ls->n; e++) {
            int oid = acc_to_oid(&ls->e[e], f->sis[i]);
            if (oid >= 0) pick = ls->e[e].oid_base + oid;
        }
        if (pick >= 0 && pick < db->num_oids) hit[pick] = 1;
    }
    for (int o = 0; o < db->num_oids; o++) f->incl[o] &= hit[o];
    free(hit);
}

/* s_CompareIdList: are all of the OID's ids (file) covered by the listed
   ones (input, sorted)? */
static int is_pdb_mol(const char* s)
{
    return strlen(s) == 4 && isdigit((unsigned char)s[0]) && isalnum((unsigned char)s[1]) &&
           isalnum((unsigned char)s[2]) && isalnum((unsigned char)s[3]);
}

static char* strip_version(const char* s)
{
    const char* dot = strrchr(s, '.');
    if (dot && dot[1]) {
        const char* c = dot + 1;
        while (isdigit((unsigned char)*c)) c++;
        if (!*c) return xstrndup(s, (size_t)(dot - s));
    }
    return xstrdup(s);
}

static int compare_id_list(const StrList* file, char* const* input, int nin)
{
    int fi = 0, ii = 0;
    while (fi < file->n && ii < nin) {
        const char* fs = file->items[fi];
        const char* is = input[ii];
        if (!strcmp(fs, is)) {
            fi++;
            ii++;
            continue;
        }
        if (is_pdb_mol(is)) {
            const char* us = strchr(fs, '_');
            if (us && (size_t)(us - fs) == 4 && !strncmp(fs, is, 4)) {
                fi++;
                /* (find_first_of: the first letter is any of the id's) */
                while (fi < file->n && strchr(is, file->items[fi][0])) fi++;
                while (ii < nin && strchr(is, input[ii][0])) ii++;
                continue;
            }
        } else {
            char* nover = strip_version(fs);
            int eq = !strcmp(nover, is);
            free(nover);
            if (eq) {
                ii++;
                if (ii < nin && !strcmp(fs, input[ii])) ii++;
                fi++;
                continue;
            }
        }
        break;
    }
    return fi == file->n;
}

typedef struct {
    int oid;
    const char* id;
} OidId;

static int cmp_oidid(const void* a, const void* b)
{
    const OidId* x = a;
    const OidId* y = b;
    if (x->oid != y->oid) return x->oid < y->oid ? -1 : 1;
    return strcmp(x->id, y->id);
}

static void negative_sis_v5(const BlastDb* db, DbFilter* f, const LmdbSet* ls)
{
    for (int e = 0; e < ls->n; e++) {
        const Lmdb* l = &ls->e[e];
        OidId* pairs = xmalloc((size_t)(f->nsis + 1) * sizeof *pairs);
        int np = 0;
        for (int i = 0; i < f->nsis; i++) {
            int oid = acc_to_oid(l, f->sis[i]);
            if (oid >= 0) pairs[np++] = (OidId){oid, f->sis[i]};
        }
        if (np) {
            qsort(pairs, (size_t)np, sizeof *pairs, cmp_oidid);
            OidIds t;
            if (oidids_open(l, &t)) map_error("the database's OID-to-id table", l->path);
            const char** in = xmalloc((size_t)np * sizeof *in);
            for (int i = 0; i < np;) {
                int oid = pairs[i].oid;
                int nin = 0;
                for (; i < np && pairs[i].oid == oid; i++) in[nin++] = pairs[i].id;
                StrList file = {0};
                oidids_get(&t, (uint64_t)oid, &file);
                if (compare_id_list(&file, (char* const*)in, nin)) {
                    int g = l->oid_base + oid;
                    if (g < db->num_oids) f->incl[g] = 0;
                }
                strlist_free(&file);
            }
            free(in);
            pf_unmap(&t.m);
        }
        free(pairs);
    }
}

/* the taxid lists through <db>.pot (as the .ptf/.pto index finds them) */
static void taxid_lists(const BlastDb* db, DbFilter* f, const LmdbSet* ls)
{
    int64_t* found = NULL;
    int nfound = 0;
    int any = 0;
    unsigned char* hit = xcalloc((size_t)db->num_oids + 1, 1);
    int nuser = f->ntaxids;
    for (int e = 0; e < ls->n; e++) {
        const Lmdb* l = &ls->e[e];
        OidTax t;
        if (oidtax_open(l, &t)) {
            char* names = lmdb_names(ls);
            db_error("No taxonomy info found in %s", names);
        }
        for (uint64_t o = 0; o < t.n; o++) {
            uint64_t b, en;
            oidtax_range(&t, o, &b, &en);
            int has = 0, all = 1;
            for (uint64_t i = b; i < en; i++) {
                int32_t tx = oidtax_at(&t, i);
                if (has_i64(f->taxids, f->ntaxids, tx)) {
                    has = 1;
                    found = xrealloc(found, (size_t)(nfound + 1) * sizeof *found);
                    found[nfound++] = tx;
                } else {
                    all = 0;
                }
            }
            int g = l->oid_base + (int)o;
            if (!has || g >= db->num_oids) continue;
            any = 1;
            /* negative: dropped when every taxid of the OID is listed */
            hit[g] = f->negative ? (en - b <= (uint64_t)nuser && all) : 1;
        }
        pf_unmap(&t.m);
    }
    if (!any) {
        char* names = lmdb_names(ls);
        if (!f->negative)
            db_error("Taxonomy ID(s) not found in the %s database%s.", names, ls->n > 1 ? "s" : "");
        fprintf(stderr, "Taxonomy ID(s) not found in the %s database%s.\n", names,
                ls->n > 1 ? "s" : "");
        free(names);
    }
    for (int o = 0; o < db->num_oids; o++) {
        if (f->negative) {
            if (hit[o]) f->incl[o] = 0;
        } else {
            f->incl[o] &= hit[o];
        }
    }
    free(hit);
    /* the lists hold the taxids found from now on */
    uniq_i64(found, &nfound);
    free(f->taxids);
    f->taxids = found;
    f->ntaxids = nfound;
}

/* ------------------------------------------------------------------ */
/* alias-file filters (CSeqDBOIDList::x_ComputeFilters)                */
/* ------------------------------------------------------------------ */

typedef struct {
    BlastDb* db;
    DbFilter* f;
    DbIndex* ix;
    const LmdbSet* ls;
    int v5;
    int report;          /* the report's counts: no user lists, nothing attached */
    const int* base;     /* the volumes' first OIDs for FIRST_OID/LAST_OID (NULL:
                            DbVolume.oid_base) */
} AliasCtx;

static NodeList* node_list(AliasCtx* c, const AliasMask* m, int raw_sis)
{
    DbFilter* f = c->f;
    for (int i = 0; i < f->nlists; i++)
        if (f->lists[i]->type == m->type && !strcmp(f->lists[i]->path, m->path)) return f->lists[i];
    NodeList* nl = xcalloc(1, sizeof *nl);
    nl->path = xstrdup(m->path);
    nl->type = m->type;
    IdList l;
    memset(&l, 0, sizeof l);
    char* err = NULL;
    int rc = 0;
    if (!file_exists(m->path)) map_error("the list file named in an alias file", m->path);
    if (m->type == AM_GILIST) {
        rc = idlist_read_gis(m->path, &l, &err);
        nl->gis = l.gis;
        nl->ngis = l.ngis;
        l.gis = NULL;
        uniq_i64(nl->gis, &nl->ngis);
    } else if (m->type == AM_TAXIDLIST) {
        rc = idlist_read_taxid_file(m->path, &l, &err);
        nl->taxids = l.taxids;
        nl->ntaxids = l.ntaxids;
        l.taxids = NULL;
    } else {
        /* version 4: the text list, as ISAM keys; version 5: the ids as read */
        rc = idlist_read_sis(m->path, !raw_sis, &l, &err);
        nl->sis = xmalloc((size_t)(l.nsis + 1) * sizeof *nl->sis);
        for (int i = 0; i < l.nsis; i++)
            nl->sis[nl->nsis++] = raw_sis ? xstrdup(l.sis[i]) : idkey_simplify(l.sis[i], c->db->is_prot);
        uniq_str(nl->sis, &nl->nsis);
    }
    idlist_free(&l);
    if (rc) db_error("%s", err);
    int n = nl->ngis > nl->nsis ? nl->ngis : nl->nsis;
    nl->oid = xmalloc((size_t)(n + 1) * sizeof *nl->oid);
    for (int i = 0; i < n; i++) nl->oid[i] = -1;
    f->lists = xrealloc(f->lists, (size_t)(f->nlists + 1) * sizeof *f->lists);
    f->lists[f->nlists++] = nl;
    return nl;
}

static void attach(DbFilter* f, int vol, NodeList* nl)
{
    for (int i = 0; i < f->vol_nlists[vol]; i++)
        if (f->vol_lists[vol][i] == nl) return;
    f->vol_lists[vol] = xrealloc(f->vol_lists[vol], (size_t)(f->vol_nlists[vol] + 1) * sizeof(NodeList*));
    f->vol_lists[vol][f->vol_nlists[vol]++] = nl;
}

/* CSeqDB_FilterTree::Specialize: the tree of one volume */
typedef struct STree {
    const AliasMask** f;
    int nf;
    struct STree** subs;
    int nsubs;
    int nvols;
} STree;

static void stree_free(STree* t)
{
    if (!t) return;
    for (int i = 0; i < t->nsubs; i++) stree_free(t->subs[i]);
    free(t->subs);
    free(t->f);
    free(t);
}

static void stree_add(STree* t, STree* sub)
{
    t->subs = xrealloc(t->subs, (size_t)(t->nsubs + 1) * sizeof *t->subs);
    t->subs[t->nsubs++] = sub;
}

static STree* specialize(const AliasNode* n, const char* vol)
{
    STree* c = xcalloc(1, sizeof *c);
    c->f = xmalloc((size_t)(n->nmasks + 1) * sizeof *c->f);
    for (int i = 0; i < n->nmasks; i++) c->f[c->nf++] = &n->masks[i];
    for (int i = 0; i < n->nsubs; i++) {
        STree* sub = specialize(n->subs[i], vol);
        if (!sub) continue;
        if (sub->nf) {
            stree_add(c, sub);
        } else {
            for (int k = 0; k < sub->nsubs; k++) stree_add(c, sub->subs[k]);
            c->nvols += sub->nvols;
            sub->nsubs = 0;
            stree_free(sub);
        }
    }
    for (int i = 0; i < n->nvols; i++)
        if (!strcmp(n->vols[i], vol)) c->nvols++;
    while (!c->nf && !c->nvols && c->nsubs == 1) {
        STree* sub = c->subs[0];
        c->nsubs = 0;
        stree_free(c);
        c = sub;
    }
    if (!c->nsubs && !c->nvols) {
        stree_free(c);
        return NULL;
    }
    return c;
}

/* the OIDLIST bitmap: Uint4 (number of OIDs - 1), then a bit per OID from
   the volume's first, the high bit first */
static void oidlist_bits(const AliasMask* m, int vol_n, unsigned char* bits)
{
    PfMap pm;
    if (pf_map(m->path, &pm) != 0 || pm.len < 4)
        map_error("the OID list named in an alias file", m->path);
    uint64_t num = (uint64_t)rd_be32(pm.data) + 1;
    size_t bytes = (size_t)((num + 31) / 32) * 4;
    if (bytes > pm.len - 4) bytes = pm.len - 4;
    for (int i = 0; i < vol_n; i++) {
        size_t b = (size_t)i >> 3;
        bits[i] = b < bytes && (pm.data[4 + b] & (0x80 >> (i & 7)));
    }
    pf_unmap(&pm);
}

/* x_ComputeFilters for one volume: out[i] for its OIDs */
static void compute_filters(AliasCtx* c, const STree* t, int vol, unsigned char* out)
{
    const DbVolume* v = &c->db->vols[vol];
    int n = v->num_oids;
    if (t->nvols) {
        memset(out, 1, (size_t)n);
    } else {
        memset(out, 0, (size_t)n);
        unsigned char* sub = xmalloc((size_t)n + 1);
        for (int i = 0; i < t->nsubs; i++) {
            compute_filters(c, t->subs[i], vol, sub);
            for (int o = 0; o < n; o++) out[o] |= sub[o];
        }
        free(sub);
    }
    unsigned char* bits = xmalloc((size_t)n + 1);
    for (int i = 0; i < t->nf; i++) {
        const AliasMask* m = t->f[i];
        if (m->type == AM_RANGE) {
            int64_t vb = c->base ? c->base[vol] : v->oid_base;
            for (int o = 0; o < n; o++) {
                int64_t g = vb + o;
                if (g < m->first || g >= m->last) out[o] = 0;
            }
            continue;
        }
        if (m->type == AM_TAXIDLIST || (c->v5 && m->type == AM_SILIST)) continue;
        if (m->type == AM_OIDLIST) {
            oidlist_bits(m, n, bits);
        } else {
            /* GetNodeIdList: translated in this volume, attached to it */
            NodeList* nl = node_list(c, m, 0);
            if (m->type == AM_GILIST && !dbindex_vol_has_gi(c->ix, vol))
                db_error("GI list specified but no ISAM file found for GI in %s", v->base);
            if (m->type == AM_SILIST && !dbindex_vol_has_si(c->ix, vol))
                db_error("SI list specified but no ISAM file found for SI in %s", v->base);
            int cnt = m->type == AM_GILIST ? nl->ngis : nl->nsis;
            for (int k = 0; k < cnt; k++) {
                if (nl->oid[k] >= 0) continue;
                int lo = m->type == AM_GILIST ? dbindex_find_gi_vol(c->ix, vol, nl->gis[k])
                                              : dbindex_find_string_vol(c->ix, vol, nl->sis[k]);
                if (lo >= 0) nl->oid[k] = v->oid_base + lo;
            }
            memset(bits, 0, (size_t)n);
            for (int k = 0; k < cnt; k++) {
                int g = nl->oid[k] - v->oid_base;
                if (nl->oid[k] >= 0 && g >= 0 && g < n) bits[g] = 1;
            }
            if (!c->report) attach(c->f, vol, nl);
        }
        for (int o = 0; o < n; o++) out[o] &= bits[o];
    }
    free(bits);
}

/* CSeqDBOIDList::x_ComputeFilters (version 5): SEQIDLIST and TAXIDLIST of
   the volumes' trees, through the LMDB lookups */
static void v5_filters(AliasCtx* c, STree** trees, unsigned char* incl)
{
    const BlastDb* db = c->db;
    DbFilter* f = c->f;
    unsigned char* fb = xmalloc((size_t)db->num_oids + 1);
    memset(fb, 1, (size_t)db->num_oids + 1);
    int any = 0;
    /* the list files in order of appearance, each with its volumes */
    const AliasMask** files = NULL;
    unsigned char** fvols = NULL;
    int nfiles = 0;
    for (int v = 0; v < db->nvols; v++) {
        const STree* t = trees[v];
        for (int i = 0; t && i < t->nf; i++) {
            const AliasMask* m = t->f[i];
            if (m->type != AM_SILIST && m->type != AM_TAXIDLIST) continue;
            int k = 0;
            for (; k < nfiles; k++)
                if (files[k]->type == m->type && !strcmp(files[k]->path, m->path)) break;
            if (k == nfiles) {
                files = xrealloc(files, (size_t)(nfiles + 1) * sizeof *files);
                fvols = xrealloc(fvols, (size_t)(nfiles + 1) * sizeof *fvols);
                files[nfiles] = m;
                fvols[nfiles] = xcalloc((size_t)db->nvols, 1);
                nfiles++;
            }
            fvols[k][v] = 1;
            const DbVolume* dv = &db->vols[v];
            memset(fb + dv->oid_base, 0, (size_t)dv->num_oids);
            any = 1;
        }
    }
    /* seqid lists first, then taxid lists (s_ProcessSeqIdFilters,
       s_ProcessTaxIdFilters) */
    for (int pass = 0; pass < 2; pass++) {
        for (int k = 0; k < nfiles; k++) {
            const AliasMask* m = files[k];
            if ((pass == 0) != (m->type == AM_SILIST)) continue;
            NodeList* nl = node_list(c, m, 1);
            for (int v = 0; v < db->nvols && !c->report; v++)
                if (fvols[k][v]) attach(f, v, nl);
            int user = f->have_user && !c->report;
            int dummy;
            if (m->type == AM_SILIST) {
                for (int i = 0; i < nl->nsis; i++) {
                    const char* acc = nl->sis[i];
                    if (user && f->kind == LK_SI) {
                        int listed = has_str(f->sis, f->nsis, acc);
                        if (f->negative ? listed : !listed) continue;
                    }
                    int pick = -1;
                    for (int e = 0; e < c->ls->n; e++) {
                        int oid = acc_to_oid(&c->ls->e[e], acc);
                        if (oid >= 0) pick = c->ls->e[e].oid_base + oid;
                    }
                    if (pick < 0 || pick >= db->num_oids) continue;
                    int vol = (int)(blastdb_volume(db, pick, &dummy) - db->vols);
                    if (fvols[k][vol]) fb[pick] = 1;
                }
            } else {
                int64_t* tx = xmalloc((size_t)(nl->ntaxids + 1) * sizeof *tx);
                int ntx = 0;
                for (int i = 0; i < nl->ntaxids; i++) {
                    int64_t t = nl->taxids[i];
                    if (user && f->kind == LK_TAX && !f->negative && f->ntaxids &&
                        !has_i64(f->taxids, f->ntaxids, t))
                        continue;
                    if (user && f->kind == LK_TAX && f->negative &&
                        has_i64(f->taxids, f->ntaxids, t))
                        continue;
                    tx[ntx++] = t;
                }
                if (ntx) {
                    int found = 0;
                    for (int e = 0; e < c->ls->n; e++) {
                        const Lmdb* l = &c->ls->e[e];
                        OidTax t;
                        if (oidtax_open(l, &t)) {
                            char* names = lmdb_names(c->ls);
                            db_error("No taxonomy info found in %s", names);
                        }
                        for (uint64_t o = 0; o < t.n; o++) {
                            uint64_t b, en;
                            oidtax_range(&t, o, &b, &en);
                            int has = 0;
                            for (uint64_t i = b; i < en && !has; i++)
                                has = has_i64(tx, ntx, oidtax_at(&t, i));
                            int g = l->oid_base + (int)o;
                            if (!has || g >= db->num_oids) continue;
                            found = 1;
                            int vol = (int)(blastdb_volume(db, g, &dummy) - db->vols);
                            if (fvols[k][vol]) fb[g] = 1;
                        }
                        pf_unmap(&t.m);
                    }
                    if (!found) {
                        char* names = lmdb_names(c->ls);
                        db_error("Taxonomy ID(s) not found in the %s database%s.", names,
                                 c->ls->n > 1 ? "s" : "");
                    }
                }
                free(tx);
            }
        }
    }
    if (any)
        for (int o = 0; o < db->num_oids; o++) incl[o] &= fb[o];
    for (int k = 0; k < nfiles; k++) free(fvols[k]);
    free(files);
    free(fvols);
    free(fb);
}

/* the approximate length NCBI's totals scan uses */
static int approx_length(const BlastDb* db, int oid)
{
    if (db->is_prot) return blastdb_seq_length(db, oid);
    int l;
    const DbVolume* v = blastdb_volume(db, oid, &l);
    uint32_t s = rd_be32(v->seq_off + 4 * (size_t)l);
    uint32_t e = rd_be32(v->amb_off + 4 * (size_t)l);
    int whole = e > s ? (int)(e - s - 1) : 0;
    return whole * 4 + (l & 3);
}

typedef struct {
    const BlastDb* db;
    const int* global;   /* local OID -> global OID (NULL: the same) */
    int64_t n, total;
    int maxl, minl;
} Totals;

static void add_total(int oid, void* arg)
{
    Totals* t = arg;
    int len = approx_length(t->db, t->global ? t->global[oid] : oid);
    t->n++;
    if (len > t->maxl) t->maxl = len;
    if (len < t->minl) t->minl = len;
    t->total += len;
}

/* SetIterationRange(begin, end) */
static void iteration_range(int64_t b, int64_t e, int num, int* rb, int* re)
{
    if (b < 0) b = 0;
    if (e < 0) e = 0;
    if (e == 0 || e > num) e = num;
    if (b > e) b = e;
    *rb = (int)b;
    *re = (int)e;
}

/* the x_GetOidList condition for a tree root */
static int range_condition(const AliasNode* root, int has_filter, int num, int* b, int* e)
{
    if (!has_filter || !root || root->nsubs != 1) return 0;
    const AliasNode* n = root->subs[0];
    if (n->nmasks != 1 || n->masks[0].type != AM_RANGE) return 0;
    iteration_range(n->masks[0].first, n->masks[0].last, num, b, e);
    return 1;
}

static void v5_filters(AliasCtx* c, STree** trees, unsigned char* incl);

/* The report's counts (the formatter opens each database named on its
   own): with alias filters that need a scan, the sequences each database's
   own alias tree includes. */
static void report_totals(AliasCtx* c)
{
    BlastDb* db = c->db;
    AliasCtx rc = *c;
    rc.report = 1;
    int64_t nseq = 0, len = 0;
    unsigned char* incl = xmalloc((size_t)db->num_oids + 1);
    STree** trees = xcalloc((size_t)db->nvols + 1, sizeof *trees);
    int* base = xcalloc((size_t)db->nvols + 1, sizeof *base);
    unsigned char* loc_incl = xmalloc((size_t)db->num_oids + 1);
    int* loc_oid = xmalloc(((size_t)db->num_oids + 1) * sizeof *loc_oid);
    rc.base = base;
    for (int p = 0; p < db->nparts; p++) {
        struct DbPart* part = &db->parts[p];
        if (part->need_scan && part->node) {
            /* the OIDs of the database opened alone */
            int next = 0;
            for (int v = 0; v < db->nvols; v++) {
                base[v] = next;
                for (int k = 0; k < part->nvols; k++)
                    if (!strcmp(part->vols[k], db->vols[v].base)) {
                        next += db->vols[v].num_oids;
                        break;
                    }
            }
            memset(incl, 0, (size_t)db->num_oids + 1);
            for (int v = 0; v < db->nvols; v++) {
                trees[v] = specialize(part->node, db->vols[v].base);
                if (trees[v]) compute_filters(&rc, trees[v], v, incl + db->vols[v].oid_base);
            }
            if (rc.v5) v5_filters(&rc, trees, incl);
            for (int v = 0; v < db->nvols; v++) {
                stree_free(trees[v]);
                trees[v] = NULL;
            }
            /* the part's own OIDs, and its constructor scan */
            int nloc = 0;
            for (int v = 0; v < db->nvols; v++) {
                int mine = 0;
                for (int k = 0; k < part->nvols && !mine; k++)
                    mine = !strcmp(part->vols[k], db->vols[v].base);
                for (int o = 0; mine && o < db->vols[v].num_oids; o++) {
                    int g = db->vols[v].oid_base + o;
                    loc_incl[nloc] = incl[g];
                    loc_oid[nloc++] = g;
                }
            }
            AliasNode root = {0};
            root.subs = &part->node;
            root.nsubs = 1;
            int b, e;
            Totals t = {db, loc_oid, 0, 0, 0, INT32_MAX};
            if (range_condition(&root, 1, nloc, &b, &e))
                walk_oids(loc_incl, nloc, b, e, 1, add_total, &t);
            else
                for (int o = 0; o < nloc; o++)
                    if (loc_incl[o]) add_total(o, &t);
            part->num_seqs = t.n;
            part->seq_len = t.total;
        }
        nseq += part->num_seqs;
        len += part->seq_len;
    }
    free(trees);
    free(base);
    free(loc_incl);
    free(loc_oid);
    free(incl);
    db->num_seqs = nseq;
    db->seq_len = len;
}

static void alias_filters(AliasCtx* c)
{
    const BlastDb* db = c->db;
    DbFilter* f = c->f;
    f->vol_lists = xcalloc((size_t)db->nvols + 1, sizeof *f->vol_lists);
    f->vol_nlists = xcalloc((size_t)db->nvols + 1, sizeof *f->vol_nlists);
    unsigned char* alias = xcalloc((size_t)db->num_oids + 1, 1);
    STree** trees = xcalloc((size_t)db->nvols + 1, sizeof *trees);
    for (int v = 0; v < db->nvols; v++) {
        trees[v] = specialize(db->tree, db->vols[v].base);
        if (trees[v]) compute_filters(c, trees[v], v, alias + db->vols[v].oid_base);
    }
    if (c->v5) v5_filters(c, trees, alias);
    for (int o = 0; o < db->num_oids; o++) f->incl[o] &= alias[o];
    if (db->alias_need_scan) report_totals(c);
    for (int v = 0; v < db->nvols; v++) stree_free(trees[v]);
    free(trees);
    free(alias);
}

/* CSeqDBImpl::x_ScanTotals with approximate lengths */
/* the scan runs in the constructor, before the OID list is set up */
static void scan_totals(BlastDb* db)
{
    const DbFilter* f = F(db);
    Totals t = {db, NULL, 0, 0, 0, INT32_MAX};
    if (f && f->range_cond) {
        walk_oids(f->incl, db->num_oids, f->range_b, f->range_e, 1, add_total, &t);
    } else {
        for (int oid = 0; oid < db->num_oids; oid++)
            if (dbfilter_included(db, oid)) add_total(oid, &t);
    }
    db->search_nseq = t.n;
    db->search_len = t.total;
    db->search_max_len = t.maxl;
    db->search_min_len = t.minl;
}


/* the user's seqids as the database looks them up */
static void prepare_sis(const BlastDb* db, DbFilter* f, IdList* l, int v5, const char* program)
{
    if (v5 && !l->si_binary)
        fprintf(stderr, "Warning: [%s] To obtain better run time performance, please run "
                        "blastdb_aliastool -seqid_file_in <INPUT_FILE_NAME> -seqid_file_out "
                        "<OUT_FILE_NAME> and use <OUT_FILE_NAME> as the argument to -seqidlist\n",
                program);
    if (!v5 && l->si_binary) db_error("Seqidlist is not in BLAST db v4 format");
    f->sis = xmalloc((size_t)(l->nsis + 1) * sizeof *f->sis);
    f->nsis = 0;
    for (int i = 0; i < l->nsis; i++) {
        char* k;
        if (!v5) k = idkey_simplify(l->sis[i], db->is_prot);
        else if (l->si_binary) k = xstrdup(l->sis[i]);
        else k = idkey_v5(l->sis[i], db->is_prot);
        if (k) f->sis[f->nsis++] = k;
    }
    /* a version 5 database looks ids up in its accession table, which has
       no gis: NCBI drops "gi|N" entries without a word, and a list of gis
       only then searches the whole database.  Say so, and stop when nothing
       is left to look up. */
    int dropped = l->nsis - f->nsis;
    if (v5 && dropped > 0 && f->nsis == 0)
        db_error("none of the %d entries of the seqid list can be looked up in a version 5 "
                 "database (gi entries cannot: use -gilist for gis)", dropped);
    if (v5 && dropped > 0)
        fprintf(stderr, "Warning: [%s] %d entr%s of the seqid list ignored: a version 5 "
                        "database has no gis in its accession table (use -gilist for gis)\n",
                program, dropped, dropped == 1 ? "y" : "ies");
    if (v5 && !l->si_binary && f->nsis == 0)
        fprintf(stderr, "Warning: [%s] Empty seqid list\n", program);
    uniq_str(f->sis, &f->nsis);
}

static void user_lists(BlastDb* db, DbFilter* f, const DbListOpts* o, const char* program,
                       DbIndex* ix, const LmdbSet* ls);

void dbfilter_apply(BlastDb* db, const DbListOpts* o, const char* program)
{
    int user = o && dblist_opts_any(o);
    if (!user && !db->alias_filters) return;
    DbFilter* f = xcalloc(1, sizeof *f);
    f->incl = xmalloc((size_t)db->num_oids + 1);
    memset(f->incl, 1, (size_t)db->num_oids + 1);
    int v5 = db->nvols && db->vols[0].version == 5;
    LmdbSet ls;
    lmdb_set_open(db, &ls);
    DbIndex* ix = dbindex_open(db);
    if (user) user_lists(db, f, o, program, ix, &ls);
    db->filter = f;
    if (db->alias_filters) {
        AliasCtx c = {db, f, ix, &ls, v5, 0, NULL};
        alias_filters(&c);
    }
    dbindex_close(ix);
    lmdb_set_close(&ls);
    f->range_cond = range_condition(db->tree, db->alias_filters, db->num_oids, &f->range_b,
                                    &f->range_e);
    int ctor_scan = f->have_user || db->alias_need_scan;
    if (ctor_scan) scan_totals(db);
    f->restricted = f->range_cond && !ctor_scan;
}

/* the user's list: f->incl restricted by it */
static void user_lists(BlastDb* db, DbFilter* f, const DbListOpts* o, const char* program,
                       DbIndex* ix, const LmdbSet* ls)
{
    f->negative = o->negative_gilist || o->negative_seqidlist || o->negative_taxids ||
                  o->negative_taxidlist;
    int v5 = db->nvols && db->vols[0].version == 5;
    IdList l;
    memset(&l, 0, sizeof l);
    if (o->gilist || o->negative_gilist) {
        f->kind = LK_GI;
        read_list(o->gilist ? o->gilist : o->negative_gilist, LK_GI, &l, 0);
        f->gis = l.gis;
        f->ngis = l.ngis;
        l.gis = NULL;
        uniq_i64(f->gis, &f->ngis);
    } else if (o->seqidlist || o->negative_seqidlist) {
        f->kind = LK_SI;
        read_list(o->seqidlist ? o->seqidlist : o->negative_seqidlist, LK_SI, &l, 0);
        prepare_sis(db, f, &l, v5, program);
    } else {
        f->kind = LK_TAX;
        const char* text = o->taxids ? o->taxids
                           : o->taxidlist ? o->taxidlist
                           : o->negative_taxids ? o->negative_taxids
                                                : o->negative_taxidlist;
        int is_file = !(o->taxids || o->negative_taxids);
        char* err = NULL;
        if (idlist_user_taxids(text, is_file, !o->no_taxid_expansion, &l, &err, program))
            opt_error(err);
        f->taxids = l.taxids;
        f->ntaxids = l.ntaxids;
        l.taxids = NULL;
    }
    idlist_free(&l);

    /* an empty list (taxids without the taxonomy database) filters nothing */
    if (f->kind == LK_TAX && f->ntaxids == 0) {
        f->kind = LK_NONE;
        f->negative = 0;
        return;
    }
    if (f->kind == LK_TAX && !v5) db_error("Taxonomy filtering is not supported in v4 BLAST dbs");
    f->have_user = 1;
    if (!f->negative) {
        if (f->kind == LK_GI) positive_gis(db, f, ix);
        else if (f->kind == LK_SI && v5) positive_sis_v5(db, f, ls);
        else if (f->kind == LK_SI) positive_sis_v4(db, f, ix);
        else taxid_lists(db, f, ls);
    } else {
        if (f->kind == LK_GI || (f->kind == LK_SI && !v5)) negative_isam(db, f, ix);
        else if (f->kind == LK_SI) negative_sis_v5(db, f, ls);
        else taxid_lists(db, f, ls);
    }
    /* x_InitIdSet: gi lists and negative seqid lists */
    f->idset = (f->kind == LK_GI && f->ngis) || (f->negative && f->kind == LK_SI && f->nsis);
}

/* CSeqDBImpl::x_CheckOrFindOID; *setup starts at 0 and records that the
   OID list was set up (by the first call), which applies the alias files'
   iteration range */
static int check_or_find(const BlastDb* db, int* oid, int* setup)
{
    const DbFilter* f = F(db);
    int n = db->num_oids;
    if (!f) return *oid >= 0 && *oid < n;
    int lim = f->restricted && *setup;
    int lo = lim ? f->range_b : 0, hi = lim ? f->range_e : n;
    if (*oid < lo) *oid = lo;
    if (*oid >= hi) return 0;
    *setup = 1;
    int e = f->restricted ? f->range_e : n;
    while (*oid < n && !f->incl[*oid]) (*oid)++;
    return *oid < n && *oid <= e;
}

int dbfilter_taxid_oids(const BlastDb* db, const int64_t* taxids, int ntaxids, int** oids,
                        int* noids)
{
    *oids = NULL;
    *noids = 0;
    if (!db->nvols || db->vols[0].version != 5) return -1;
    LmdbSet ls;
    lmdb_set_open(db, &ls);
    unsigned char* raw = xcalloc((size_t)db->num_oids + 1, 1);
    int any = 0;
    for (int e = 0; e < ls.n; e++) {
        const Lmdb* l = &ls.e[e];
        OidTax t;
        if (oidtax_open(l, &t)) {
            char* names = lmdb_names(&ls);
            db_error("No taxonomy info found in %s", names);
        }
        for (uint64_t o = 0; o < t.n; o++) {
            uint64_t b, en;
            oidtax_range(&t, o, &b, &en);
            int has = 0;
            for (uint64_t i = b; i < en && !has; i++) has = has_i64(taxids, ntaxids, oidtax_at(&t, i));
            if (!has) continue;
            any = 1;
            int g = l->oid_base + (int)o;
            if (g < db->num_oids) raw[g] = 1;
        }
        pf_unmap(&t.m);
    }
    if (!any) {
        free(raw);
        char* names = lmdb_names(&ls);
        int many = ls.n > 1;
        lmdb_set_close(&ls);
        fprintf(stderr, "Error: [blastdbcmd] Taxonomy ID(s) not found in the %s database%s.\n",
                names, many ? "s" : "");
        free(names);
        return -2;
    }
    lmdb_set_close(&ls);
    /* TaxIdsToOids: the OIDs CheckOrFindOID returns unchanged */
    int* v = xmalloc(((size_t)db->num_oids + 1) * sizeof *v);
    int k = 0, setup = 0;
    for (int o = 0; o < db->num_oids; o++) {
        if (!raw[o]) continue;
        int o2 = o;
        if (check_or_find(db, &o2, &setup) && o2 == o) v[k++] = o;
    }
    free(raw);
    *oids = v;
    *noids = k;
    return 0;
}

typedef struct {
    int64_t taxid;
    int count;
} TaxCount;

static int cmp_taxcount(const void* a, const void* b)
{
    int64_t x = ((const TaxCount*)a)->taxid, y = ((const TaxCount*)b)->taxid;
    return x < y ? -1 : x > y;
}

int dbfilter_db_taxids(const BlastDb* db, int64_t** taxids, int** counts, int* n)
{
    *taxids = NULL;
    *counts = NULL;
    *n = 0;
    if (!db->nvols || db->vols[0].version != 5) return -1;
    LmdbSet ls;
    lmdb_set_open(db, &ls);
    unsigned char* listed = dbfilter_walk(db, 0);
    /* (taxid, OID) pairs; an OID listing a taxid twice counts once */
    TaxCount* tc = NULL;
    size_t ntc = 0, cap = 0;
    for (int e = 0; e < ls.n; e++) {
        const Lmdb* l = &ls.e[e];
        OidTax t;
        if (oidtax_open(l, &t)) {
            char* names = lmdb_names(&ls);
            db_error("No taxonomy info found in %s", names);
        }
        for (uint64_t o = 0; o < t.n; o++) {
            uint64_t b, en;
            oidtax_range(&t, o, &b, &en);
            int g = l->oid_base + (int)o;
            int in_db = g < db->num_oids;
            /* GetDBTaxIds: every taxid of the LMDB index, or with an OID
               mask those of the included sequences; TaxIdsToOids counts the
               included sequences */
            int included = in_db && dbfilter_included(db, g);
            int list = listed ? in_db && listed[g] : included;
            if (db->filter && !list) continue;
            for (uint64_t i = b; i < en; i++) {
                int32_t tx = oidtax_at(&t, i);
                int dup = 0;
                for (uint64_t k = b; k < i && !dup; k++) dup = oidtax_at(&t, k) == tx;
                if (dup) continue;
                if (ntc == cap) {
                    cap = cap ? cap * 2 : 256;
                    tc = xrealloc(tc, cap * sizeof *tc);
                }
                tc[ntc].taxid = tx;
                tc[ntc].count = included;
                ntc++;
            }
        }
        pf_unmap(&t.m);
    }
    lmdb_set_close(&ls);
    free(listed);
    if (ntc) qsort(tc, ntc, sizeof *tc, cmp_taxcount);
    int64_t* tx = xmalloc((ntc + 1) * sizeof *tx);
    int* cnt = xmalloc((ntc + 1) * sizeof *cnt);
    int k = 0;
    for (size_t i = 0; i < ntc; i++) {
        if (k && tx[k - 1] == tc[i].taxid) {
            cnt[k - 1] += tc[i].count;
        } else {
            tx[k] = tc[i].taxid;
            cnt[k] = tc[i].count;
            k++;
        }
    }
    free(tc);
    *taxids = tx;
    *counts = cnt;
    *n = k;
    return 0;
}

void dbfilter_free(BlastDb* db)
{
    DbFilter* f = F(db);
    if (!f) return;
    for (int i = 0; i < f->nlists; i++) {
        NodeList* nl = f->lists[i];
        free(nl->path);
        free(nl->gis);
        for (int k = 0; k < nl->nsis; k++) free(nl->sis[k]);
        free(nl->sis);
        free(nl->taxids);
        free(nl->oid);
        free(nl);
    }
    free(f->lists);
    if (f->vol_lists)
        for (int v = 0; v < db->nvols; v++) free(f->vol_lists[v]);
    free(f->vol_lists);
    free(f->vol_nlists);
    free(f->incl);
    free(f->gis);
    for (int i = 0; i < f->nsis; i++) free(f->sis[i]);
    free(f->sis);
    free(f->taxids);
    free(f);
    db->filter = NULL;
}
