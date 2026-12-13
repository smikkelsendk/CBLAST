/* cblast: makeblastdb -- build an NCBI BLAST database (format version 5,
 * or 4 with -blastdb_version 4)
 *
 * The sequence, header and index files (.psq/.phr/.pin, the gi indexes) and
 * the version 4 id indexes are byte-for-byte what NCBI's makeblastdb
 * produces for the same input and version (apart from the creation date),
 * and so are the version 5 lookup files (.pos/.pot/.pto).  The LMDB files
 * of version 5 (.pdb and .ptf) hold the same data as NCBI's but are laid
 * out by cblast's own writer (lmdb_write.c), so their bytes differ.
 * With -parse_seqids (always with -input_type blastdb) the id indexes
 * (version 4: .pni/.psi/...; version 5: the accession table in .pdb, .pos,
 * and the gi index .pni) are written too.
 */
#define _POSIX_C_SOURCE 200809L
#include "blastdb.h"
#include "dbfilter.h"
#include "fasta.h"
#include "idkey.h"
#include "lmdb_write.h"
#include "ncbi_random.h"
#include "seqid.h"
#include "util.h"

#include <algo/blast/core/blast_encoding.h>

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* nucleotide packing (port of WriteDB_Ncbi4naToBinary)                */
/* ------------------------------------------------------------------ */

typedef struct {
    int start, end, value;
} AmbRegion;

typedef struct {
    int size;
    NcbiRandom rnd;
    AmbRegion* regions;
    int n, cap;
} AmbBuilder;

static const int kLog2[16] = {-1, 0, 1, -1, 2, -1, -1, -1,
                              3,  -1, -1, -1, -1, -1, -1, -1};

static void amb_add(AmbBuilder* a, int value, int offset)
{
    if (a->n) {
        AmbRegion* r = &a->regions[a->n - 1];
        if (value == r->value && offset == r->end && r->end - r->start < 0xFFF) {
            r->end++;
            return;
        }
    }
    if (a->n == a->cap) {
        a->cap = a->cap ? a->cap * 2 : 16;
        a->regions = xrealloc(a->regions, a->cap * sizeof *a->regions);
    }
    a->regions[a->n].start = offset;
    a->regions[a->n].end = offset + 1;
    a->regions[a->n].value = value;
    a->n++;
}

static int amb_random(AmbBuilder* a, int value)
{
    if (value == 0xF || value == 0) return (int)(ncbi_random_get(&a->rnd) & 3);
    int bits = (value & 1) + ((value >> 1) & 1) + ((value >> 2) & 1) +
               ((value >> 3) & 1);
    int pick = (int)(ncbi_random_get(&a->rnd) % (uint32_t)bits);
    for (int i = 0; i < 4; i++) {
        if (!(value & (1 << i))) continue;
        if (!pick) return i;
        pick--;
    }
    return 0;
}

static int amb_check(AmbBuilder* a, int data, int offset)
{
    if (offset >= a->size) return 0;
    int rv = kLog2[data & 0xF];
    if (rv != -1) return rv;
    amb_add(a, data, offset);
    return amb_random(a, data);
}

/* na4: one NCBI4NA code per base (0 = gap). Appends packed bases to seq and
   the ambiguity record (possibly empty) to amb. */
static void pack_nucleotide(const unsigned char* na4, int len, Buf* seq, Buf* amb)
{
    AmbBuilder a = {0};
    a.size = len;
    ncbi_random_seed(&a.rnd, (uint32_t)len);

    int inp_bytes = (len + 1) / 2;
    int blast_bytes = len / 4 + 1;
    size_t base = seq->len;
    buf_reserve(seq, (size_t)blast_bytes);
    memset(seq->data + base, 0, (size_t)blast_bytes);
    unsigned char* out = seq->data + base;

    for (int i = 0; i < inp_bytes; i++) {
        int b1 = na4[2 * i];
        int b2 = (2 * i + 1 < len) ? na4[2 * i + 1] : 0;
        int c1 = kLog2[b1], c2 = kLog2[b2];
        int half;
        if (c1 >= 0 && c2 >= 0) {
            half = (c1 << 2) | c2;
        } else {
            if (!b1) b1 = 0xF; /* gap -> N */
            if (!b2 && (i * 2 + 1) < len) b2 = 0xF;
            half = amb_check(&a, b1, i * 2) << 2;
            half |= amb_check(&a, b2, i * 2 + 1);
        }
        out[i / 2] |= (unsigned char)((i & 1) ? half : (half << 4));
    }
    out[blast_bytes - 1] &= (unsigned char)(255 - 3);
    out[blast_bytes - 1] |= (unsigned char)(len & 3);
    seq->len += (size_t)blast_bytes;

    if (a.n) {
        int new_format = len > 0xFFFFFF;
        for (int i = 0; i < a.n && !new_format; i++)
            if (a.regions[i].end - a.regions[i].start > 0xF) new_format = 1;
        buf_put_be32(amb, new_format ? (0x80000000u | (uint32_t)(a.n * 2))
                                     : (uint32_t)a.n);
        for (int i = 0; i < a.n; i++) {
            AmbRegion* r = &a.regions[i];
            int lm1 = r->end - r->start - 1;
            if (new_format) {
                unsigned char w[4] = {(unsigned char)((r->value << 4) | (lm1 >> 8)),
                                      (unsigned char)(lm1 & 0xFF), 0, 0};
                buf_put(amb, w, 4);
                buf_put_be32(amb, (uint32_t)r->start);
            } else {
                unsigned char w[4] = {(unsigned char)((r->value << 4) | lm1),
                                      (unsigned char)((r->start >> 16) & 0xFF),
                                      (unsigned char)((r->start >> 8) & 0xFF),
                                      (unsigned char)(r->start & 0xFF)};
                buf_put(amb, w, 4);
            }
        }
    } else if (len <= 2) {
        /* NCBI keeps such short sequences as ncbi4na, which always gets an
           ambiguity header, even an empty one */
        buf_put_be32(amb, 0);
    }
    free(a.regions);
}

/* ------------------------------------------------------------------ */
/* volume writer                                                       */
/* ------------------------------------------------------------------ */

typedef struct {
    int64_t id;
    int oid;
} IdOid;

/* a key of the version 5 accession table (CWriteDB_LMDB::x_InsertEntry) */
typedef struct {
    uint64_t off; /* in DbWriter.lkeys */
    uint32_t len;
    int32_t oid;  /* in the whole database */
    int save;     /* listed in .pos too (saveToOidList) */
} LmdbKey;

typedef struct {
    int is_prot;
    char* out;       /* database name */
    char* title;
    char* date;
    uint64_t max_file;
    /* current volume */
    int vol_index;
    FILE *fhdr, *fseq;
    uint64_t hdr_size, seq_size;
    uint32_t* hdr_off;
    uint32_t* seq_off;
    uint32_t* amb_off;
    int noids, cap;
    uint64_t vol_letters;
    int vol_max;
    /* id indices of the current volume (with -parse_seqids) */
    int index;
    char** srecs;          /* string index records "key\002oid\n" */
    size_t nsrec, srec_cap;
    uint64_t sdata;        /* their total size */
    size_t oid_first_srec; /* first record of the current OID */
    IdOid* gis;
    size_t ngi, gi_cap;
    int32_t* og;           /* first gi per OID, or -1 */
    /* totals */
    int total_oids;
    uint64_t total_letters;
    StrList vol_names;
    int* vol_oids;         /* OIDs per volume */
    /* version 5: tables of the whole database (OIDs across volumes) */
    int v5;
    Buf lkeys;             /* accession table keys, back to back */
    LmdbKey* lk;           /* in OID order */
    size_t nlk, lk_cap;
    int32_t* taxids;       /* the taxids of each OID, in OID order */
    size_t ntax, tax_cap;
    uint64_t* tax_end;     /* per OID: the end of its taxids */
    size_t tax_end_cap;
} DbWriter;

/* files to delete if makeblastdb exits before finishing */
static StrList g_partial;
static int g_finished;

static void remove_partial(void)
{
    if (g_finished) return;
    for (int i = 0; i < g_partial.n; i++) remove(g_partial.items[i]);
}

static char* vol_name(DbWriter* w, int index)
{
    size_t n = strlen(w->out) + 8;
    char* s = xmalloc(n);
    snprintf(s, n, "%s.%02d", w->out, index);
    return s;
}

static char* with_ext(const char* base, const char* ext)
{
    size_t n = strlen(base) + strlen(ext) + 2;
    char* s = xmalloc(n);
    snprintf(s, n, "%s.%s", base, ext);
    return s;
}

static FILE* xfopen_w(const char* path)
{
    strlist_add(&g_partial, xstrdup(path));
    FILE* f = fopen(path, "wb");
    if (!f) die("cannot create '%s'", path);
    return f;
}

static void vol_open(DbWriter* w)
{
    char* base = vol_name(w, w->vol_index);
    char* p = with_ext(base, w->is_prot ? "phr" : "nhr");
    w->fhdr = xfopen_w(p);
    free(p);
    p = with_ext(base, w->is_prot ? "psq" : "nsq");
    w->fseq = xfopen_w(p);
    free(p);
    strlist_add(&w->vol_names, base);
    /* both sequence formats start with a NUL byte */
    fputc(0, w->fseq);
    w->seq_size = 1;
    w->hdr_size = 0;
    w->noids = 0;
    w->vol_letters = 0;
    w->vol_max = 0;
    w->nsrec = 0;
    w->sdata = 0;
    w->oid_first_srec = 0;
    w->ngi = 0;
}

static void put_string(Buf* b, const char* s, int pad)
{
    size_t n = strlen(s);
    size_t total = n;
    if (pad) { /* the create date is NUL-padded to end on a multiple of 8 */
        size_t end = b->len + 4 + n;
        total += (8 - end % 8) % 8;
    }
    buf_put_be32(b, (uint32_t)total);
    buf_put(b, s, n);
    for (size_t i = n; i < total; i++) buf_putc(b, 0);
}

/* ------------------------------------------------------------------ */
/* id indices (CWriteDB_IsamIndex, CWriteDB_GiIndex)                    */
/* ------------------------------------------------------------------ */

enum { kStringPage = 64, kNumericPage = 256, kMaxStringLine = 4096 };

static void buf_put_be64(Buf* b, uint64_t v)
{
    buf_put_be32(b, (uint32_t)(v >> 32));
    buf_put_be32(b, (uint32_t)v);
}

static void write_file(const char* base, const char* ext, const Buf* b)
{
    char* p = with_ext(base, ext);
    FILE* f = xfopen_w(p);
    if (fwrite(b->data, 1, b->len, f) != b->len || fclose(f) != 0) die("error writing '%s'", p);
    free(p);
}

static void isam_header(Buf* b, int type, uint64_t data_size, size_t terms, int page,
                        int max_line)
{
    buf_put_be32(b, 1); /* ISAM version */
    buf_put_be32(b, (uint32_t)type);
    buf_put_be32(b, (uint32_t)data_size);
    buf_put_be32(b, (uint32_t)terms);
    buf_put_be32(b, (uint32_t)((terms + (size_t)page - 1) / (size_t)page));
    buf_put_be32(b, (uint32_t)page);
    buf_put_be32(b, (uint32_t)max_line);
    buf_put_be32(b, 0); /* not sparse */
    buf_put_be32(b, 0);
}

static int cmp_srec(const void* a, const void* b)
{
    return strcmp(*(char* const*)a, *(char* const*)b);
}

static void write_string_index(DbWriter* w, const char* base)
{
    if (!w->nsrec) return;
    qsort(w->srecs, w->nsrec, sizeof *w->srecs, cmp_srec);
    size_t count = w->nsrec, nsamples = (count + kStringPage - 1) / kStringPage;
    Buf idx = {0}, data = {0}, keys = {0};
    uint32_t* key_off = xmalloc((nsamples + 1) * sizeof *key_off);
    size_t nkey = 0, out = 0;
    isam_header(&idx, 2, w->sdata, count, kStringPage, kMaxStringLine);
    for (size_t i = 0; i < count; i++) {
        if (i && !strcmp(w->srecs[i], w->srecs[i - 1])) continue;
        size_t n = strlen(w->srecs[i]);
        if ((out & (kStringPage - 1)) == 0) {
            buf_put_be32(&idx, (uint32_t)data.len);
            key_off[nkey++] = (uint32_t)keys.len;
            buf_put(&keys, w->srecs[i], n - 1); /* without the newline */
            buf_putc(&keys, 0);
        }
        out++;
        buf_put(&data, w->srecs[i], n);
    }
    buf_put_be32(&idx, (uint32_t)data.len);
    key_off[nkey++] = (uint32_t)keys.len;
    uint32_t start = 36 + (uint32_t)(nsamples + 1) * 8;
    for (size_t i = 0; i < nkey; i++) buf_put_be32(&idx, key_off[i] + start);
    buf_put(&idx, keys.data, keys.len);
    write_file(base, w->is_prot ? "psi" : "nsi", &idx);
    write_file(base, w->is_prot ? "psd" : "nsd", &data);
    free(key_off);
    buf_free(&idx);
    buf_free(&data);
    buf_free(&keys);
}

static int cmp_idoid(const void* a, const void* b)
{
    const IdOid *x = a, *y = b;
    if (x->id != y->id) return x->id < y->id ? -1 : 1;
    return (x->oid > y->oid) - (x->oid < y->oid);
}

/* (NCBI 2.17 writes no trace-id index, so only gi indices use this) */
static void write_numeric_index(DbWriter* w, const char* base, IdOid* v, size_t n,
                                int int8, const char* ext_i, const char* ext_d)
{
    if (!n) return;
    qsort(v, n, sizeof *v, cmp_idoid);
    Buf idx = {0}, data = {0};
    size_t row = 0;
    isam_header(&idx, int8 ? 5 : 0, (uint64_t)n * (int8 ? 12 : 8), n, kNumericPage, 0);
    for (size_t i = 0; i < n; i++) {
        if (i && !cmp_idoid(&v[i], &v[i - 1])) continue;
        if ((row & (kNumericPage - 1)) == 0) {
            if (int8) buf_put_be64(&idx, (uint64_t)v[i].id);
            else buf_put_be32(&idx, (uint32_t)v[i].id);
            buf_put_be32(&idx, (uint32_t)v[i].oid);
        }
        if (int8) buf_put_be64(&data, (uint64_t)v[i].id);
        else buf_put_be32(&data, (uint32_t)v[i].id);
        buf_put_be32(&data, (uint32_t)v[i].oid);
        row++;
    }
    if (int8) buf_put_be64(&idx, UINT64_MAX);
    else buf_put_be32(&idx, UINT32_MAX);
    buf_put_be32(&idx, 0);
    char ei[4] = {w->is_prot ? 'p' : 'n', ext_i[0], ext_i[1], 0};
    char ed[4] = {w->is_prot ? 'p' : 'n', ext_d[0], ext_d[1], 0};
    write_file(base, ei, &idx);
    write_file(base, ed, &data);
    buf_free(&idx);
    buf_free(&data);
}

static void write_indices(DbWriter* w, const char* base)
{
    write_string_index(w, base);
    write_numeric_index(w, base, w->gis, w->ngi, 0, "ni", "nd");
    /* OID -> gi table */
    Buf b = {0};
    buf_put_be32(&b, 1);
    buf_put_be32(&b, 0);
    buf_put_be32(&b, 4);
    buf_put_be32(&b, (uint32_t)w->noids);
    for (int i = 0; i < 4; i++) buf_put_be32(&b, 0);
    for (int i = 0; i < w->noids; i++) buf_put_be32(&b, (uint32_t)w->og[i]);
    write_file(base, w->is_prot ? "pog" : "nog", &b);
    buf_free(&b);
}

static void push_idoid(IdOid** v, size_t* n, size_t* cap, int64_t id, int oid)
{
    if (*n == *cap) {
        *cap = *cap ? *cap * 2 : 256;
        *v = xrealloc(*v, *cap * sizeof **v);
    }
    (*v)[*n].id = id;
    (*v)[*n].oid = oid;
    (*n)++;
}

/* add the ids of a record (all its deflines) to the indices */
static void index_ids(DbWriter* w, const DeflineSet* ds, int oid)
{
    int64_t first_gi = -1;
    StrList keys = {0};
    Buf rec = {0};
    char num[24];
    snprintf(num, sizeof num, "%d", oid);
    w->oid_first_srec = w->nsrec;
    for (int d = 0; d < ds->n; d++) {
        for (int k = 0; k < ds->lines[d].nids; k++) {
            const SeqId* id = &ds->lines[d].ids[k];
            if (id->type == SID_GI) {
                push_idoid(&w->gis, &w->ngi, &w->gi_cap, id->num, oid);
                if (first_gi < 0) first_gi = id->num;
            }
            if (w->v5) continue; /* no string index: the LMDB accession table */
            seqid_index_keys(id, 0, &keys);
            for (int j = 0; j < keys.n; j++) {
                rec.len = 0;
                buf_put(&rec, keys.items[j], strlen(keys.items[j]));
                buf_putc(&rec, 2);
                buf_put(&rec, num, strlen(num));
                buf_putc(&rec, '\n');
                buf_putc(&rec, 0);
                int dup = 0;
                for (size_t r = w->oid_first_srec; r < w->nsrec && !dup; r++)
                    dup = !strcmp(w->srecs[r], (char*)rec.data);
                if (dup) continue;
                if (w->nsrec == w->srec_cap) {
                    w->srec_cap = w->srec_cap ? w->srec_cap * 2 : 1024;
                    w->srecs = xrealloc(w->srecs, w->srec_cap * sizeof *w->srecs);
                }
                w->srecs[w->nsrec++] = xstrdup((char*)rec.data);
                w->sdata += rec.len - 1;
            }
            strlist_free(&keys);
        }
    }
    w->og[oid] = (int32_t)first_gi;
    buf_free(&rec);
}

static void free_index_records(DbWriter* w)
{
    for (size_t i = 0; i < w->nsrec; i++) free(w->srecs[i]);
    w->nsrec = 0;
}

/* ------------------------------------------------------------------ */
/* version 5 tables (CWriteDB_LMDB, CWriteDB_TaxID)                     */
/* ------------------------------------------------------------------ */

static void lmdb_key_add(DbWriter* w, const char* s, size_t n, int oid, int save)
{
    if (n == 0) return; /* LMDB keys are not empty */
    if (n > LMDB_MAX_KEY)
        die("sequence id '%.40s...' is longer than the %d bytes a version 5 database "
            "allows (use -blastdb_version 4)", s, LMDB_MAX_KEY);
    if (w->nlk == w->lk_cap) {
        w->lk_cap = w->lk_cap ? w->lk_cap * 2 : 1024;
        w->lk = xrealloc(w->lk, w->lk_cap * sizeof *w->lk);
    }
    LmdbKey* k = &w->lk[w->nlk++];
    k->off = w->lkeys.len;
    k->len = (uint32_t)n;
    k->oid = oid;
    k->save = save;
    buf_put(&w->lkeys, s, n);
}

/* the upper-case form too, if it differs (not listed in .pos) */
static void lmdb_key_add_upper(DbWriter* w, const char* s, size_t n, int oid)
{
    if (n == 0) return;
    char* u = xstrndup(s, n);
    for (size_t i = 0; i < n; i++) u[i] = (char)toupper((unsigned char)u[i]);
    if (memcmp(u, s, n)) lmdb_key_add(w, u, n, oid, 0);
    free(u);
}

/* CSeq_id::GetTextseq_Id() is set (PIR and PRF are handled before) */
static int is_textseq_type(int t)
{
    switch (t) {
    case SID_GENBANK: case SID_EMBL: case SID_DDBJ: case SID_OTHER: case SID_SWISSPROT:
    case SID_TPG: case SID_TPE: case SID_TPD: case SID_GPIPE: case SID_NAMED_ANNOT_TRACK:
        return 1;
    }
    return 0;
}

/* CWriteDB_LMDB::x_InsertEntry for every id of the record */
static void lmdb_index_ids(DbWriter* w, const DeflineSet* ds, int oid)
{
    Buf a = {0}, v = {0};
    for (int d = 0; d < ds->n; d++) {
        for (int k = 0; k < ds->lines[d].nids; k++) {
            const SeqId* id = &ds->lines[d].ids[k];
            a.len = v.len = 0;
            if (id->type == SID_GI) continue;
            if (id->type == SID_PIR || id->type == SID_PRF) {
                seqid_fasta_string(id, &a);
                lmdb_key_add(w, (char*)a.data, a.len, oid, 1);
            } else if (id->type == SID_PDB) {
                /* the molecule (as given and upper case), then "MOL_CHAIN" */
                const char* mol = id->acc ? id->acc : "";
                lmdb_key_add(w, mol, strlen(mol), oid, 0);
                lmdb_key_add_upper(w, mol, strlen(mol), oid);
                seqid_label_content(id, 1, &a);
                lmdb_key_add(w, (char*)a.data, a.len, oid, 1);
            } else if (is_textseq_type(id->type)) {
                /* the accession, and with its version if it has one */
                seqid_label_content(id, 0, &a);
                seqid_label_content(id, 1, &v);
                if (a.len != v.len || (a.len && memcmp(a.data, v.data, a.len))) {
                    lmdb_key_add(w, (char*)a.data, a.len, oid, 0);
                    lmdb_key_add(w, (char*)v.data, v.len, oid, 1);
                } else {
                    lmdb_key_add(w, (char*)a.data, a.len, oid, 1);
                }
            } else {
                seqid_label_content(id, 1, &a);
                lmdb_key_add(w, (char*)a.data, a.len, oid, 1);
                lmdb_key_add_upper(w, (char*)a.data, a.len, oid);
            }
        }
    }
    buf_free(&a);
    buf_free(&v);
}

static void tax_push(DbWriter* w, int64_t t)
{
    if (w->ntax == w->tax_cap) {
        w->tax_cap = w->tax_cap ? w->tax_cap * 2 : 1024;
        w->taxids = xrealloc(w->taxids, w->tax_cap * sizeof *w->taxids);
    }
    w->taxids[w->ntax++] = (int32_t)t; /* TAX_ID_TO(Int4, ...) */
}

static int cmp_i32(const void* a, const void* b)
{
    int32_t x = *(const int32_t*)a, y = *(const int32_t*)b;
    return (x > y) - (x < y);
}

/* sort and drop repeats in taxids[from, ntax) */
static void tax_unique(DbWriter* w, size_t from)
{
    size_t n = w->ntax - from, o = 0;
    if (n < 2) return;
    int32_t* t = w->taxids + from;
    qsort(t, n, sizeof *t, cmp_i32);
    for (size_t i = 0; i < n; i++)
        if (!o || t[o - 1] != t[i]) t[o++] = t[i];
    w->ntax = from + o;
}

/* the taxids of an OID: the union of its deflines' GetTaxIds() (the taxid
   and the links, 0 dropped from a set of several), or 0 if there are none */
static void tax_index(DbWriter* w, const DeflineSet* ds, int oid)
{
    size_t start = w->ntax;
    for (int d = 0; d < ds->n; d++) {
        const Defline* l = &ds->lines[d];
        size_t from = w->ntax;
        if (l->has_taxid) tax_push(w, l->taxid);
        for (int i = 0; i < l->nlinks; i++) tax_push(w, l->links[i]);
        tax_unique(w, from);
        if (w->ntax - from > 1 && w->taxids[from] <= 0) { /* drop a 0 */
            for (size_t i = from; i < w->ntax; i++) {
                if (w->taxids[i] != 0) continue;
                memmove(&w->taxids[i], &w->taxids[i + 1],
                        (w->ntax - i - 1) * sizeof *w->taxids);
                w->ntax--;
                break;
            }
        }
    }
    tax_unique(w, start);
    if (w->ntax == start) tax_push(w, 0);
    if ((size_t)oid >= w->tax_end_cap) {
        w->tax_end_cap = w->tax_end_cap ? w->tax_end_cap * 2 : 1024;
        w->tax_end = xrealloc(w->tax_end, w->tax_end_cap * sizeof *w->tax_end);
    }
    w->tax_end[oid] = w->ntax;
}

static void vol_close(DbWriter* w)
{
    /* final offsets */
    if (w->noids + 1 > w->cap) {
        w->cap = w->noids + 1;
        w->hdr_off = xrealloc(w->hdr_off, w->cap * sizeof(uint32_t));
        w->seq_off = xrealloc(w->seq_off, w->cap * sizeof(uint32_t));
        w->amb_off = xrealloc(w->amb_off, w->cap * sizeof(uint32_t));
    }
    w->hdr_off[w->noids] = (uint32_t)w->hdr_size;
    w->seq_off[w->noids] = (uint32_t)w->seq_size;
    w->amb_off[w->noids] = (uint32_t)w->seq_size;

    if (fclose(w->fhdr) != 0 || fclose(w->fseq) != 0)
        die("error writing database files (disk full?)");

    w->vol_oids = xrealloc(w->vol_oids, (size_t)(w->vol_index + 1) * sizeof *w->vol_oids);
    w->vol_oids[w->vol_index] = w->noids;

    Buf b = {0};
    buf_put_be32(&b, w->v5 ? 5 : 4);
    buf_put_be32(&b, w->is_prot ? 1 : 0);
    if (w->v5) { /* the volume number, the title and the LMDB file's name */
        buf_put_be32(&b, (uint32_t)w->vol_index);
        put_string(&b, w->title, 0);
        const char* base = pf_last_dir_sep(w->out);
        base = base ? base + 1 : w->out;
        char* lmdb = with_ext(base, w->is_prot ? "pdb" : "ndb");
        put_string(&b, lmdb, 0);
        free(lmdb);
    } else {
        put_string(&b, w->title, 0);
    }
    put_string(&b, w->date, 1);
    buf_put_be32(&b, (uint32_t)w->noids);
    buf_put_le64(&b, w->vol_letters);
    buf_put_be32(&b, (uint32_t)w->vol_max);
    for (int i = 0; i <= w->noids; i++) buf_put_be32(&b, w->hdr_off[i]);
    for (int i = 0; i <= w->noids; i++) buf_put_be32(&b, w->seq_off[i]);
    if (!w->is_prot)
        for (int i = 0; i <= w->noids; i++) buf_put_be32(&b, w->amb_off[i]);

    char* p = with_ext(w->vol_names.items[w->vol_names.n - 1], w->is_prot ? "pin" : "nin");
    FILE* f = xfopen_w(p);
    if (fwrite(b.data, 1, b.len, f) != b.len || fclose(f) != 0)
        die("error writing '%s'", p);
    free(p);
    buf_free(&b);
    if (w->index) {
        write_indices(w, w->vol_names.items[w->vol_names.n - 1]);
        free_index_records(w);
    }
    w->vol_index++;
}

/* does a record fit in the current volume? */
static int writer_fits(const DbWriter* w, size_t hdr_len, const Buf* seq, const Buf* amb,
                       const DeflineSet* ds)
{
    uint64_t idx_size = 12ull * (uint64_t)(w->noids + 1);
    uint64_t seq_bytes = seq->len + amb->len + (w->is_prot ? 1 : 0);
    if (w->noids == 0) return 1;
    if (!(idx_size < w->max_file - 12 && w->hdr_size + hdr_len < w->max_file &&
          w->seq_size + seq_bytes < w->max_file))
        return 0;
    if (w->index) { /* CWriteDB_IsamIndex::CanFit, 1024 bytes per string key
                       (version 5 has only the gi index) */
        uint64_t num = 0;
        for (int d = 0; d < ds->n; d++) num += (uint64_t)ds->lines[d].nids;
        if (!((w->v5 || w->sdata + (num + 1) * 1024 < w->max_file) &&
              8 * (uint64_t)w->ngi + (num + 1) * 8 < w->max_file))
            return 0;
    }
    return 1;
}

static void writer_next_volume(DbWriter* w)
{
    vol_close(w);
    vol_open(w);
}

static void writer_add(DbWriter* w, const Buf* hdr, const Buf* seq, const Buf* amb,
                       int length, const DeflineSet* ds)
{
    if (w->noids + 1 >= w->cap) {
        w->cap = w->cap ? w->cap * 2 : 1024;
        w->hdr_off = xrealloc(w->hdr_off, w->cap * sizeof(uint32_t));
        w->seq_off = xrealloc(w->seq_off, w->cap * sizeof(uint32_t));
        w->amb_off = xrealloc(w->amb_off, w->cap * sizeof(uint32_t));
        w->og = xrealloc(w->og, w->cap * sizeof(int32_t));
    }
    w->hdr_off[w->noids] = (uint32_t)w->hdr_size;
    w->seq_off[w->noids] = (uint32_t)w->seq_size;
    w->amb_off[w->noids] = (uint32_t)(w->seq_size + seq->len);
    if (w->index) index_ids(w, ds, w->noids);
    if (w->v5) {
        if (w->index) lmdb_index_ids(w, ds, w->total_oids);
        tax_index(w, ds, w->total_oids);
    }

    if (fwrite(hdr->data, 1, hdr->len, w->fhdr) != hdr->len ||
        fwrite(seq->data, 1, seq->len, w->fseq) != seq->len ||
        (amb->len && fwrite(amb->data, 1, amb->len, w->fseq) != amb->len))
        die("error writing database files (disk full?)");
    if (w->is_prot) fputc(0, w->fseq);
    w->hdr_size += hdr->len;
    w->seq_size += seq->len + amb->len + (w->is_prot ? 1 : 0);
    w->noids++;
    w->total_oids++;
    w->vol_letters += (uint64_t)length;
    w->total_letters += (uint64_t)length;
    if (length > w->vol_max) w->vol_max = length;
}

static void rename_ext(const char* from_base, const char* to_base, const char* ext)
{
    char* a = with_ext(from_base, ext);
    char* b = with_ext(to_base, ext);
    if (rename(a, b) != 0) die("cannot rename '%s' to '%s'", a, b);
    free(a);
    free(b);
}

static void put_le32(Buf* b, uint32_t v)
{
    unsigned char c[4] = {(unsigned char)v, (unsigned char)(v >> 8), (unsigned char)(v >> 16),
                          (unsigned char)(v >> 24)};
    buf_put(b, c, 4);
}

static const unsigned char* g_lkeys; /* for the comparisons below */

static int cmp_key_bytes(const LmdbKey* x, const LmdbKey* y)
{
    size_t n = x->len < y->len ? x->len : y->len;
    int c = memcmp(g_lkeys + x->off, g_lkeys + y->off, n);
    if (c) return c;
    return (x->len > y->len) - (x->len < y->len);
}

/* LMDB's order: the key's bytes, then the OID's (little-endian) bytes */
static int cmp_lmdb_key(const void* a, const void* b)
{
    const LmdbKey *x = a, *y = b;
    int c = cmp_key_bytes(x, y);
    if (c) return c;
    for (int s = 0; s < 32; s += 8) {
        int p = (int)(((uint32_t)x->oid >> s) & 0xFF), q = (int)(((uint32_t)y->oid >> s) & 0xFF);
        if (p != q) return p < q ? -1 : 1;
    }
    return 0;
}

static int cmp_key_index(const void* a, const void* b)
{
    return cmp_key_bytes(*(LmdbKey* const*)a, *(LmdbKey* const*)b);
}

typedef struct {
    int32_t taxid, oid;
} TaxOid;

static int cmp_taxoid(const void* a, const void* b)
{
    const TaxOid *x = a, *y = b;
    if (x->taxid != y->taxid) return x->taxid < y->taxid ? -1 : 1;
    return (x->oid > y->oid) - (x->oid < y->oid);
}

typedef struct {
    unsigned char key[4], val[8];
} TaxOffset;

static int cmp_taxoffset(const void* a, const void* b)
{
    return memcmp(((const TaxOffset*)a)->key, ((const TaxOffset*)b)->key, 4);
}

static void lmdb_file(const char* path, uint64_t mapsize, const LmdbTable* t, int n)
{
    char err[512];
    strlist_add(&g_partial, xstrdup(path));
    if (lmdb_write(path, mapsize, t, n, err, sizeof err)) die("%s", err);
}

/* the files of the whole database: <out>.pdb (LMDB: acc2oid, volinfo,
   volname), .pos (OID -> ids), .pot (OID -> taxids), .pto (taxid -> OIDs)
   and .ptf (LMDB: taxid2offset, the taxids' places in .pto) */
static void write_v5_files(DbWriter* w)
{
    char m = w->is_prot ? 'p' : 'n';
    char ext[4] = {m, 0, 0, 0};
    uint64_t n_oids = (uint64_t)w->total_oids;
    g_lkeys = w->lkeys.data;

    /* .pos: each OID's listed ids, sorted (x_CreateOidToSeqidsLookupFile).
       NCBI's list ends at the last OID with an id (and it stops with an
       error at an OID without one); this one has every OID. */
    LmdbTable tables[3];
    int ntables = 0;
    LmdbPair* acc = NULL;
    unsigned char* acc_vals = NULL;
    if (w->nlk) {
        Buf head = {0}, data = {0};
        buf_put_le64(&head, n_oids);
        LmdbKey** ids = xmalloc(w->nlk * sizeof *ids);
        size_t i = 0;
        for (uint64_t oid = 0; oid < n_oids; oid++) {
            size_t n = 0;
            for (; i < w->nlk && (uint64_t)w->lk[i].oid == oid; i++)
                if (w->lk[i].save) ids[n++] = &w->lk[i];
            qsort(ids, n, sizeof *ids, cmp_key_index);
            for (size_t k = 0; k < n; k++) {
                if (ids[k]->len >= 0xFF) {
                    buf_putc(&data, 0xFF);
                    put_le32(&data, ids[k]->len);
                } else {
                    buf_putc(&data, (unsigned char)ids[k]->len);
                }
                buf_put(&data, g_lkeys + ids[k]->off, ids[k]->len);
            }
            buf_put_le64(&head, data.len);
        }
        free(ids);
        buf_put(&head, data.data, data.len);
        ext[1] = 'o', ext[2] = 's';
        write_file(w->out, ext, &head);
        buf_free(&head);
        buf_free(&data);

        /* acc2oid: sorted, each (key, OID) once */
        qsort(w->lk, w->nlk, sizeof *w->lk, cmp_lmdb_key);
        acc = xmalloc(w->nlk * sizeof *acc);
        acc_vals = xmalloc(w->nlk * 4);
        size_t n = 0;
        for (size_t k = 0; k < w->nlk; k++) {
            if (n && !cmp_lmdb_key(&w->lk[k - 1], &w->lk[k])) continue;
            unsigned char* v = acc_vals + 4 * n;
            uint32_t o = (uint32_t)w->lk[k].oid;
            v[0] = (unsigned char)o, v[1] = (unsigned char)(o >> 8);
            v[2] = (unsigned char)(o >> 16), v[3] = (unsigned char)(o >> 24);
            acc[n].key = g_lkeys + w->lk[k].off;
            acc[n].klen = w->lk[k].len;
            acc[n].val = v;
            acc[n].vlen = 4;
            n++;
        }
        tables[ntables++] = (LmdbTable){"acc2oid", LMDB_DUPSORT | LMDB_DUPFIXED, acc, n};
    } else {
        ext[1] = 'o', ext[2] = 's';
        char* p = with_ext(w->out, ext);
        remove(p); /* stale */
        free(p);
    }

    /* volinfo (OIDs per volume) and volname (the volumes' file names) */
    int nv = w->vol_names.n;
    LmdbPair* vinfo = xmalloc((size_t)nv * sizeof *vinfo);
    LmdbPair* vname = xmalloc((size_t)nv * sizeof *vname);
    unsigned char* vbytes = xmalloc((size_t)nv * 8);
    for (int i = 0; i < nv; i++) {
        unsigned char* k = vbytes + 8 * i;
        unsigned char* v = k + 4;
        uint32_t c = (uint32_t)w->vol_oids[i];
        k[0] = (unsigned char)i, k[1] = (unsigned char)(i >> 8);
        k[2] = (unsigned char)(i >> 16), k[3] = (unsigned char)(i >> 24);
        v[0] = (unsigned char)c, v[1] = (unsigned char)(c >> 8);
        v[2] = (unsigned char)(c >> 16), v[3] = (unsigned char)(c >> 24);
        const char* nm = nv == 1 ? w->out : w->vol_names.items[i];
        const char* base = pf_last_dir_sep(nm);
        base = base ? base + 1 : nm;
        vinfo[i] = (LmdbPair){k, 4, v, 4};
        vname[i] = (LmdbPair){k, 4, base, (uint32_t)strlen(base)};
    }
    tables[ntables++] = (LmdbTable){"volinfo", LMDB_INTEGERKEY, vinfo, (size_t)nv};
    tables[ntables++] = (LmdbTable){"volname", LMDB_INTEGERKEY, vname, (size_t)nv};
    ext[1] = 'd', ext[2] = 'b';
    char* path = with_ext(w->out, ext);
    lmdb_file(path, 700000000ull, tables, ntables); /* NCBI's map size */
    free(path);
    free(acc);
    free(acc_vals);
    free(vinfo);
    free(vname);
    free(vbytes);

    /* .pot: per OID the end of its taxids, then the taxids */
    Buf b = {0};
    buf_put_le64(&b, n_oids);
    for (uint64_t oid = 0; oid < n_oids; oid++) buf_put_le64(&b, w->tax_end[oid]);
    for (size_t i = 0; i < w->ntax; i++) put_le32(&b, (uint32_t)w->taxids[i]);
    ext[1] = 'o', ext[2] = 't';
    write_file(w->out, ext, &b);

    /* .pto: per taxid (ascending) the number of OIDs and the OIDs;
       .ptf: each taxid's offset in .pto */
    TaxOid* to = xmalloc((w->ntax ? w->ntax : 1) * sizeof *to);
    size_t nto = 0, i = 0;
    for (uint64_t oid = 0; oid < n_oids; oid++)
        for (; i < w->tax_end[oid]; i++) to[nto++] = (TaxOid){w->taxids[i], (int32_t)oid};
    qsort(to, nto, sizeof *to, cmp_taxoid);
    TaxOffset* offs = xmalloc((nto ? nto : 1) * sizeof *offs);
    size_t noffs = 0;
    b.len = 0;
    for (size_t s = 0; s < nto;) {
        size_t e = s, cnt = 0;
        while (e < nto && to[e].taxid == to[s].taxid) e++;
        uint64_t off = b.len;
        size_t at = b.len;
        put_le32(&b, 0);
        for (size_t k = s; k < e; k++) {
            if (k > s && to[k].oid == to[k - 1].oid) continue;
            put_le32(&b, (uint32_t)to[k].oid);
            cnt++;
        }
        b.data[at] = (unsigned char)cnt, b.data[at + 1] = (unsigned char)(cnt >> 8);
        b.data[at + 2] = (unsigned char)(cnt >> 16), b.data[at + 3] = (unsigned char)(cnt >> 24);
        TaxOffset* t = &offs[noffs++];
        uint32_t tx = (uint32_t)to[s].taxid;
        for (int k = 0; k < 4; k++) t->key[k] = (unsigned char)(tx >> (8 * k));
        for (int k = 0; k < 8; k++) t->val[k] = (unsigned char)(off >> (8 * k));
        s = e;
    }
    ext[1] = 't', ext[2] = 'o';
    write_file(w->out, ext, &b);
    buf_free(&b);
    free(to);

    /* the LMDB order of the keys: their (little-endian) bytes */
    qsort(offs, noffs, sizeof *offs, cmp_taxoffset);
    LmdbPair* tp = xmalloc((noffs ? noffs : 1) * sizeof *tp);
    for (size_t k = 0; k < noffs; k++) tp[k] = (LmdbPair){offs[k].key, 4, offs[k].val, 8};
    LmdbTable tt = {"taxid2offset", LMDB_DUPSORT | LMDB_DUPFIXED, tp, noffs};
    ext[1] = 't', ext[2] = 'f';
    path = with_ext(w->out, ext);
    lmdb_file(path, 300000000ull, &tt, 1);
    free(path);
    free(tp);
    free(offs);
}

/* the version 5 files of an earlier database of the same name */
static void remove_v5_files(const DbWriter* w)
{
    static const char* kExt[] = {"db", "os", "ot", "to", "tf"};
    for (int i = 0; i < 5; i++) {
        char e[4] = {w->is_prot ? 'p' : 'n', kExt[i][0], kExt[i][1], 0};
        char* p = with_ext(w->out, e);
        remove(p);
        free(p);
    }
}

static void writer_finish(DbWriter* w)
{
    vol_close(w);
    /* the version 5 files first: if one cannot be written, the volumes still
       have their temporary names, and all of it is removed (remove_partial) */
    if (w->v5) write_v5_files(w);
    else remove_v5_files(w);
    const char* exts_p[] = {"pin", "phr", "psq"};
    const char* exts_n[] = {"nin", "nhr", "nsq"};
    const char** exts = w->is_prot ? exts_p : exts_n;
    char* alias = with_ext(w->out, w->is_prot ? "pal" : "nal");
    static const char* kIndexExt[] = {"og", "si", "sd", "ni", "nd"};
    if (w->vol_names.n == 1) {
        for (int i = 0; i < 3; i++) rename_ext(w->vol_names.items[0], w->out, exts[i]);
        for (int i = 0; i < 5; i++) {
            char e[4] = {w->is_prot ? 'p' : 'n', kIndexExt[i][0], kIndexExt[i][1], 0};
            char* from = with_ext(w->vol_names.items[0], e);
            char* to = with_ext(w->out, e);
            if (file_exists(from)) rename_ext(w->vol_names.items[0], w->out, e);
            else remove(to); /* stale index of an earlier database */
            free(from);
            free(to);
        }
        remove(alias);
    } else {
        FILE* f = xfopen_w(alias);
        fprintf(f, "#\n# Alias file created: %s\n#\nTITLE %s\nDBLIST", w->date, w->title);
        for (int i = 0; i < w->vol_names.n; i++) {
            const char* nm = pf_last_dir_sep(w->vol_names.items[i]);
            fprintf(f, " %s", nm ? nm + 1 : w->vol_names.items[i]);
        }
        fprintf(f, "\n");
        if (fclose(f) != 0) die("error writing '%s'", alias);
    }
    free(alias);
}

/* "Dec 3, 2026  2:25 PM" */
static char* creation_date(void)
{
    static const char* mon[] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    time_t t = time(NULL);
    struct tm tm;
    pf_localtime(t, &tm);
    int h = tm.tm_hour % 12;
    if (h == 0) h = 12;
    char buf[64];
    snprintf(buf, sizeof buf, "%s %d, %d  %d:%02d %s", mon[tm.tm_mon], tm.tm_mday,
             tm.tm_year + 1900, h, tm.tm_min, tm.tm_hour < 12 ? "AM" : "PM");
    return xstrdup(buf);
}

/* ------------------------------------------------------------------ */
/* deflines                                                            */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/* -taxid_map (CTaxIdSet)                                               */
/* ------------------------------------------------------------------ */

typedef struct {
    char* key;
    int32_t taxid;
    size_t line;
} TaxMapEntry;

typedef struct {
    TaxMapEntry* e; /* sorted by key, one per key (the file's last line) */
    size_t n;
    int matched;    /* has a defline found its taxid in the map */
} TaxMap;

static int cmp_taxmap(const void* a, const void* b)
{
    const TaxMapEntry* x = a;
    const TaxMapEntry* y = b;
    int c = strcmp(x->key, y->key);
    if (c) return c;
    return (x->line > y->line) - (x->line < y->line);
}

/* "ID TAXID" per line.  NCBI takes only lines with exactly one space or tab
   between the two fields and ignores the others without a word; cblast
   takes any run of spaces and tabs, and counts the lines that do not have
   two fields in a warning. */
static void taxmap_load(TaxMap* m, const char* path, int is_prot)
{
    size_t len;
    char* text = read_file(path, &len);
    if (!text) die("cannot read the taxid map '%s'", path);
    size_t cap = 0, ignored = 0, line = 0;
    char* p = text;
    char* end = text + len;
    while (p < end) {
        char* e = p;
        while (e < end && *e != '\n' && *e != '\r') e++;
        char* next = e;
        if (next < end && *next == '\r') next++;
        if (next < end && *next == '\n' && (next == e || *e == '\r')) next++;
        *e = 0; /* read_file leaves room for a NUL after the data */
        line++;
        char* fields[2] = {NULL, NULL};
        int nf = 0;
        char* q = p;
        while (*q) {
            while (*q == ' ' || *q == '\t' || *q == '\v' || *q == '\f') q++;
            if (!*q) break;
            char* f = q;
            while (*q && *q != ' ' && *q != '\t' && *q != '\v' && *q != '\f') q++;
            if (nf < 2) fields[nf] = f;
            nf++;
            if (*q) *q++ = 0;
        }
        p = next;
        if (nf == 0) continue;
        if (nf != 2) {
            ignored++;
            continue;
        }
        errno = 0;
        char* stop;
        long long t = strtoll(fields[1], &stop, 10);
        if (*stop || stop == fields[1] || errno || t < INT32_MIN || t > INT32_MAX)
            die("%s, line %zu: taxid '%s' is not a whole number from %d to %d", path, line,
                fields[1], INT32_MIN, INT32_MAX);
        int bad;
        char* key = idkey_taxmap(fields[0], is_prot, &bad);
        if (bad) die("%s, line %zu: gi '%s' is too large", path, line, fields[0]);
        if (!key) continue; /* an id no defline can have */
        if (m->n == cap) {
            cap = cap ? cap * 2 : 256;
            m->e = xrealloc(m->e, cap * sizeof *m->e);
        }
        m->e[m->n++] = (TaxMapEntry){key, (int32_t)t, line};
    }
    free(text);
    if (ignored)
        warn("%zu line(s) of the taxid map '%s' ignored: not 'ID TAXID'", ignored, path);
    qsort(m->e, m->n, sizeof *m->e, cmp_taxmap);
    size_t o = 0;
    for (size_t i = 0; i < m->n; i++) {
        if (i + 1 < m->n && !strcmp(m->e[i].key, m->e[i + 1].key)) { /* a later line wins */
            free(m->e[i].key);
            continue;
        }
        m->e[o++] = m->e[i];
    }
    m->n = o;
}

static const TaxMapEntry* taxmap_find(const TaxMap* m, const char* key)
{
    size_t lo = 0, hi = m->n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        int c = strcmp(m->e[mid].key, key);
        if (c == 0) return &m->e[mid];
        if (c < 0) lo = mid + 1;
        else hi = mid;
    }
    return NULL;
}

/* CTaxIdSet::x_SelectBestTaxid: per defline, the first of its ids found in
   the map, as it is or cut at its first '.'; 0 if none is */
static void taxmap_apply(TaxMap* m, DeflineSet* ds)
{
    for (int d = 0; d < ds->n; d++) {
        Defline* l = &ds->lines[d];
        int64_t found = 0;
        for (int k = 0; k < l->nids; k++) {
            char* key = idkey_taxmap_id(&l->ids[k]);
            const TaxMapEntry* hit = NULL;
            if (*key) {
                hit = taxmap_find(m, key);
                char* dot = strchr(key, '.');
                if (!hit && dot) {
                    *dot = 0;
                    hit = taxmap_find(m, key);
                }
            }
            free(key);
            if (hit) {
                found = hit->taxid;
                m->matched = 1;
                break;
            }
        }
        l->taxid = found;
        l->has_taxid = 1;
    }
}

static void taxmap_free(TaxMap* m)
{
    for (size_t i = 0; i < m->n; i++) free(m->e[i].key);
    free(m->e);
    memset(m, 0, sizeof *m);
}

static void build_deflines(const char* defline, int oid, int is_prot, int parse_seqids,
                           int has_taxid, int64_t taxid, DeflineSet* out)
{
    memset(out, 0, sizeof *out);
    if (!parse_seqids) {
        out->n = 1;
        out->lines = xcalloc(1, sizeof(Defline));
        Defline* d = &out->lines[0];
        d->title = xstrdup(defline);
        for (char* p = d->title; *p; p++)
            if (*p == 1) *p = ' ';
        d->nids = 1;
        d->ids = xcalloc(1, sizeof(SeqId));
        d->ids[0].type = SID_GENERAL;
        d->ids[0].db = xstrdup("BL_ORD_ID");
        d->ids[0].is_num = 1;
        d->ids[0].num = oid;
        d->has_taxid = has_taxid;
        d->taxid = taxid;
        return;
    }
    /* split on Ctrl-A into separate deflines */
    const char* s = defline;
    for (;;) {
        const char* e = strchr(s, 1);
        size_t n = e ? (size_t)(e - s) : strlen(s);
        char* part = xstrndup(s, n);
        char* p = part;
        while (*p && isspace((unsigned char)*p)) p++;
        char* q = p;
        while (*q && !isspace((unsigned char)*q)) q++;
        char* token = xstrndup(p, (size_t)(q - p));
        while (*q && isspace((unsigned char)*q)) q++;

        out->lines = xrealloc(out->lines, (out->n + 1) * sizeof(Defline));
        Defline* d = &out->lines[out->n++];
        memset(d, 0, sizeof *d);
        if (*token) {
            d->nids = seqid_parse_fasta(token, is_prot, &d->ids);
        } else {
            d->nids = 1;
            d->ids = xcalloc(1, sizeof(SeqId));
            d->ids[0].type = SID_GENERAL;
            d->ids[0].db = xstrdup("BL_ORD_ID");
            d->ids[0].is_num = 1;
            d->ids[0].num = oid;
        }
        d->title = xstrdup(q); /* NCBI writes an empty title too */
        d->has_taxid = has_taxid;
        d->taxid = taxid;
        free(token);
        free(part);
        if (!e) break;
        s = e + 1;
    }
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/* duplicate id detection (-parse_seqids), case-insensitive like NCBI  */
/* ------------------------------------------------------------------ */

/* The keys lie one after another in one buffer (NUL-terminated), and the
   hash table holds their offsets plus one (0: empty): a few dozen bytes per
   id, not an allocation each. */
typedef struct {
    Buf keys;
    uint64_t* slots;
    size_t cap, n;
} IdSet;

static uint64_t hash_str(const char* s)
{
    uint64_t h = 1469598103934665603ull;
    for (; *s; s++) h = (h ^ (unsigned char)*s) * 1099511628211ull;
    return h;
}

/* The key at offset `off` of set->keys, just appended: returns 1, and drops
   it, if the set already holds it; else adds it and returns 0. */
static int idset_add(IdSet* set, size_t off)
{
    if ((set->n + 1) * 2 > set->cap) {
        size_t ncap = set->cap ? set->cap * 2 : 1024;
        uint64_t* ns = xcalloc(ncap, sizeof *ns);
        for (size_t i = 0; i < set->cap; i++) {
            if (!set->slots[i]) continue;
            size_t j = hash_str((char*)set->keys.data + set->slots[i] - 1) & (ncap - 1);
            while (ns[j]) j = (j + 1) & (ncap - 1);
            ns[j] = set->slots[i];
        }
        free(set->slots);
        set->slots = ns;
        set->cap = ncap;
    }
    const char* key = (char*)set->keys.data + off;
    size_t j = hash_str(key) & (set->cap - 1);
    while (set->slots[j]) {
        if (!strcmp((char*)set->keys.data + set->slots[j] - 1, key)) {
            set->keys.len = off;
            return 1;
        }
        j = (j + 1) & (set->cap - 1);
    }
    set->slots[j] = off + 1;
    set->n++;
    return 0;
}

static void idset_free(IdSet* set)
{
    free(set->slots);
    free(set->keys.data);
}

static void check_duplicates(IdSet* set, const DeflineSet* ds)
{
    for (int i = 0; i < ds->n; i++) {
        for (int k = 0; k < ds->lines[i].nids; k++) {
            if (seqid_is_bl_ord_id(&ds->lines[i].ids[k])) continue;
            size_t off = set->keys.len;
            seqid_fasta_string(&ds->lines[i].ids[k], &set->keys);
            buf_putc(&set->keys, 0);
            char* key = (char*)set->keys.data + off;
            for (char* c = key; *c; c++) *c = (char)toupper((unsigned char)*c);
            if (idset_add(set, off)) {
                key = (char*)set->keys.data + off; /* still there: only len was reset */
                die("duplicate sequence id '%s' (ids must be unique with "
                    "-parse_seqids)", key);
            }
        }
    }
}

static void usage(void)
{
    fprintf(stderr,
            "usage: makeblastdb -in FILE -dbtype nucl|prot [-input_type fasta|blastdb]\n"
            "                   [-out NAME] [-title TEXT] [-parse_seqids]\n"
            "                   [-taxid N | -taxid_map FILE] [-max_file_sz BYTES] [-randomize]\n"
            "                   [-blastdb_version 5|4]\n"
            "  Builds a BLAST database (format version 5, or 4 with -blastdb_version 4)\n"
            "  from FASTA, or from existing BLAST databases with -input_type blastdb\n"
            "  (-in then names one or more databases, separated by spaces; -randomize\n"
            "  shuffles their sequences).\n"
            "  -in -  reads FASTA from standard input.\n"
            "  -taxid_map FILE gives each sequence its taxid: lines 'ID TAXID', the ids\n"
            "  as in the deflines (with or without version); needs -parse_seqids for\n"
            "  FASTA input.\n");
    exit(1);
}

static uint64_t parse_size(const char* s)
{
    char* end;
    double v = strtod(s, &end);
    while (*end == ' ') end++;
    double mult = 1;
    if (!strcasecmp(end, "GB") || !strcasecmp(end, "G")) mult = 1e9;
    else if (!strcasecmp(end, "MB") || !strcasecmp(end, "M")) mult = 1e6;
    else if (!strcasecmp(end, "KB") || !strcasecmp(end, "K")) mult = 1e3;
    else if (!strcasecmp(end, "GiB")) mult = 1073741824.0;
    else if (!strcasecmp(end, "MiB")) mult = 1048576.0;
    else if (*end && strcasecmp(end, "B")) die("bad size '%s'", s);
    uint64_t r = (uint64_t)(v * mult);
    if (r >= 0x100000000ull) die("-max_file_sz must be < 4 GiB");
    if (r < 4096) die("-max_file_sz is too small");
    return r;
}

/* -input_type blastdb (CRawSeqDBSource): every sequence of the source
   databases is copied as stored (packed bases and ambiguity data are not
   re-encoded), with its deflines; the ids are always indexed. */
static void add_from_blastdb(DbWriter* w, BlastDb* db, int has_taxid, int64_t taxid,
                             TaxMap* map, int randomize)
{
    int n = 0;
    int* oids = xmalloc(((size_t)db->num_oids + 1) * sizeof *oids);
    unsigned char* walk = dbfilter_walk(db, !db->alias_need_scan);
    for (int oid = 0; oid < db->num_oids; oid++)
        if (walk ? walk[oid] : dbfilter_included(db, oid)) oids[n++] = oid;
    free(walk);
    if (randomize) { /* NCBI shuffles with a time-seeded generator too */
        NcbiRandom rnd;
        ncbi_random_seed(&rnd, (uint32_t)time(NULL));
        for (int i = n - 1; i > 0; i--) {
            int j = (int)(ncbi_random_get(&rnd) % (uint32_t)(i + 1));
            int t = oids[i];
            oids[i] = oids[j];
            oids[j] = t;
        }
    }
    Buf hdr = {0};
    IdSet ids_seen = {0};
    for (int i = 0; i < n; i++) {
        int oid = oids[i], local;
        const DbVolume* v = blastdb_volume(db, oid, &local);
        int len = blastdb_seq_length(db, oid);
        uint32_t s0 = rd_be32(v->seq_off + 4 * (size_t)local);
        uint32_t s1 = rd_be32(v->seq_off + 4 * (size_t)(local + 1));
        uint32_t a0 = w->is_prot ? s1 : rd_be32(v->amb_off + 4 * (size_t)local);
        if (w->is_prot) s1--; /* the NUL after each protein */
        Buf seq = {(unsigned char*)v->seq.data + s0, (w->is_prot ? s1 : a0) - s0, 0};
        Buf amb = {(unsigned char*)v->seq.data + a0, w->is_prot ? 0 : s1 - a0, 0};
        if (seq.len == 0) die("Error in raw data: no sequence");

        DeflineSet ds;
        if (blastdb_deflines(db, oid, &ds) != 0 || ds.n == 0)
            die("Error in raw data: no headers provided");
        if (map && map->n) {
            taxmap_apply(map, &ds);
        } else {
            for (int k = 0; k < ds.n; k++) { /* CTaxIdSet::FixTaxId (0: not set) */
                if (has_taxid && taxid != 0) ds.lines[k].taxid = taxid;
                else if (!ds.lines[k].has_taxid) ds.lines[k].taxid = 0;
                ds.lines[k].has_taxid = 1;
            }
        }
        hdr.len = 0;
        defline_set_encode(&ds, &hdr);
        if (!writer_fits(w, hdr.len, &seq, &amb, &ds)) writer_next_volume(w);
        check_duplicates(&ids_seen, &ds);
        writer_add(w, &hdr, &seq, &amb, len, &ds);
        defline_set_free(&ds);
    }
    buf_free(&hdr);
    idset_free(&ids_seen);
    free(oids);
}

/* SeqDB_SplitQuoted: names separated by spaces, a "quoted" name may
   contain spaces; the quotes are removed */
static void split_quoted(const char* s, StrList* out)
{
    const char* begin = s;
    int quoted = 0;
    for (const char* p = s;; p++) {
        int end = !*p || (quoted ? *p == '"' : (*p == ' ' || *p == '"'));
        if (end) {
            if (p > begin) strlist_add(out, xstrndup(begin, (size_t)(p - begin)));
            if (!*p) break;
            quoted = !quoted && *p == '"';
            begin = p + 1;
        }
    }
}

/* a whole name in quotes, as some programs pass paths: the name without
   them (NCBI makes a file name with the quotes and then fails) */
static const char* unquote(const char* s, char** owned)
{
    size_t n = strlen(s);
    if (n >= 2 && s[0] == '"' && s[n - 1] == '"' && !memchr(s + 1, '"', n - 2)) {
        *owned = xstrndup(s + 1, n - 2);
        return *owned;
    }
    return s;
}

int makeblastdb_main(int argc, char** argv)
{
    const char *in = NULL, *dbtype = NULL, *out = NULL, *title = NULL;
    const char* input_type = "fasta";
    int parse_seqids = 0, has_taxid = 0, randomize = 0, db_version = 5;
    int64_t taxid = 0;
    const char* taxid_map = NULL;
    uint64_t max_file = 3000000000ull;

    for (int i = 1; i < argc; i++) {
        const char* a = argv[i];
        const char* v = (i + 1 < argc) ? argv[i + 1] : NULL;
        if (!strcmp(a, "-in") && v) { in = v; i++; }
        else if (!strcmp(a, "-dbtype") && v) { dbtype = v; i++; }
        else if (!strcmp(a, "-out") && v) { out = v; i++; }
        else if (!strcmp(a, "-title") && v) { title = v; i++; }
        else if (!strcmp(a, "-input_type") && v) { input_type = v; i++; }
        else if (!strcmp(a, "-randomize")) randomize = 1;
        else if (!strcmp(a, "-parse_seqids")) parse_seqids = 1;
        else if (!strcmp(a, "-taxid") && v) { taxid = strtoll(v, NULL, 10); has_taxid = 1; i++; }
        else if (!strcmp(a, "-taxid_map") && v) { taxid_map = v; i++; }
        else if (!strcmp(a, "-max_file_sz") && v) { max_file = parse_size(v); i++; }
        else if (!strcmp(a, "-blastdb_version") && v) {
            if (!strcmp(v, "4")) db_version = 4;
            else if (!strcmp(v, "5")) db_version = 5;
            else die("-blastdb_version must be 4 or 5");
            i++;
        }
        else if (!strcmp(a, "-h") || !strcmp(a, "-help") || !strcmp(a, "--help")) usage();
        else if (!strcmp(a, "-version")) {
            printf("makeblastdb: cblast " CBLAST_VERSION " (NCBI BLAST+ 2.17.0 core)\n");
            exit(0);
        }
        else die("unknown or incomplete argument '%s' (see -help)", a);
    }
    if (!dbtype) usage();
    if (!in) in = "-"; /* NCBI's default */
    int is_prot;
    if (!strcmp(dbtype, "prot")) is_prot = 1;
    else if (!strcmp(dbtype, "nucl")) is_prot = 0;
    else die("-dbtype must be 'nucl' or 'prot'");
    int from_db = 0;
    if (!strcmp(input_type, "blastdb")) from_db = 1;
    else if (!strcmp(input_type, "asn1_bin") || !strcmp(input_type, "asn1_txt"))
        die("-input_type %s is not supported by cblast (use fasta or blastdb)", input_type);
    else if (strcmp(input_type, "fasta") != 0)
        die("-input_type must be 'fasta', 'blastdb', 'asn1_bin' or 'asn1_txt'");
    if (randomize && !from_db)
        die("Option randomize is only applicable to blastdb input type");
    if (taxid_map && has_taxid) die("-taxid and -taxid_map cannot be used together");
    if (taxid_map && !from_db && !parse_seqids)
        die("-taxid_map needs -parse_seqids (the map's ids are matched with the deflines' ids)");
    TaxMap map = {0};
    if (taxid_map) taxmap_load(&map, taxid_map, is_prot);
    char *out_owned = NULL, *in_owned = NULL;
    if (out) out = unquote(out, &out_owned);
    StrList inputs = {0};
    split_quoted(in, &inputs);
    if (inputs.n == 0) die("No valid input FASTA file or BLAST db is found.");
    if (from_db && (!out || !strcmp(out, unquote(in, &in_owned))))
        die("Cannot create a BLAST database from an existing one without changing the "
            "output name, please provide a (different) database name using -out");
    if (!out) {
        /* NCBI uses -in as given; a single quoted name works here too */
        if (inputs.n > 1 || !strcmp(inputs.items[0], "-"))
            die("Please provide a database name using -out");
        out = inputs.items[0];
    }
    if (!*out || !strcmp(out, "-")) die("Please provide a database name using -out");

    BlastDb src;
    memset(&src, 0, sizeof src);
    if (from_db) {
        if (!blastdb_exists(in, is_prot))
            die("No valid input FASTA file or BLAST db is found.");
        blastdb_open(&src, in, is_prot);
        DbListOpts lists;
        memset(&lists, 0, sizeof lists);
        dbfilter_apply(&src, &lists, "makeblastdb"); /* alias-file filters */
        if (!title) {
            if (src.nparts > 1) die("Please provide a title using -title");
            title = src.info_title;
        }
        parse_seqids = 1; /* x_ShouldParseSeqIds */
    }
    if (!title) title = in;
    if (!strcmp(title, "-")) die("Please provide a title using -title");

    atexit(remove_partial);
    DbWriter w = {0};
    w.is_prot = is_prot;
    w.out = xstrdup(out);
    w.title = xstrdup(title);
    w.date = creation_date();
    w.max_file = max_file;
    w.index = parse_seqids;
    w.v5 = db_version == 5;
    vol_open(&w);

    if (from_db) {
        add_from_blastdb(&w, &src, has_taxid, taxid, taxid_map ? &map : NULL, randomize);
        if (map.n && !map.matched)
            warn("no sequence matched any of the ids in the taxid map '%s'", taxid_map);
        taxmap_free(&map);
        if (w.total_oids == 0) die("no sequences found in '%s'", in);
        writer_finish(&w);
        g_finished = 1;
        printf("Created %s BLAST database '%s' (format version %d)\n",
               is_prot ? "protein" : "nucleotide", out, db_version);
        printf("  title: %s\n  sequences: %d\n  letters: %llu\n  volumes: %d\n", title,
               w.total_oids, (unsigned long long)w.total_letters, w.vol_names.n);
        blastdb_close(&src);
        return 0;
    }

    FastaReader fr;
    FastaRecord rec = {0};
    Buf hdr = {0}, seq = {0}, amb = {0};
    unsigned char* na4 = NULL;
    size_t na4_cap = 0;
    long skipped = 0;
    IdSet ids_seen = {0};

    for (int file = 0; file < inputs.n; file++) {
        fasta_open(&fr, inputs.items[file]);
        fr.alphabet = is_prot ? FASTA_PROT : FASTA_NUCL;
        while (fasta_next(&fr, &rec)) {
            if (rec.no_defline)
                die("Input doesn't start with a defline or comment around line %ld",
                    rec.lineno);
            if (rec.dropped)
                warn("ignoring %ld invalid residue(s) in '%s'", rec.dropped, rec.defline);
            if (rec.len == 0) {
                skipped++;
                continue;
            }
            if (rec.len > 0x7FFFFFFF) die("sequence '%s' is too long", rec.defline);
            int len = (int)rec.len;
            hdr.len = seq.len = amb.len = 0;
            if (is_prot) {
                buf_reserve(&seq, rec.len);
                for (size_t i = 0; i < rec.len; i++) {
                    unsigned char c = (unsigned char)rec.seq[i];
                    unsigned char code;
                    if (c == '-') code = 0;
                    else {
                        code = AMINOACID_TO_NCBISTDAA[c];
                        if (code == 0) {
                            warn("invalid residue '%c' in '%s'; using X", c, rec.defline);
                            code = AMINOACID_TO_NCBISTDAA['X'];
                        }
                    }
                    seq.data[seq.len++] = code;
                }
            } else {
                if (rec.len > na4_cap) {
                    na4_cap = rec.len;
                    na4 = xrealloc(na4, na4_cap);
                }
                for (size_t i = 0; i < rec.len; i++) {
                    unsigned char c = (unsigned char)rec.seq[i];
                    if (c == 'U') c = 'T';
                    unsigned char code;
                    if (c == '-') code = 0;
                    else {
                        code = IUPACNA_TO_NCBI4NA[c];
                        if (code == 0) {
                            warn("invalid base '%c' in '%s'; using N", c, rec.defline);
                            code = 0xF;
                        }
                    }
                    na4[i] = code;
                }
                pack_nucleotide(na4, len, &seq, &amb);
            }
            /* BL_ORD_ID ids hold the OID within the volume: like WriteDB, build
               the header for the current volume and rebuild it if the record
               has to go to a new one */
            DeflineSet ds;
            build_deflines(rec.defline, w.noids, is_prot, parse_seqids, has_taxid, taxid, &ds);
            if (map.n) taxmap_apply(&map, &ds);
            hdr.len = 0;
            defline_set_encode(&ds, &hdr);
            if (!writer_fits(&w, hdr.len, &seq, &amb, &ds)) {
                writer_next_volume(&w);
                defline_set_free(&ds);
                build_deflines(rec.defline, w.noids, is_prot, parse_seqids, has_taxid, taxid, &ds);
                if (map.n) taxmap_apply(&map, &ds);
                hdr.len = 0;
                defline_set_encode(&ds, &hdr);
            }
            if (parse_seqids) check_duplicates(&ids_seen, &ds);
            writer_add(&w, &hdr, &seq, &amb, len, &ds);
            defline_set_free(&ds);
        }
        fasta_close(&fr);
    }
    fasta_record_free(&rec);
    if (w.total_oids == 0) die("no sequences found in '%s'", in);
    if (map.n && !map.matched)
        warn("no sequence matched any of the ids in the taxid map '%s'", taxid_map);
    taxmap_free(&map);
    writer_finish(&w);
    g_finished = 1;

    printf("Created %s BLAST database '%s' (format version %d)\n",
           is_prot ? "protein" : "nucleotide", out, db_version);
    printf("  title: %s\n  sequences: %d\n  letters: %llu\n  volumes: %d\n", title,
           w.total_oids, (unsigned long long)w.total_letters, w.vol_names.n);
    if (skipped) printf("  skipped %ld empty sequence(s)\n", skipped);

    buf_free(&hdr);
    buf_free(&seq);
    buf_free(&amb);
    free(na4);
    idset_free(&ids_seen);
    free(w.hdr_off);
    free(w.seq_off);
    free(w.amb_off);
    free(w.og);
    free(w.srecs);
    free(w.vol_oids);
    buf_free(&w.lkeys);
    free(w.lk);
    free(w.taxids);
    free(w.tax_end);
    free(w.gis);
    strlist_free(&w.vol_names);
    free(w.out);
    free(w.title);
    free(w.date);
    strlist_free(&inputs);
    free(out_owned);
    free(in_owned);
    return 0;
}
