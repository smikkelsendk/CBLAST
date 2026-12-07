/* cblast: NCBI Seq-id / Blast-def-line handling (see seqid.h) */
#include "seqid.h"

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

/* ------------------------------------------------------------------ */
/* basic helpers                                                       */
/* ------------------------------------------------------------------ */

void seqid_free(SeqId* id)
{
    free(id->str);
    free(id->db);
    free(id->name);
    free(id->acc);
    free(id->release);
    free(id->chain_id);
    free(id->pat_number);
    free(id->doc_type);
    memset(id, 0, sizeof *id);
}

void defline_free(Defline* d)
{
    free(d->title);
    for (int j = 0; j < d->nids; j++) seqid_free(&d->ids[j]);
    free(d->ids);
    free(d->links);
    free(d->tail);
    memset(d, 0, sizeof *d);
}

void defline_set_free(DeflineSet* s)
{
    for (int i = 0; i < s->n; i++) defline_free(&s->lines[i]);
    free(s->lines);
    s->lines = NULL;
    s->n = 0;
}

static int is_all_digits(const char* s)
{
    if (!*s) return 0;
    for (; *s; s++)
        if (!isdigit((unsigned char)*s)) return 0;
    return 1;
}

/* NCBI stores numeric Object-ids as integers when they fit in an int and
 * have no leading zero. */
static int object_id_numeric(const char* s, int64_t* v)
{
    if (!is_all_digits(s)) return 0;
    if (s[0] == '0' && s[1]) return 0;
    if (strlen(s) > 10) return 0;
    int64_t x = strtoll(s, NULL, 10);
    if (x > 2147483647LL) return 0;
    *v = x;
    return 1;
}

/* ------------------------------------------------------------------ */
/* FASTA id parsing                                                    */
/* ------------------------------------------------------------------ */

typedef struct {
    const char* prefix;
    int type;
    int nfields;
} PrefixInfo;

static const PrefixInfo kPrefixes[] = {
    {"lcl", SID_LOCAL, 1},     {"bbs", SID_GIBBSQ, 1},
    {"bbm", SID_GIBBMT, 1},    {"gim", SID_GIIM, 1},
    {"gb", SID_GENBANK, 2},    {"emb", SID_EMBL, 2},
    {"pir", SID_PIR, 2},       {"sp", SID_SWISSPROT, 2},
    {"tr", SID_SWISSPROT, 2},  {"pat", SID_PATENT, 3},
    {"pgp", SID_PATENT, 3},    {"ref", SID_OTHER, 2},
    {"gnl", SID_GENERAL, 2},   {"gi", SID_GI, 1},
    {"dbj", SID_DDBJ, 2},      {"prf", SID_PRF, 2},
    {"pdb", SID_PDB, 2},       {"tpg", SID_TPG, 2},
    {"tpe", SID_TPE, 2},       {"tpd", SID_TPD, 2},
    {"gpp", SID_GPIPE, 2},     {"nat", SID_NAMED_ANNOT_TRACK, 2},
};

static const PrefixInfo* find_prefix(const char* s, size_t n)
{
    for (size_t i = 0; i < sizeof kPrefixes / sizeof kPrefixes[0]; i++) {
        if (strlen(kPrefixes[i].prefix) == n &&
            strncasecmp(kPrefixes[i].prefix, s, n) == 0)
            return &kPrefixes[i];
    }
    return NULL;
}

static int is_textseq(int t)
{
    switch (t) {
    case SID_GENBANK: case SID_EMBL: case SID_PIR: case SID_SWISSPROT:
    case SID_OTHER: case SID_DDBJ: case SID_PRF: case SID_TPG: case SID_TPE:
    case SID_TPD: case SID_GPIPE: case SID_NAMED_ANNOT_TRACK:
        return 1;
    }
    return 0;
}

static char* nonempty_dup(const char* s)
{
    return (s && *s) ? xstrdup(s) : NULL;
}

/* fill one id from a prefix and its fields; returns 0 on success */
static int build_id(const PrefixInfo* pi, char** f, int nf, SeqId* id)
{
    memset(id, 0, sizeof *id);
    id->type = pi->type;
    int64_t v;
    switch (pi->type) {
    case SID_LOCAL:
        if (!f[0][0]) return -1;
        if (object_id_numeric(f[0], &v)) {
            id->is_num = 1;
            id->num = v;
        } else {
            id->str = xstrdup(f[0]);
        }
        return 0;
    case SID_GIBBSQ: case SID_GIBBMT: case SID_GIIM: case SID_GI:
        if (!is_all_digits(f[0])) return -1;
        id->num = strtoll(f[0], NULL, 10);
        return 0;
    case SID_GENERAL:
        if (nf < 2 || !f[0][0] || !f[1][0]) return -1;
        id->db = xstrdup(f[0]);
        if (object_id_numeric(f[1], &v)) {
            id->is_num = 1;
            id->num = v;
        } else {
            id->str = xstrdup(f[1]);
        }
        return 0;
    case SID_PDB:
        if (!f[0][0]) return -1;
        id->acc = xstrdup(f[0]);
        if (nf > 1 && f[1][0]) id->chain_id = xstrdup(f[1]);
        return 0;
    case SID_PATENT:
        if (nf < 3 || !f[0][0] || !f[1][0] || !is_all_digits(f[2])) return -1;
        id->acc = xstrdup(f[0]);
        id->pat_number = xstrdup(f[1]);
        id->pat_is_app = strcasecmp(pi->prefix, "pgp") == 0;
        id->num = strtoll(f[2], NULL, 10);
        return 0;
    default:
        if (!is_textseq(pi->type)) return -1;
        {
            const char* accver = f[0];
            const char* name = nf > 1 ? f[1] : "";
            if (!accver[0] && !name[0]) return -1;
            if (accver[0]) {
                const char* dot = strrchr(accver, '.');
                if (dot && dot != accver && is_all_digits(dot + 1)) {
                    id->acc = xstrndup(accver, (size_t)(dot - accver));
                    id->has_version = 1;
                    id->version = atoi(dot + 1);
                } else {
                    id->acc = xstrdup(accver);
                }
            }
            id->name = nonempty_dup(name);
            if (pi->type == SID_SWISSPROT)
                id->release = xstrdup(strcasecmp(pi->prefix, "tr") == 0
                                          ? "unreviewed" : "reviewed");
        }
        return 0;
    }
}

/* Bare RefSeq accessions ("NC_000913.3") as NCBI's accession guide
   classifies them (accguide2.txt, RefSeq rules only).  Returns 1 if the
   token is a RefSeq accession valid for this molecule type. */
static int refseq_bare(const char* t, int is_prot, const char** prefix)
{
    *prefix = "ref";
    static const char* nuc6 = "AC NC NG NM NR NS NT NW XM XR ";
    static const char* prot6 = "AP NP XP YP ";
    static const char* nuc9 = "NM NW XM XR WC WT ";
    static const char* prot9 = "NP WP XP YP ";
    if (!isupper((unsigned char)t[0]) || !isupper((unsigned char)t[1]) || t[2] != '_')
        return 0;
    const char* p = t + 3;
    int letters = 0, digits = 0;
    while (isupper((unsigned char)p[letters])) letters++;
    while (isdigit((unsigned char)p[letters + digits])) digits++;
    const char* end = p + letters + digits;
    if (*end == '.') {
        end++;
        if (!isdigit((unsigned char)*end)) return 0;
        while (isdigit((unsigned char)*end)) end++;
    }
    if (*end) return 0;
    char pre[4] = {t[0], t[1], ' ', 0};
    int mol = 0; /* 1 nucleotide, 2 protein, 0 either */
    if (letters) {
        if (strncmp(t, "NZ_", 3) != 0) return 0;
        if (!((letters == 1 && digits == 5) || (letters == 2 && digits == 6) ||
              (letters == 4 && digits >= 8 && digits <= 10) ||
              (letters == 6 && digits >= 9 && digits <= 11)))
            return 0;
        mol = 1;
    } else {
        if (digits < 6 || digits > 9) return 0;
        if (!strcmp(pre, "AT ") && digits == 9) {
            *prefix = "nat"; /* named annotation track */
            return 1;
        }
        if (digits == 6) mol = strstr(nuc6, pre) ? 1 : strstr(prot6, pre) ? 2 : 0;
        if (digits == 9) mol = strstr(nuc9, pre) ? 1 : strstr(prot9, pre) ? 2 : 0;
        if (digits == 8 && !strcmp(pre, "ZP ")) mol = 2;
    }
    return mol == 0 || mol == (is_prot ? 2 : 1);
}

int seqid_parse_fasta(const char* token, int is_prot, SeqId** ids_out)
{
    const char* rs_prefix;
    if (!strchr(token, '|') && refseq_bare(token, is_prot, &rs_prefix)) {
        SeqId* id = xcalloc(1, sizeof *id);
        char* fields[3] = {(char*)token, "", ""};
        if (build_id(find_prefix(rs_prefix, 3), fields, 1, id) == 0) {
            *ids_out = id;
            return 1;
        }
        seqid_free(id);
        free(id);
    }
    /* split on '|' */
    StrList parts = {0};
    const char* s = token;
    for (;;) {
        const char* bar = strchr(s, '|');
        if (!bar) {
            strlist_add(&parts, xstrdup(s));
            break;
        }
        strlist_add(&parts, xstrndup(s, (size_t)(bar - s)));
        s = bar + 1;
    }

    SeqId* ids = NULL;
    int nids = 0, ok = 1, i = 0;
    if (parts.n < 2 || !find_prefix(parts.items[0], strlen(parts.items[0])))
        ok = 0;
    while (ok && i < parts.n) {
        const PrefixInfo* pi = find_prefix(parts.items[i], strlen(parts.items[i]));
        if (!pi) {
            /* trailing empty field ("ref|NP_1.1|") is fine */
            if (i == parts.n - 1 && parts.items[i][0] == 0) break;
            ok = 0;
            break;
        }
        i++;
        char* fields[3] = {"", "", ""};
        int nf = 0;
        while (nf < pi->nfields && i < parts.n) {
            /* a prefix where a later optional field should be starts the
               next id (e.g. "pdb|1ABC|gi|5") */
            if (nf > 0 && find_prefix(parts.items[i], strlen(parts.items[i])) &&
                i + 1 < parts.n)
                break;
            fields[nf++] = parts.items[i++];
        }
        if (nf == 0) {
            ok = 0;
            break;
        }
        ids = xrealloc(ids, (nids + 1) * sizeof *ids);
        if (build_id(pi, fields, nf, &ids[nids]) != 0) {
            seqid_free(&ids[nids]);
            ok = 0;
            break;
        }
        nids++;
    }
    strlist_free(&parts);

    if (!ok || nids == 0) {
        for (int k = 0; k < nids; k++) seqid_free(&ids[k]);
        free(ids);
        ids = xcalloc(1, sizeof *ids);
        ids[0].type = SID_LOCAL;
        int64_t v;
        if (object_id_numeric(token, &v)) {
            ids[0].is_num = 1;
            ids[0].num = v;
        } else {
            ids[0].str = xstrdup(token);
        }
        nids = 1;
    }
    *ids_out = ids;
    return nids;
}

/* ------------------------------------------------------------------ */
/* BER encoding                                                        */
/* ------------------------------------------------------------------ */

static void ber_len(Buf* b, size_t n)
{
    if (n < 128) {
        buf_putc(b, (unsigned char)n);
        return;
    }
    unsigned char tmp[8];
    int k = 0;
    while (n) {
        tmp[k++] = (unsigned char)(n & 0xFF);
        n >>= 8;
    }
    buf_putc(b, (unsigned char)(0x80 | k));
    while (k) buf_putc(b, tmp[--k]);
}

static void ber_open(Buf* b, unsigned char tag)
{
    buf_putc(b, tag);
    buf_putc(b, 0x80);
}

static void ber_close(Buf* b)
{
    buf_putc(b, 0);
    buf_putc(b, 0);
}

static void ber_visible_string(Buf* b, const char* s)
{
    size_t n = strlen(s);
    buf_putc(b, 0x1a);
    ber_len(b, n);
    buf_put(b, s, n);
}

static void ber_integer(Buf* b, int64_t v)
{
    unsigned char tmp[9];
    int k = 0;
    /* minimal two's complement */
    for (;;) {
        tmp[k++] = (unsigned char)(v & 0xFF);
        int64_t rest = v >> 8;
        if ((rest == 0 && !(tmp[k - 1] & 0x80)) ||
            (rest == -1 && (tmp[k - 1] & 0x80)))
            break;
        v = rest;
    }
    buf_putc(b, 0x02);
    ber_len(b, (size_t)k);
    while (k) buf_putc(b, tmp[--k]);
}

/* context-tagged explicit fields */
static void ctx_string(Buf* b, int tag, const char* s)
{
    ber_open(b, (unsigned char)(0xa0 + tag));
    ber_visible_string(b, s);
    ber_close(b);
}

static void ctx_integer(Buf* b, int tag, int64_t v)
{
    ber_open(b, (unsigned char)(0xa0 + tag));
    ber_integer(b, v);
    ber_close(b);
}

static void enc_object_id(Buf* b, int is_num, int64_t num, const char* str)
{
    if (is_num)
        ctx_integer(b, 0, num);
    else
        ctx_string(b, 1, str ? str : "");
}

static void enc_seqid(Buf* b, const SeqId* id)
{
    ber_open(b, (unsigned char)(0xa0 + id->type));
    switch (id->type) {
    case SID_LOCAL:
        enc_object_id(b, id->is_num, id->num, id->str);
        break;
    case SID_GIBBSQ: case SID_GIBBMT: case SID_GI:
        ber_integer(b, id->num);
        break;
    case SID_GIIM:
        ber_open(b, 0x30);
        ctx_integer(b, 0, id->num);
        if (id->db) ctx_string(b, 1, id->db);
        if (id->release) ctx_string(b, 2, id->release);
        ber_close(b);
        break;
    case SID_GENERAL:
        ber_open(b, 0x30);
        ctx_string(b, 0, id->db ? id->db : "");
        ber_open(b, 0xa1);
        enc_object_id(b, id->is_num, id->num, id->str);
        ber_close(b);
        ber_close(b);
        break;
    case SID_PDB:
        ber_open(b, 0x30);
        ctx_string(b, 0, id->acc ? id->acc : "");
        /* NCBI also writes the legacy integer chain for 1-char chain ids */
        if (id->chain_id && strlen(id->chain_id) == 1)
            ctx_integer(b, 1, (unsigned char)id->chain_id[0]);
        else if (!id->chain_id && id->has_chain)
            ctx_integer(b, 1, id->num);
        if (id->chain_id) ctx_string(b, 3, id->chain_id);
        ber_close(b);
        break;
    case SID_PATENT:
        ber_open(b, 0x30);
        ctx_integer(b, 0, id->num);
        ber_open(b, 0xa1);
        ber_open(b, 0x30);
        ctx_string(b, 0, id->acc ? id->acc : "");
        ber_open(b, 0xa1);
        ctx_string(b, id->pat_is_app ? 1 : 0,
                   id->pat_number ? id->pat_number : "");
        ber_close(b);
        if (id->doc_type) ctx_string(b, 2, id->doc_type);
        ber_close(b);
        ber_close(b);
        ber_close(b);
        break;
    default: /* Textseq-id */
        ber_open(b, 0x30);
        if (id->name) ctx_string(b, 0, id->name);
        if (id->acc) ctx_string(b, 1, id->acc);
        if (id->release) ctx_string(b, 2, id->release);
        if (id->has_version) ctx_integer(b, 3, id->version);
        ber_close(b);
        break;
    }
    ber_close(b);
}

void defline_set_encode(const DeflineSet* s, Buf* out)
{
    ber_open(out, 0x30);
    for (int i = 0; i < s->n; i++) {
        const Defline* d = &s->lines[i];
        ber_open(out, 0x30);
        if (d->title) ctx_string(out, 0, d->title);
        ber_open(out, 0xa1);
        ber_open(out, 0x30);
        for (int j = 0; j < d->nids; j++) enc_seqid(out, &d->ids[j]);
        ber_close(out);
        ber_close(out);
        ctx_integer(out, 2, d->has_taxid ? d->taxid : 0);
        if (d->tail_len) buf_put(out, d->tail, d->tail_len);
        ber_close(out);
    }
    ber_close(out);
}

/* ------------------------------------------------------------------ */
/* BER decoding                                                        */
/* ------------------------------------------------------------------ */

typedef struct {
    const unsigned char* p;
    const unsigned char* end;
} Cur;

typedef struct {
    unsigned tag;           /* first identifier byte */
    const unsigned char* c; /* content start */
    const unsigned char* ce;/* content end (excludes 00 00 terminator) */
} Elem;

static int ber_next(Cur* cur, Elem* e);

/* skip a complete element whose header has been read; for indefinite
   content, find the terminating 00 00 */
static int ber_find_indef_end(const unsigned char* p, const unsigned char* end,
                              const unsigned char** content_end,
                              const unsigned char** after)
{
    Cur c = {p, end};
    for (;;) {
        if (c.p + 2 > c.end) return -1;
        if (c.p[0] == 0 && c.p[1] == 0) {
            *content_end = c.p;
            *after = c.p + 2;
            return 0;
        }
        Elem child;
        if (ber_next(&c, &child) != 0) return -1;
    }
}

static int ber_next(Cur* cur, Elem* e)
{
    const unsigned char* p = cur->p;
    if (p >= cur->end) return -1;
    e->tag = *p++;
    if ((e->tag & 0x1f) == 0x1f) { /* long tag form */
        while (p < cur->end && (*p & 0x80)) p++;
        p++;
    }
    if (p >= cur->end) return -1;
    unsigned lb = *p++;
    if (lb == 0x80) {
        const unsigned char *ce, *after;
        if (ber_find_indef_end(p, cur->end, &ce, &after) != 0) return -1;
        e->c = p;
        e->ce = ce;
        cur->p = after;
        return 0;
    }
    size_t len = 0;
    if (lb & 0x80) {
        int k = lb & 0x7f;
        if (k > 8 || p + k > cur->end) return -1;
        while (k--) len = (len << 8) | *p++;
    } else {
        len = lb;
    }
    if (p + len > cur->end) return -1;
    e->c = p;
    e->ce = p + len;
    cur->p = p + len;
    return 0;
}

static char* elem_string(const Elem* e)
{
    return xstrndup((const char*)e->c, (size_t)(e->ce - e->c));
}

static int64_t elem_int(const Elem* e)
{
    int64_t v = 0;
    const unsigned char* p = e->c;
    if (p < e->ce && (*p & 0x80)) v = -1;
    for (; p < e->ce; p++) v = (v << 8) | *p;
    return v;
}

/* read the single primitive element inside an explicit context tag */
static int inner(const Elem* outer, Elem* in)
{
    Cur c = {outer->c, outer->ce};
    return ber_next(&c, in);
}

static char* ctx_get_string(const Elem* e)
{
    Elem in;
    if (inner(e, &in) != 0) return xstrdup("");
    return elem_string(&in);
}

static int64_t ctx_get_int(const Elem* e)
{
    Elem in;
    if (inner(e, &in) != 0) return 0;
    return elem_int(&in);
}

static void dec_object_id(const Elem* choice, int* is_num, int64_t* num,
                          char** str)
{
    /* choice is the Object-id CHOICE element: a0 (id) or a1 (str) */
    if ((choice->tag & 0x1f) == 0) {
        *is_num = 1;
        *num = ctx_get_int(choice);
    } else {
        *is_num = 0;
        *str = ctx_get_string(choice);
    }
}

static int dec_seqid(const Elem* choice, SeqId* id)
{
    memset(id, 0, sizeof *id);
    id->type = (int)(choice->tag & 0x1f);
    Elem v;
    if (inner(choice, &v) != 0) return -1;
    Cur c = {v.c, v.ce};
    Elem f;
    switch (id->type) {
    case SID_LOCAL:
        dec_object_id(&v, &id->is_num, &id->num, &id->str);
        break;
    case SID_GIBBSQ: case SID_GIBBMT: case SID_GI:
        id->num = elem_int(&v);
        break;
    case SID_GIIM:
        while (ber_next(&c, &f) == 0) {
            switch (f.tag & 0x1f) {
            case 0: id->num = ctx_get_int(&f); break;
            case 1: id->db = ctx_get_string(&f); break;
            case 2: id->release = ctx_get_string(&f); break;
            }
        }
        break;
    case SID_GENERAL:
        while (ber_next(&c, &f) == 0) {
            if ((f.tag & 0x1f) == 0) {
                id->db = ctx_get_string(&f);
            } else {
                Elem oc;
                if (inner(&f, &oc) == 0)
                    dec_object_id(&oc, &id->is_num, &id->num, &id->str);
            }
        }
        break;
    case SID_PDB:
        while (ber_next(&c, &f) == 0) {
            switch (f.tag & 0x1f) {
            case 0: id->acc = ctx_get_string(&f); break;
            case 1: id->has_chain = 1; id->num = ctx_get_int(&f); break;
            case 3: id->chain_id = ctx_get_string(&f); break;
            }
        }
        if (!id->chain_id && id->has_chain && id->num > 0 && id->num != 32) {
            char ch[2] = {(char)id->num, 0};
            id->chain_id = xstrdup(ch);
        }
        break;
    case SID_PATENT:
        while (ber_next(&c, &f) == 0) {
            if ((f.tag & 0x1f) == 0) {
                id->num = ctx_get_int(&f);
            } else {
                Elem cit;
                if (inner(&f, &cit) != 0) break;
                Cur cc = {cit.c, cit.ce};
                Elem g;
                while (ber_next(&cc, &g) == 0) {
                    switch (g.tag & 0x1f) {
                    case 0: id->acc = ctx_get_string(&g); break;
                    case 1: {
                        Elem ch;
                        if (inner(&g, &ch) == 0) {
                            id->pat_is_app = (ch.tag & 0x1f) == 1;
                            id->pat_number = ctx_get_string(&ch);
                        }
                        break;
                    }
                    case 2: id->doc_type = ctx_get_string(&g); break;
                    }
                }
            }
        }
        break;
    default:
        if (!is_textseq(id->type)) return 0; /* unknown: keep type only */
        while (ber_next(&c, &f) == 0) {
            switch (f.tag & 0x1f) {
            case 0: id->name = ctx_get_string(&f); break;
            case 1: id->acc = ctx_get_string(&f); break;
            case 2: id->release = ctx_get_string(&f); break;
            case 3: id->has_version = 1; id->version = (int)ctx_get_int(&f); break;
            }
        }
        break;
    }
    return 0;
}

int defline_set_decode(const unsigned char* p, size_t len, DeflineSet* s)
{
    memset(s, 0, sizeof *s);
    Cur top = {p, p + len};
    Elem set;
    if (ber_next(&top, &set) != 0 || set.tag != 0x30) return -1;
    Cur c = {set.c, set.ce};
    Elem dl;
    while (ber_next(&c, &dl) == 0) {
        s->lines = xrealloc(s->lines, (s->n + 1) * sizeof *s->lines);
        Defline* d = &s->lines[s->n++];
        memset(d, 0, sizeof *d);
        d->pig = -1;
        Cur dc = {dl.c, dl.ce};
        Elem f;
        const unsigned char* tail_start = NULL;
        for (const unsigned char* at = dc.p; ber_next(&dc, &f) == 0; at = dc.p) {
            if ((f.tag & 0x1f) > 2 && !tail_start) tail_start = at;
            switch (f.tag & 0x1f) {
            case 0:
                d->title = ctx_get_string(&f);
                break;
            case 1: {
                Elem seqof;
                if (inner(&f, &seqof) != 0) break;
                Cur ic = {seqof.c, seqof.ce};
                Elem ch;
                while (ber_next(&ic, &ch) == 0) {
                    d->ids = xrealloc(d->ids, (d->nids + 1) * sizeof *d->ids);
                    dec_seqid(&ch, &d->ids[d->nids++]);
                }
                break;
            }
            case 2:
                d->has_taxid = 1;
                d->taxid = ctx_get_int(&f);
                break;
            case 3:   /* memberships */
            case 4:   /* links */
            case 5: { /* other-info */
                Elem seqof;
                if (inner(&f, &seqof) != 0) break;
                Cur ic = {seqof.c, seqof.ce};
                Elem v;
                int field = f.tag & 0x1f;
                if (field == 4) d->has_links = 1;
                while (ber_next(&ic, &v) == 0) {
                    int64_t x = elem_int(&v);
                    if (field == 3) d->membership_sum += x;
                    else if (field == 4) {
                        d->links = xrealloc(d->links, (size_t)(d->nlinks + 1) * sizeof *d->links);
                        d->links[d->nlinks++] = x;
                    } else if (d->pig == -1 && x != -1) d->pig = x;
                }
                break;
            }
            default:
                break;
            }
        }
        if (tail_start && dc.p > tail_start) {
            d->tail_len = (size_t)(dc.p - tail_start);
            d->tail = xmalloc(d->tail_len);
            memcpy(d->tail, tail_start, d->tail_len);
        }
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* formatting                                                          */
/* ------------------------------------------------------------------ */

static void put_str(Buf* b, const char* s)
{
    if (s) buf_put(b, s, strlen(s));
}

static void put_int(Buf* b, int64_t v)
{
    char tmp[32];
    snprintf(tmp, sizeof tmp, "%lld", (long long)v);
    put_str(b, tmp);
}

static const char* textseq_prefix(const SeqId* id)
{
    switch (id->type) {
    case SID_GENBANK: return "gb";
    case SID_EMBL: return "emb";
    case SID_PIR: return "pir";
    case SID_SWISSPROT:
        return (id->release && strcmp(id->release, "unreviewed") == 0) ? "tr" : "sp";
    case SID_OTHER: return "ref";
    case SID_DDBJ: return "dbj";
    case SID_PRF: return "prf";
    case SID_TPG: return "tpg";
    case SID_TPE: return "tpe";
    case SID_TPD: return "tpd";
    case SID_GPIPE: return "gpp";
    case SID_NAMED_ANNOT_TRACK: return "nat";
    }
    return "?";
}

void seqid_fasta_string(const SeqId* id, Buf* out)
{
    switch (id->type) {
    case SID_LOCAL:
        put_str(out, "lcl|");
        if (id->is_num) put_int(out, id->num); else put_str(out, id->str);
        break;
    case SID_GIBBSQ: put_str(out, "bbs|"); put_int(out, id->num); break;
    case SID_GIBBMT: put_str(out, "bbm|"); put_int(out, id->num); break;
    case SID_GIIM: put_str(out, "gim|"); put_int(out, id->num); break;
    case SID_GI: put_str(out, "gi|"); put_int(out, id->num); break;
    case SID_GENERAL:
        put_str(out, "gnl|");
        put_str(out, id->db);
        buf_putc(out, '|');
        if (id->is_num) put_int(out, id->num); else put_str(out, id->str);
        break;
    case SID_PDB:
        put_str(out, "pdb|");
        put_str(out, id->acc);
        buf_putc(out, '|');
        put_str(out, id->chain_id);
        break;
    case SID_PATENT:
        put_str(out, id->pat_is_app ? "pgp|" : "pat|");
        put_str(out, id->acc);
        buf_putc(out, '|');
        put_str(out, id->pat_number);
        buf_putc(out, '|');
        put_int(out, id->num);
        break;
    default:
        put_str(out, textseq_prefix(id));
        buf_putc(out, '|');
        if (id->acc) {
            put_str(out, id->acc);
            if (id->has_version) {
                buf_putc(out, '.');
                put_int(out, id->version);
            }
        }
        buf_putc(out, '|');
        put_str(out, id->name);
        break;
    }
}

void seqid_label_content(const SeqId* id, int with_version, Buf* out)
{
    switch (id->type) {
    case SID_LOCAL:
        if (id->is_num) put_int(out, id->num); else put_str(out, id->str);
        break;
    case SID_GIBBSQ: case SID_GIBBMT: case SID_GIIM: case SID_GI:
        put_int(out, id->num);
        break;
    case SID_GENERAL:
        put_str(out, id->db);
        buf_putc(out, ':');
        if (id->is_num) put_int(out, id->num); else put_str(out, id->str);
        break;
    case SID_PDB:
        put_str(out, id->acc);
        if (id->chain_id) {
            buf_putc(out, '_');
            put_str(out, id->chain_id);
        }
        break;
    case SID_PATENT:
        put_str(out, id->acc);
        put_str(out, id->pat_number);
        buf_putc(out, '_');
        put_int(out, id->num);
        break;
    default:
        if (id->acc) {
            put_str(out, id->acc);
            if (with_version && id->has_version) {
                buf_putc(out, '.');
                put_int(out, id->version);
            }
        } else {
            put_str(out, id->name);
        }
        break;
    }
}

/* CSeq_id::TextScore (lower is better) */
static int text_score(const SeqId* id)
{
    int base;
    switch (id->type) {
    case SID_OTHER: case SID_SWISSPROT: case SID_PIR: case SID_PDB:
    case SID_GENBANK: case SID_EMBL: case SID_DDBJ: case SID_TPG:
    case SID_TPE: case SID_TPD:
        base = 10; break;
    case SID_GPIPE: case SID_NAMED_ANNOT_TRACK: case SID_PRF:
        base = 20; break;
    case SID_PATENT: base = 50; break;
    case SID_LOCAL: base = 50; break;
    case SID_GENERAL: base = 60; break;
    case SID_GI: base = 70; break;
    case SID_GIIM: case SID_GIBBMT: case SID_GIBBSQ: base = 1000; break;
    default: base = 90; break;
    }
    int score = base * 10;
    if (id->type == SID_GENERAL) {
        if (id->db && strcmp(id->db, "TRACE") == 0) score += 5;
    } else if (is_textseq(id->type)) {
        if (!id->has_version) score += 4;
        if (!id->acc) score += 3;
        if (!id->name) score += 2;
    }
    return score;
}

int seqid_best_index(const SeqId* ids, int n)
{
    int best = -1, best_score = 0;
    for (int i = 0; i < n; i++) {
        int s = text_score(&ids[i]);
        if (best < 0 || s < best_score) {
            best = i;
            best_score = s;
        }
    }
    return best;
}

int seqid_gi_index(const SeqId* ids, int n)
{
    for (int i = 0; i < n; i++)
        if (ids[i].type == SID_GI) return i;
    return -1;
}

int seqid_is_bl_ord_id(const SeqId* id)
{
    return id->type == SID_GENERAL && id->db && strcmp(id->db, "BL_ORD_ID") == 0;
}

/* ------------------------------------------------------------------ */
/* index keys                                                          */
/* ------------------------------------------------------------------ */

static void ik_put(Buf* b, const char* s) { buf_put(b, s, strlen(s)); }

static void ik_put_i64(Buf* b, int64_t v)
{
    char t[32];
    snprintf(t, sizeof t, "%lld", (long long)v);
    ik_put(b, t);
}

static void ik_lower(char* s)
{
    for (; *s; s++) *s = (char)tolower((unsigned char)*s);
}

/* The string keys an id gets in a version 4 string index
   (CWriteDB_IsamIndex::x_AddStringIds, non-sparse), or the keys a version 5
   (LMDB) database is searched by (v5 != 0); all in lower case. */
void seqid_index_keys(const SeqId* id, int v5, StrList* keys)
{
    Buf b = {0};
#define ADD() do { buf_putc(&b, 0); char* k = xstrdup((char*)b.data); ik_lower(k); \
                   strlist_add(keys, k); b.len = 0; } while (0)
    switch (id->type) {
    case SID_GI:
        break;
    case SID_PDB: {
        ik_put(&b, id->acc ? id->acc : "");
        ADD();
        seqid_fasta_string(id, &b);
        buf_putc(&b, 0);
        char* full = xstrdup((char*)b.data);
        b.len = 0;
        strlist_add(keys, xstrdup(full));
        ik_lower(keys->items[keys->n - 1]);
        if (strlen(full) > 4) {
            char* shrt = xstrdup(full + 4);
            ik_lower(shrt);
            strlist_add(keys, xstrdup(shrt));
            if (shrt[4] == '|') shrt[4] = ' ';
            strlist_add(keys, shrt);
        }
        free(full);
        break;
    }
    case SID_LOCAL:
        seqid_fasta_string(id, &b);
        ADD();
        if (!id->is_num && id->str) { ik_put(&b, id->str); ADD(); }
        break;
    case SID_GENERAL:
        seqid_fasta_string(id, &b);
        ADD();
        if (!v5 && !id->is_num && id->str) { ik_put(&b, id->str); ADD(); }
        break;
    case SID_GENBANK: case SID_EMBL: case SID_PIR: case SID_SWISSPROT:
    case SID_OTHER: case SID_DDBJ: case SID_PRF: case SID_TPG: case SID_TPE:
    case SID_TPD: case SID_GPIPE: case SID_NAMED_ANNOT_TRACK:
        if (v5) { /* LMDB: the accession (with and without version) or the FASTA string */
            if (id->acc && *id->acc) {
                ik_put(&b, id->acc);
                ADD();
                if (id->has_version) {
                    ik_put(&b, id->acc);
                    buf_putc(&b, '.');
                    ik_put_i64(&b, id->version);
                    ADD();
                }
            } else {
                seqid_fasta_string(id, &b);
                ADD();
            }
            break;
        }
        if (id->acc && *id->acc) { ik_put(&b, id->acc); ADD(); }
        if (id->name && *id->name && !(id->acc && !strcasecmp(id->acc, id->name))) {
            ik_put(&b, id->name);
            ADD();
        }
        if (id->has_version && id->version && id->acc && *id->acc) {
            ik_put(&b, id->acc);
            buf_putc(&b, '.');
            ik_put_i64(&b, id->version);
            ADD();
        }
        break;
    default:
        seqid_fasta_string(id, &b);
        ADD();
        break;
    }
#undef ADD
    buf_free(&b);
}
