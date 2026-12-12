/* cblast: blastdbcmd (database information and sequence export)
 *
 * Supports -info, sequence retrieval by -entry (ids, comma lists or "all")
 * and -entry_batch, FASTA output and the per-sequence -outfmt fields, with
 * -range, -strand, -line_length, -target_only, -get_dups and -ctrl_a.
 * Output follows NCBI blastdbcmd 2.17.0 (CBlastDB_FastaFormatter,
 * CBlastDB_SeqFormatter, CBlastDeflineUtil).
 *
 * Identifiers are looked up by one scan over the database headers, using
 * the keys makeblastdb puts in its string/gi indices; the index files
 * themselves (ISAM, LMDB) are not read.
 */
#define _POSIX_C_SOURCE 200809L
#include "blastdb.h"
#include "idkey.h"
#include "dbfilter.h"
#include "idlist.h"
#include "dbindex.h"
#include "seqid.h"
#include "util.h"
#include "taxdb.h"

#include <algo/blast/core/blast_encoding.h>

#include <ctype.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* options                                                             */
/* ------------------------------------------------------------------ */

typedef struct {
    const char* db;
    const char* dbtype;
    const char* entry;
    const char* entry_batch;
    const char* range;
    const char* strand;
    const char* out;
    const char* outfmt;
    int info, exact_length, target_only, get_dups, ctrl_a, tax_info;
    const char* taxids;      /* -taxids a,b,c */
    const char* taxidlist;   /* -taxidlist FILE */
    int no_taxid_expansion;
    int line_length;
} Args;

static void usage(void)
{
    fprintf(stderr,
        "usage: blastdbcmd -db NAME [-dbtype guess|nucl|prot] (-info | -entry IDS | -entry_batch FILE)\n"
        "                  [options]\n\n"
        "options:\n"
        "  -db NAME            BLAST database name (default nr)\n"
        "  -dbtype TYPE        guess (default), nucl or prot\n"
        "  -info               print database information\n"
        "  -tax_info           print the database's taxids; -outfmt with %%T taxid,\n"
        "                      %%S %%L %%K %%B names, %%n number of sequences\n"
        "                      (default %%f: '%%T %%S %%L %%K %%B', tab-separated)\n"
        "  -exact_length       with -info: count the letters of every sequence\n"
        "  -entry IDS          comma-separated sequence ids, or 'all'\n"
        "  -entry_batch FILE   one id per line, optionally followed by a range\n"
        "                      (from-to) and/or 'minus'\n"
        "  -range FROM-TO      1-based range to extract (TO may be omitted)\n"
        "  -strand STRAND      plus (default) or minus\n"
        "  -outfmt FORMAT      %%f (FASTA, default) or a template using:\n"
        "                      %%s sequence  %%a accession  %%g gi  %%o OID  %%i seq id\n"
        "                      %%t title  %%l length  %%h hash  %%T taxid  %%X leaf taxids\n"
        "                      %%e membership  %%P PIG  %%n links  %%m masks\n"
        "                      %%L %%C %%S %%N %%B %%K taxonomy names (N/A: no taxdb)\n"
        "  -taxids IDS         print the sequences with these comma-separated taxids\n"
        "                      (and their descendants, from taxonomy4blast.sqlite3)\n"
        "  -taxidlist FILE     as -taxids, one taxid per line\n"
        "  -no_taxid_expansion do not add the descendants of the taxids\n"
        "  -target_only        print only the defline of the requested id\n"
        "  -get_dups           with -entry_batch: print every sequence with the id\n"
        "  -line_length N      FASTA line length (default 80)\n"
        "  -ctrl_a             separate deflines with Ctrl-A instead of ' >'\n"
        "  -out FILE           output file (default stdout)\n");
    exit(1);
}

static const char* kUnsupported[] = {
    "ipg", "ipg_batch", "metadata", "metadata_output_prefix",
    "mask_sequence_with",
    "show_blastdb_search_path", "list", "remove_redundant_dbs", "recursive",
    "list_outfmt", "long_seqids", "logfile", NULL};

static void parse_args(int argc, char** argv, Args* a)
{
    memset(a, 0, sizeof *a);
    a->db = "nr";
    a->dbtype = "guess";
    a->line_length = 80;
    for (int i = 1; i < argc; i++) {
        const char* s = argv[i];
        if (s[0] != '-') die("unexpected argument '%s' (see -help)", s);
        const char* k = s + 1;
        if (!strcmp(k, "h") || !strcmp(k, "help") || !strcmp(k, "-help")) usage();
        if (!strcmp(k, "version")) {
            printf("blastdbcmd: cblast " CBLAST_VERSION " (NCBI BLAST+ 2.17.0 core)\n");
            exit(0);
        }
        if (!strcmp(k, "info")) { a->info = 1; continue; }
        if (!strcmp(k, "tax_info")) { a->tax_info = 1; continue; }
        if (!strcmp(k, "no_taxid_expansion")) { a->no_taxid_expansion = 1; continue; }
        if (!strcmp(k, "exact_length")) { a->exact_length = 1; continue; }
        if (!strcmp(k, "target_only")) { a->target_only = 1; continue; }
        if (!strcmp(k, "get_dups")) { a->get_dups = 1; continue; }
        if (!strcmp(k, "ctrl_a")) { a->ctrl_a = 1; continue; }
        for (int u = 0; kUnsupported[u]; u++)
            if (!strcmp(k, kUnsupported[u]))
                die("option -%s is not supported by cblast", k);
        if (i + 1 >= argc) die("option %s needs a value", s);
        const char* v = argv[++i];
        if (!strcmp(k, "db")) a->db = v;
        else if (!strcmp(k, "dbtype")) a->dbtype = v;
        else if (!strcmp(k, "entry")) a->entry = v;
        else if (!strcmp(k, "entry_batch")) a->entry_batch = v;
        else if (!strcmp(k, "range")) a->range = v;
        else if (!strcmp(k, "strand")) a->strand = v;
        else if (!strcmp(k, "out")) a->out = v;
        else if (!strcmp(k, "outfmt")) a->outfmt = v;
        else if (!strcmp(k, "taxids")) a->taxids = v;
        else if (!strcmp(k, "taxidlist")) a->taxidlist = v;
        else if (!strcmp(k, "line_length")) {
            char* e;
            long n = strtol(v, &e, 10);
            if (*e || n < 1) die("-line_length must be an integer >= 1");
            a->line_length = (int)n;
        } else die("unknown argument '%s' (see -help)", s);
    }
    if (strcmp(a->dbtype, "guess") && strcmp(a->dbtype, "nucl") && strcmp(a->dbtype, "prot"))
        die("-dbtype must be guess, nucl or prot");
    if (a->strand && strcmp(a->strand, "plus") && strcmp(a->strand, "minus"))
        die("-strand must be plus or minus");
    if (a->entry && a->entry_batch) die("-entry and -entry_batch cannot be used together");
    if (a->info && (a->entry || a->entry_batch || a->outfmt || a->range || a->strand))
        die("-info cannot be combined with sequence retrieval options");
    int by_tax = a->taxids || a->taxidlist;
    if (a->tax_info && (a->info || a->entry || a->entry_batch || a->range || a->strand ||
                        a->target_only || a->ctrl_a || a->get_dups || by_tax ||
                        a->no_taxid_expansion))
        die("-tax_info cannot be combined with -info or sequence retrieval options");
    if (a->taxids && a->taxidlist) die("-taxids and -taxidlist cannot be used together");
    if (by_tax && (a->info || a->entry || a->entry_batch))
        die("-taxids and -taxidlist cannot be combined with -info, -entry or -entry_batch");
    if (a->no_taxid_expansion && !by_tax)
        die("-no_taxid_expansion requires -taxids or -taxidlist");
    if (!a->info && !a->tax_info && !by_tax && !a->entry && !a->entry_batch)
        die("one of -info, -tax_info, -entry, -entry_batch, -taxids or -taxidlist is required "
            "(see -help)");
    /* CArgDescriptions checks an input file when it parses the arguments */
    if (a->taxidlist) {
        FILE* f = fopen(a->taxidlist, "rb");
        if (!f) {
            fprintf(stderr, "Command line argument error: Argument \"taxidlist\". File is not "
                            "accessible:  `%s'\n", a->taxidlist);
            exit(1);
        }
        fclose(f);
    }
    if (a->entry_batch && (a->range || a->strand))
        die("-range and -strand cannot be used with -entry_batch (give them per line)");
}

/* ------------------------------------------------------------------ */
/* small helpers                                                       */
/* ------------------------------------------------------------------ */

static void put(Buf* b, const char* s) { buf_put(b, s, strlen(s)); }

static void put_i64(Buf* b, int64_t v)
{
    char t[32];
    snprintf(t, sizeof t, "%lld", (long long)v);
    put(b, t);
}

static void put_buf(Buf* b, const Buf* x) { buf_put(b, x->data, x->len); }

/* 1234567 -> "1,234,567" */
static void lower(char* s)
{
    for (; *s; s++) *s = (char)tolower((unsigned char)*s);
}

static int all_digits(const char* s)
{
    if (!*s) return 0;
    for (; *s; s++)
        if (!isdigit((unsigned char)*s)) return 0;
    return 1;
}

/* GetBareId: gi, prf and pir ids as FASTA strings, others as
   GetSeqIdString(true) */
static void bare_id(const SeqId* id, Buf* out)
{
    if (id->type == SID_GI || id->type == SID_PRF || id->type == SID_PIR)
        seqid_fasta_string(id, out);
    else
        seqid_label_content(id, 1, out);
}

/* ------------------------------------------------------------------ */
/* id lookup                                                           */
/* ------------------------------------------------------------------ */


static const char* kFastaTypes[] = {"lcl", "bbs", "bbm", "gim", "gb", "emb", "pir", "sp",
                                    "tr", "pat", "pgp", "ref", "gnl", "gi", "dbj", "prf",
                                    "pdb", "tpg", "tpe", "tpd", "gpp", "nat", NULL};

/* does s start with a FASTA id type tag followed by '|'? */
static int looks_like_fasta_id(const char* s)
{
    const char* bar = strchr(s, '|');
    if (!bar) return 0;
    size_t n = (size_t)(bar - s);
    for (int i = 0; kFastaTypes[i]; i++)
        if (strlen(kFastaTypes[i]) == n && !strncasecmp(s, kFastaTypes[i], n)) return 1;
    return 0;
}

/* is s an accession as CSeq_id::IdentifyAccession knows it (approximately) */
static int run_alpha(const char* s, int n) { for (int i = 0; i < n; i++) if (!isalpha((unsigned char)s[i])) return 0; return 1; }
static int run_digit(const char* s, int n) { for (int i = 0; i < n; i++) if (!isdigit((unsigned char)s[i])) return 0; return 1; }

static int is_accession(const char* s)
{
    int n = (int)strlen(s);
    const char* dot = strchr(s, '.');
    if (dot) {
        if (!run_digit(dot + 1, (int)strlen(dot + 1)) || !dot[1]) return 0;
        n = (int)(dot - s);
    }
    int a = 0;
    while (a < n && isalpha((unsigned char)s[a])) a++;
    if (a == 2 && n > 3 && s[2] == '_') { /* RefSeq */
        int b = 3;
        while (b < n && isalpha((unsigned char)s[b])) b++;
        int d = n - b;
        if (!run_digit(s + b, d)) return 0;
        if (b == 3) return d >= 6 && d <= 9;
        return (b - 3 == 4 && d >= 8 && d <= 10) || (b - 3 == 6 && d >= 9 && d <= 11);
    }
    int d = n - a;
    if (run_digit(s + a, d) && d > 0) {
        if (a == 1) return d == 5;
        if (a == 2) return d == 6 || d == 8;
        if (a == 3) return d == 5 || d == 7;
        if (a == 4) return d >= 8 && d <= 10;
        if (a == 5) return d == 7;
        if (a == 6) return d >= 9 && d <= 11;
        return 0;
    }
    /* UniProt: [OPQ][0-9][A-Z0-9]{3}[0-9] | [A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2} */
    if (n == 6 || n == 10) {
        char c0 = (char)toupper((unsigned char)s[0]);
        if (!isalpha((unsigned char)c0) || !isdigit((unsigned char)s[1]) ||
            !isdigit((unsigned char)s[5])) return 0;
        if (n == 6 && (c0 == 'O' || c0 == 'P' || c0 == 'Q'))
            return isalnum((unsigned char)s[2]) && isalnum((unsigned char)s[3]) &&
                   isalnum((unsigned char)s[4]);
        for (int k = 2; k < n; k += 4)
            if (!isalpha((unsigned char)s[k]) || !isalnum((unsigned char)s[k + 1]) ||
                !isalnum((unsigned char)s[k + 2]) || !isdigit((unsigned char)s[k + 3]))
                return 0;
        return 1;
    }
    return 0;
}

static int is_textseq_type(int t)
{
    switch (t) {
    case SID_GENBANK: case SID_EMBL: case SID_PIR: case SID_SWISSPROT: case SID_OTHER:
    case SID_DDBJ: case SID_PRF: case SID_TPG: case SID_TPE: case SID_TPD:
    case SID_GPIPE: case SID_NAMED_ANNOT_TRACK:
        return 1;
    }
    return 0;
}

static int str_eq_ci(const char* a, const char* b)
{
    return a && b && !strcasecmp(a, b);
}

/* does id match the target (CSeq_id Compare == e_YES)?  any_text: the
   target is a bare accession of unknown database */
static int id_matches(const SeqId* id, const SeqId* t, int any_text)
{
    if (t->type == SID_GI) return id->type == SID_GI && id->num == t->num;
    if (is_textseq_type(t->type)) {
        if (!is_textseq_type(id->type)) return 0;
        if (!any_text && id->type != t->type) return 0;
        if (t->acc && *t->acc) {
            if (!str_eq_ci(id->acc, t->acc)) return 0;
            return !t->has_version || (id->has_version && id->version == t->version);
        }
        return t->name && str_eq_ci(id->name, t->name);
    }
    if (t->type != id->type) return 0;
    switch (t->type) {
    case SID_LOCAL:
        if (t->is_num != id->is_num) return 0;
        return t->is_num ? t->num == id->num : (id->str && t->str && !strcmp(id->str, t->str));
    case SID_GENERAL:
        if (!str_eq_ci(id->db, t->db)) return 0;
        if (t->is_num != id->is_num) return 0;
        return t->is_num ? t->num == id->num : (id->str && t->str && !strcmp(id->str, t->str));
    case SID_PDB:
        if (!str_eq_ci(id->acc, t->acc)) return 0;
        if (!t->chain_id || !*t->chain_id) return 1;
        return id->chain_id && !strcmp(id->chain_id, t->chain_id);
    default: {
        Buf a = {0}, b = {0};
        seqid_fasta_string(id, &a);
        seqid_fasta_string(t, &b);
        int eq = a.len == b.len && !memcmp(a.data, b.data, a.len);
        buf_free(&a);
        buf_free(&b);
        return eq;
    }
    }
}

/* the defline of a sequence that holds the target id (as given to
   -target_only), or -1: CSeqDBVol::GetBioseq with a target gi/Seq-id */
static int find_target_defline(const DeflineSet* ds, const char* text, int is_prot)
{
    SeqId t;
    memset(&t, 0, sizeof t);
    SeqId* parsed = NULL;
    int np = 0, any_text = 0;
    size_t tl = strlen(text);
    if (strchr(text, '|') && !looks_like_fasta_id(text)) {
        return -1; /* not a valid Seq-id: CSeq_id throws */
    } else if (all_digits(text)) {
        t.type = SID_GI;
        t.num = strtoll(text, NULL, 10);
    } else if (looks_like_fasta_id(text)) {
        np = seqid_parse_fasta(text, is_prot, &parsed);
        t = parsed[0];
    } else {
        const char* us = strchr(text, '_');
        if (us && us - text == 4 && isdigit((unsigned char)text[0]) && us[1]) {
            t.type = SID_PDB;
            t.acc = xstrndup(text, 4);
            t.chain_id = xstrdup(us + 1);
        } else if (tl == 4 && isdigit((unsigned char)text[0]) && isalnum((unsigned char)text[1]) &&
                   isalnum((unsigned char)text[2]) && isalnum((unsigned char)text[3])) {
            t.type = SID_PDB; /* PDB molecule, any chain */
            t.acc = xstrdup(text);
        } else if ((tl == 8 || tl == 9) && run_digit(text, 7) && run_alpha(text + 7, (int)tl - 7)) {
            t.type = SID_PRF; /* PRF name such as 1234567A */
            t.name = xstrdup(text);
        } else if (is_accession(text)) {
            t.type = SID_GENBANK;
            any_text = 1;
            const char* dot = strchr(text, '.');
            t.acc = dot ? xstrndup(text, (size_t)(dot - text)) : xstrdup(text);
            if (dot) {
                t.has_version = 1;
                t.version = atoi(dot + 1);
            }
        } else {
            t.type = SID_LOCAL;
            t.str = xstrdup(text);
        }
    }
    int found = -1;
    for (int d = 0; d < ds->n && found < 0; d++)
        for (int k = 0; k < ds->lines[d].nids && found < 0; k++) {
            const SeqId* id = &ds->lines[d].ids[k];
            if (id_matches(id, &t, any_text)) found = d;
            /* a numeric target also matches the local id with that text */
            if (t.type == SID_GI && id->type == SID_LOCAL &&
                ((id->is_num && id->num == t.num) || (!id->is_num && id->str && !strcmp(id->str, text))))
                found = d;
        }
    if (np) {
        for (int i = 0; i < np; i++) seqid_free(&parsed[i]);
        free(parsed);
    } else {
        seqid_free(&t);
    }
    return found;
}

typedef struct {
    char* text;   /* as given */
    int64_t gi;   /* > 0: look up as gi first */
    char* key;    /* string key (lower case) */
    char* key_raw; /* the same, case kept (version 5 lookups) */
    int* oids;
    int noids;
    int* dl;      /* index of the first matching defline, per oid */
} Query;

/* SeqDB_SimplifyAccession, approximately */
static void query_init(Query* q, const char* text, int is_prot, int v5)
{
    memset(q, 0, sizeof *q);
    q->text = xstrdup(text);
    Buf b = {0};
    if (all_digits(text)) {
        q->gi = strtoll(text, NULL, 10);
        put(&b, "lcl|");
        put(&b, text);
    } else if (looks_like_fasta_id(text)) {
        SeqId* ids = NULL;
        int n = seqid_parse_fasta(text, is_prot, &ids);
        int best = seqid_best_index(ids, n);
        const SeqId* id = &ids[best >= 0 ? best : 0];
        if (id->type == SID_GI) {
            q->gi = id->num;
        } else if ((id->acc && *id->acc && id->type != SID_PDB && id->type != SID_PATENT) ||
                   ((id->type == SID_GENBANK || id->type == SID_SWISSPROT ||
                     id->type == SID_PIR || id->type == SID_PRF) && id->name && *id->name)) {
            if (id->acc && *id->acc) {
                put(&b, id->acc);
                if (id->has_version) {
                    buf_putc(&b, '.');
                    put_i64(&b, id->version);
                }
            } else if (v5) {
                seqid_fasta_string(id, &b); /* LMDB keeps name-only ids as FASTA strings */
            } else {
                put(&b, id->name);
            }
        } else {
            seqid_fasta_string(id, &b);
        }
        for (int i = 0; i < n; i++) seqid_free(&ids[i]);
        free(ids);
    } else {
        const char* us = strchr(text, '_');
        size_t len = strlen(text);
        if (us && us - text == 4 && len > 5 && isdigit((unsigned char)text[0])) {
            /* PDB "1ABC_A" */
            put(&b, "pdb|");
            buf_put(&b, text, 4);
            buf_putc(&b, '|');
            put(&b, us + 1);
        } else if (v5 && strchr(text, ':') && text[0] != ':' && strchr(text, ':')[1]) {
            /* "db:tag" names a general id in version 5 lookups */
            const char* c = strchr(text, ':');
            put(&b, "gnl|");
            buf_put(&b, text, (size_t)(c - text));
            buf_putc(&b, '|');
            put(&b, c + 1);
        } else {
            put(&b, text);
        }
    }
    buf_putc(&b, 0);
    q->key_raw = xstrdup((char*)b.data);
    q->key = xstrdup((char*)b.data);
    lower(q->key);
    buf_free(&b);
}

static void query_free(Query* q)
{
    free(q->text);
    free(q->key);
    free(q->key_raw);
    free(q->oids);
    free(q->dl);
}

static void query_add(Query* q, int oid, int dl)
{
    if (q->noids && q->oids[q->noids - 1] == oid) return;
    q->oids = xrealloc(q->oids, (size_t)(q->noids + 1) * sizeof *q->oids);
    q->dl = xrealloc(q->dl, (size_t)(q->noids + 1) * sizeof *q->dl);
    q->oids[q->noids] = oid;
    q->dl[q->noids] = dl;
    q->noids++;
}

/* simple string hash table: key -> list of query indices */
typedef struct {
    char** keys;
    int* first;   /* first query with this key */
    int* next;    /* per query: next query with the same key */
    size_t cap;
} KeyTable;

static uint64_t hash_str(const char* s)
{
    uint64_t h = 1469598103934665603ull;
    for (; *s; s++) h = (h ^ (unsigned char)*s) * 1099511628211ull;
    return h;
}

static void table_build(KeyTable* t, Query* qs, int nq)
{
    t->cap = 16;
    while (t->cap < (size_t)nq * 2) t->cap *= 2;
    t->keys = xcalloc(t->cap, sizeof *t->keys);
    t->first = xmalloc(t->cap * sizeof *t->first);
    t->next = xmalloc((size_t)(nq ? nq : 1) * sizeof *t->next);
    for (int i = 0; i < nq; i++) {
        size_t h = hash_str(qs[i].key) & (t->cap - 1);
        while (t->keys[h] && strcmp(t->keys[h], qs[i].key)) h = (h + 1) & (t->cap - 1);
        if (!t->keys[h]) {
            t->keys[h] = qs[i].key;
            t->first[h] = -1;
        }
        /* append at the end to keep query order */
        t->next[i] = -1;
        if (t->first[h] < 0) t->first[h] = i;
        else {
            int j = t->first[h];
            while (t->next[j] >= 0) j = t->next[j];
            t->next[j] = i;
        }
    }
}

static int table_find(const KeyTable* t, const char* key)
{
    size_t h = hash_str(key) & (t->cap - 1);
    while (t->keys[h]) {
        if (!strcmp(t->keys[h], key)) return t->first[h];
        h = (h + 1) & (t->cap - 1);
    }
    return -1;
}

static void table_free(KeyTable* t)
{
    free(t->keys);
    free(t->first);
    free(t->next);
}

/* order of two OIDs in a version 4 string index */
static int oid_text_cmp(const BlastDb* db, int a, int b)
{
    int la, lb;
    const DbVolume* va = blastdb_volume(db, a, &la);
    const DbVolume* vb = blastdb_volume(db, b, &lb);
    if (va != vb) return va < vb ? -1 : 1;
    char sa[16], sb[16];
    snprintf(sa, sizeof sa, "%d", la);
    snprintf(sb, sizeof sb, "%d", lb);
    return strcmp(sa, sb);
}

/* Find the OIDs of all queries with one scan over the headers (databases
   without id indices).  Gi queries that find a gi do not look for string
   keys. */
static void lookup_scan(const BlastDb* db, Query* qs, int nq)
{
    KeyTable t;
    table_build(&t, qs, nq);
    int any_gi = 0;
    for (int i = 0; i < nq; i++) any_gi |= qs[i].gi > 0;
    /* gi pass */
    if (any_gi) {
        for (int oid = 0; oid < db->num_oids; oid++) {
            DeflineSet ds;
            if (blastdb_deflines(db, oid, &ds)) continue;
            for (int d = 0; d < ds.n; d++)
                for (int k = 0; k < ds.lines[d].nids; k++) {
                    const SeqId* id = &ds.lines[d].ids[k];
                    if (id->type != SID_GI) continue;
                    for (int i = 0; i < nq; i++) /* GiToOid: one OID */
                        if (qs[i].gi == id->num && !qs[i].noids) query_add(&qs[i], oid, d);
                }
            defline_set_free(&ds);
        }
    }
    /* queries resolved as gi are done; the rest are looked up as strings */
    int v5 = db->nvols && db->vols[0].version == 5;
    int need_str = 0;
    char* done = xcalloc((size_t)(nq ? nq : 1), 1);
    for (int i = 0; i < nq; i++) {
        done[i] = qs[i].noids > 0;
        if (!done[i]) need_str = 1;
    }
    if (need_str) {
        StrList keys = {0};
        for (int oid = 0; oid < db->num_oids; oid++) {
            DeflineSet ds;
            if (blastdb_deflines(db, oid, &ds)) continue;
            for (int d = 0; d < ds.n; d++) {
                for (int k = 0; k < ds.lines[d].nids; k++) {
                    const SeqId* id = &ds.lines[d].ids[k];
                    if (seqid_is_bl_ord_id(id)) continue; /* not indexed */
                    seqid_index_keys(id, v5, &keys);
                    for (int j = 0; j < keys.n; j++) {
                        for (int i = table_find(&t, keys.items[j]); i >= 0; i = t.next[i])
                            if (!done[i]) query_add(&qs[i], oid, d);
                    }
                    strlist_free(&keys);
                }
            }
            defline_set_free(&ds);
        }
    }
    /* A version 4 string index holds "key<02>oid" records sorted as text, so
       the OIDs of one key come back per volume in decimal-string order */
    if (db->nvols && db->vols[0].version == 4) {
        for (int i = 0; i < nq; i++) {
            if (done[i] || qs[i].noids < 2) continue;
            for (int x = 1; x < qs[i].noids; x++) {
                int o = qs[i].oids[x], d = qs[i].dl[x], y = x - 1;
                while (y >= 0 && oid_text_cmp(db, qs[i].oids[y], o) > 0) {
                    qs[i].oids[y + 1] = qs[i].oids[y];
                    qs[i].dl[y + 1] = qs[i].dl[y];
                    y--;
                }
                qs[i].oids[y + 1] = o;
                qs[i].dl[y + 1] = d;
            }
        }
    }
    free(done);
    table_free(&t);
}

/* the key of an id in an LMDB accession table (CWriteDB_LMDB): the
   accession (with version), "db:tag", "MOL_CHAIN", the local id, or the
   FASTA string of a name-only id */
static char* lmdb_key(const char* key, int is_prot)
{
    if (!looks_like_fasta_id(key)) return xstrdup(key);
    SeqId* ids = NULL;
    int n = seqid_parse_fasta(key, is_prot, &ids);
    if (n <= 0) return xstrdup(key);
    int best = seqid_best_index(ids, n);
    const SeqId* id = &ids[best >= 0 ? best : 0];
    Buf b = {0};
    switch (id->type) {
    case SID_GENERAL:
        put(&b, id->db ? id->db : "");
        buf_putc(&b, ':');
        if (id->is_num) put_i64(&b, id->num);
        else put(&b, id->str ? id->str : "");
        break;
    case SID_PDB:
        put(&b, id->acc ? id->acc : "");
        if (id->chain_id && *id->chain_id) {
            buf_putc(&b, '_');
            put(&b, id->chain_id);
        }
        break;
    case SID_LOCAL:
        if (id->is_num) put_i64(&b, id->num);
        else put(&b, id->str ? id->str : "");
        break;
    default:
        if (is_textseq_type(id->type) && id->acc && *id->acc) {
            put(&b, id->acc);
            if (id->has_version) {
                buf_putc(&b, '.');
                put_i64(&b, id->version);
            }
        } else {
            seqid_fasta_string(id, &b);
        }
    }
    buf_putc(&b, 0);
    for (int i = 0; i < n; i++) seqid_free(&ids[i]);
    free(ids);
    return (char*)b.data;
}

/* does the database store real sequence ids (made with -parse_seqids)? */
static int has_seqids(const BlastDb* db)
{
    DeflineSet ds;
    if (db->num_oids == 0 || blastdb_deflines(db, 0, &ds)) return 0;
    int real = ds.n > 0 && ds.lines[0].nids > 0 && !seqid_is_bl_ord_id(&ds.lines[0].ids[0]);
    defline_set_free(&ds);
    return real;
}

/* Find the OIDs of the queries: through the id indices, as CSeqDB does
   (gi index first for numeric ids, then the string index or LMDB table) */
static void lookup(const BlastDb* db, Query* qs, int nq)
{
    DbIndex* ix = dbindex_open(db);
    if (!ix) {
        /* no index: only a database with ids in its headers can match */
        if (has_seqids(db)) lookup_scan(db, qs, nq);
        return;
    }
    int v5 = db->nvols && db->vols[0].version == 5;
    for (int i = 0; i < nq; i++) {
        if (qs[i].gi > 0) {
            int oid = dbindex_find_gi(ix, qs[i].gi);
            if (oid >= 0) {
                query_add(&qs[i], oid, -1);
                continue;
            }
        }
        int* oids = NULL;
        int n = 0;
        if (v5) {
            char* k = lmdb_key(qs[i].key_raw, db->is_prot);
            dbindex_find_string(ix, k, &oids, &n);
            free(k);
        } else {
            dbindex_find_string(ix, qs[i].key, &oids, &n);
        }
        for (int j = 0; j < n; j++) query_add(&qs[i], oids[j], -1);
        free(oids);
    }
    dbindex_close(ix);
}

/* ------------------------------------------------------------------ */
/* sequences                                                           */
/* ------------------------------------------------------------------ */

static char complement(char c)
{
    static const char from[] = "ACGTRYKMSWBDHVNacgtrykmswbdhvn-";
    static const char to[]   = "TGCAYRMKSWVHDBNtgcayrmkswvhdbn-";
    const char* p = strchr(from, c);
    return p && c ? to[p - from] : c;
}

/* whole sequence as letters (IUPACna / NCBIeaa) */
static char* get_letters(const BlastDb* db, int oid, int* len)
{
    char* s;
    if (db->is_prot) {
        const unsigned char* p;
        int n = blastdb_raw_sequence(db, oid, &p);
        s = xmalloc((size_t)n + 1);
        for (int i = 0; i < n; i++) s[i] = NCBISTDAA_TO_AMINOACID[p[i]];
        s[n] = 0;
        *len = n;
    } else {
        int n;
        unsigned char* na = blastdb_nucl_sequence(db, oid, 0, &n);
        s = xmalloc((size_t)n + 1);
        for (int i = 0; i < n; i++) s[i] = NCBI4NA_TO_IUPACNA[na[i]];
        s[n] = 0;
        free(na);
        *len = n;
    }
    return s;
}

static void revcomp(char* s, int n)
{
    for (int i = 0; i < n / 2; i++) {
        char t = s[i];
        s[i] = s[n - 1 - i];
        s[n - 1 - i] = t;
    }
    for (int i = 0; i < n; i++) s[i] = complement(s[i]);
}

/* CRC32 (zip polynomial), as CBlastSeqUtil::GetSeqHash computes it */
static uint32_t seq_hash(const char* s, int n)
{
    static uint32_t table[256];
    static int init = 0;
    if (!init) {
        for (uint32_t i = 0; i < 256; i++) {
            uint32_t c = i;
            for (int k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320u ^ (c >> 1) : c >> 1;
            table[i] = c;
        }
        init = 1;
    }
    uint32_t crc = 0xFFFFFFFFu;
    for (int i = 0; i < n; i++)
        if (s[i] != '\n') crc = table[(crc ^ (unsigned char)s[i]) & 0xFF] ^ (crc >> 8);
    return crc; /* CChecksum's value (~crc) xor 0xFFFFFFFF */
}

typedef struct {
    int has_range;
    long from, to;   /* 0-based, inclusive; to < 0: to the end */
    int minus;
} Loc;

/* ParseSequenceRangeOpenEnd: "from-to" or "from-" (1-based) */
static int parse_range(const char* s, Loc* loc)
{
    const char* dash = strchr(s, '-');
    if (!dash) return -1;
    char* e;
    errno = 0;
    long from = strtol(s, &e, 10);
    if (e != dash || errno || from < 1) return -1;
    long to = -1;
    if (dash[1]) {
        to = strtol(dash + 1, &e, 10);
        if (*e || errno || to < 1) return -1;
        if (to < from) return -1;
        to--;
    }
    loc->has_range = 1;
    loc->from = from - 1;
    loc->to = to;
    return 0;
}

/* the range actually extracted, clamped to the sequence; 0 if none */
static int effective_range(const Loc* loc, int len, long* from, long* to)
{
    if (!loc->has_range) return 0;
    long t = loc->to < 0 || loc->to >= len ? len - 1 : loc->to;
    if (loc->from > t) return 0; /* empty: NCBI then prints everything */
    *from = loc->from;
    *to = t;
    return 1;
}

/* ------------------------------------------------------------------ */
/* FASTA output (CBlastDB_FastaFormatter)                              */
/* ------------------------------------------------------------------ */

/* s_GetBioseqTitle over the given deflines */
static void bioseq_title(const Defline* dl, int n, Buf* out)
{
    for (int i = 0; i < n; i++) {
        const Defline* d = &dl[i];
        if (out->len) buf_putc(out, ' ');
        int wrote = 0;
        if (i > 0) {
            for (int k = 0; k < d->nids; k++) {
                buf_putc(out, k == 0 ? '>' : '|');
                seqid_fasta_string(&d->ids[k], out);
                wrote = 1;
            }
        }
        if (d->title) {
            if (wrote) buf_putc(out, ' ');
            put(out, d->title);
        }
    }
}

/* s_ConfigureDeflineTitle: rewrite " >ids rest" parts with bare ids */
static void configure_title(const char* title, int ctrl_a, int is_prot, Buf* out)
{
    const char* p = title;
    const char* sep = strstr(p, " >");
    if (!sep) {
        put(out, p);
        return;
    }
    buf_put(out, p, (size_t)(sep - p));
    p = sep + 2;
    for (;;) {
        sep = strstr(p, " >");
        size_t tl = sep ? (size_t)(sep - p) : strlen(p);
        char* token = xstrndup(p, tl);
        char* sp = strchr(token, ' ');
        char* idstr = sp ? xstrndup(token, (size_t)(sp - token)) : xstrdup(token);
        if (looks_like_fasta_id(idstr)) {
            SeqId* ids = NULL;
            int n = seqid_parse_fasta(idstr, is_prot, &ids);
            int best = seqid_best_index(ids, n);
            put(out, ctrl_a ? "\001" : " >");
            bare_id(&ids[best >= 0 ? best : 0], out);
            if (sp) put(out, sp);
            for (int i = 0; i < n; i++) seqid_free(&ids[i]);
            free(ids);
        } else {
            put(out, " >");
            put(out, token);
        }
        free(idstr);
        free(token);
        if (!sep) break;
        p = sep + 2;
    }
}

static void write_wrapped(FILE* f, const char* s, long n, int width)
{
    for (long i = 0; i < n; i += width) {
        long k = n - i < width ? n - i : width;
        fwrite(s + i, 1, (size_t)k, f);
        fputc('\n', f);
    }
}

/* target: print only the defline with this id (-target_only); returns -1
   if the sequence has no such defline */
static int write_fasta(FILE* f, const BlastDb* db, int oid, const char* target,
                       const Loc* loc, const Args* a)
{
    DeflineSet ds;
    if (blastdb_deflines(db, oid, &ds) || ds.n == 0) {
        if (ds.n == 0) defline_set_free(&ds);
        return 0;
    }
    int dl_index = -1;
    if (target) {
        dl_index = find_target_defline(&ds, target, db->is_prot);
        if (dl_index < 0) {
            defline_set_free(&ds);
            return -1;
        }
    }
    const Defline* dl = dl_index >= 0 ? &ds.lines[dl_index] : ds.lines;
    int ndl = dl_index >= 0 ? 1 : ds.n;
    if (dl[0].nids == 0) {
        defline_set_free(&ds);
        return 0;
    }
    int len;
    char* seq = get_letters(db, oid, &len);
    long from = 0, to = len - 1;
    int ranged = effective_range(loc, len, &from, &to);
    int minus = loc->minus && !db->is_prot;

    Buf line = {0}, title = {0};
    char range_txt[64] = "";
    if (ranged) {
        if (minus) snprintf(range_txt, sizeof range_txt, ":c%ld-%ld ", to + 1, from + 1);
        else snprintf(range_txt, sizeof range_txt, ":%ld-%ld ", from + 1, to + 1);
    }
    bioseq_title(dl, ndl, &title);
    buf_putc(&title, 0);
    const SeqId* first = &dl[0].ids[0];
    buf_putc(&line, '>');
    if (seqid_is_bl_ord_id(first)) {
        put(&line, range_txt);
        put(&line, (char*)title.data);
    } else if (first->type == SID_LOCAL) {
        seqid_label_content(first, 1, &line);
        put(&line, ranged ? range_txt : " ");
        put(&line, (char*)title.data);
    } else {
        int best = seqid_best_index(dl[0].ids, dl[0].nids);
        bare_id(&dl[0].ids[best], &line);
        put(&line, ranged ? range_txt : " ");
        configure_title((char*)title.data, a->ctrl_a, db->is_prot, &line);
    }
    buf_putc(&line, '\n');
    fwrite(line.data, 1, line.len, f);

    char* s = seq + from;
    long n = to - from + 1;
    if (minus) revcomp(s, (int)n);
    write_wrapped(f, s, n, a->line_length);

    free(seq);
    buf_free(&line);
    buf_free(&title);
    defline_set_free(&ds);
    return 0;
}

/* ------------------------------------------------------------------ */
/* -outfmt templates (CBlastDB_SeqFormatter)                           */
/* ------------------------------------------------------------------ */

typedef struct {
    char* lit;   /* literal text before the field */
    char type;   /* field letter, 0 for the trailing literal */
} FmtPart;

typedef struct {
    FmtPart* parts;
    int n;
    int need_seq, need_hash, need_defline;
} Template;

static void template_parse(const char* spec, Template* t)
{
    memset(t, 0, sizeof *t);
    Buf lit = {0};
    for (size_t i = 0; spec[i]; i++) {
        if (spec[i] == '%') {
            if (spec[i + 1] == '%') {
                buf_putc(&lit, '%');
                i++;
                continue;
            }
            char c = spec[++i];
            if (!c) die("Invalid format specification");
            switch (c) {
            case 's': t->need_seq = 1; break;
            case 'h': t->need_hash = 1; break;
            case 'l': case 'o': case 'm': break;
            case 'a': case 'i': case 'g': case 't': case 'T': case 'X': case 'P':
            case 'L': case 'B': case 'K': case 'S': case 'C': case 'N': case 'e': case 'n':
                t->need_defline = 1;
                break;
            case 'd': case 'b':
                die("format specification '%%%c' (ASN.1 output) is not supported", c);
            default:
                die("Unrecognized format specification: '%%%c'", c);
            }
            buf_putc(&lit, 0);
            t->parts = xrealloc(t->parts, (size_t)(t->n + 1) * sizeof *t->parts);
            t->parts[t->n].lit = xstrdup((char*)lit.data);
            t->parts[t->n].type = c;
            t->n++;
            lit.len = 0;
        } else {
            buf_putc(&lit, (unsigned char)spec[i]);
        }
    }
    if (t->n == 0) die("Invalid format specification");
    buf_putc(&lit, 0);
    t->parts = xrealloc(t->parts, (size_t)(t->n + 1) * sizeof *t->parts);
    t->parts[t->n].lit = xstrdup((char*)lit.data);
    t->parts[t->n].type = 0;
    buf_free(&lit);
}

static void template_free(Template* t)
{
    for (int i = 0; i <= t->n; i++) free(t->parts[i].lit);
    free(t->parts);
}

/* CBlastDeflineUtil::ExtractDataFromBlastDefline for one field */
static void defline_field(char type, const Defline* d, Buf* out)
{
    switch (type) {
    case 'g': {
        int gi = seqid_gi_index(d->ids, d->nids);
        if (gi >= 0) put_i64(out, d->ids[gi].num);
        else put(out, "N/A");
        break;
    }
    case 'a': case 'i': {
        int best = seqid_best_index(d->ids, d->nids);
        if (best < 0) break;
        if (type == 'i') seqid_fasta_string(&d->ids[best], out);
        else bare_id(&d->ids[best], out);
        break;
    }
    case 't':
        put(out, d->title ? d->title : "N/A");
        break;
    case 'T':
        put_i64(out, d->has_taxid ? d->taxid : 0);
        break;
    case 'X': /* leaf-node taxids are not stored by makeblastdb */
        put_i64(out, d->has_taxid ? d->taxid : 0);
        break;
    case 'L': case 'S': case 'B': case 'K': case 'C': case 'N': {
        /* CBlastDeflineUtil::ExtractDataFromBlastDefline: the defline's
           taxid (0 if none; the leaf-node set is that taxid too) */
        TaxNames nm;
        if (!taxdb_lookup(d->has_taxid ? d->taxid : 0, &nm, NULL)) {
            put(out, "N/A");
            break;
        }
        TaxStr v = type == 'L' || type == 'C' ? nm.common
                 : type == 'S' || type == 'N' ? nm.sci
                 : type == 'B' ? nm.blast : nm.kingdom;
        if ((type == 'B' || type == 'K') && !taxdb_valid_name(v)) put(out, "N/A");
        else buf_put(out, v.p, v.n);
        break;
    }
    case 'e':
        put_i64(out, d->membership_sum);
        break;
    case 'P':
        put_i64(out, d->pig);
        break;
    case 'n':
        if (!d->has_links) put(out, "N/A");
        for (int i = 0; i < d->nlinks; i++) {
            put_i64(out, d->links[i]);
            buf_putc(out, ';');
        }
        break;
    }
}

static int write_template(FILE* f, const Template* t, const BlastDb* db, int oid,
                          const char* target, const Loc* loc)
{
    int dl_index = -1;
    Buf seqbuf = {0}, hash = {0};
    if (t->need_seq || t->need_hash) {
        int len;
        char* s = get_letters(db, oid, &len);
        if (t->need_hash) {
            char tmp[32];
            uint32_t h = seq_hash(s, len);
            if (h) snprintf(tmp, sizeof tmp, "0X%X", h);
            else snprintf(tmp, sizeof tmp, "0");
            put(&hash, tmp);
        }
        if (t->need_seq) {
            long from = 0, to = len - 1;
            effective_range(loc, len, &from, &to);
            if (to >= from) {
                buf_put(&seqbuf, s + from, (size_t)(to - from + 1));
                if (loc->minus && !db->is_prot) revcomp((char*)seqbuf.data, (int)seqbuf.len);
            }
        }
        free(s);
    }
    DeflineSet ds = {0};
    int have_dl = 0;
    if (t->need_defline) {
        if (blastdb_deflines(db, oid, &ds) || ds.n == 0) {
            defline_set_free(&ds);
            buf_free(&seqbuf);
            buf_free(&hash);
            return 0;
        }
        have_dl = 1;
        if (target) {
            dl_index = find_target_defline(&ds, target, db->is_prot);
            if (dl_index < 0) {
                defline_set_free(&ds);
                buf_free(&seqbuf);
                buf_free(&hash);
                return -1;
            }
        }
    }
    int first = 0, last = 0;
    if (have_dl) {
        if (dl_index >= 0) first = last = dl_index;
        else last = ds.n - 1;
    }
    Buf line = {0};
    for (int di = first; di <= last; di++) {
        line.len = 0;
        for (int i = 0; i < t->n; i++) {
            put(&line, t->parts[i].lit);
            char c = t->parts[i].type;
            switch (c) {
            case 's': put_buf(&line, &seqbuf); break;
            case 'h': put_buf(&line, &hash); break;
            case 'l': put_i64(&line, blastdb_seq_length(db, oid)); break;
            case 'o': put_i64(&line, oid); break;
            case 'm': put(&line, "none"); break;
            default: defline_field(c, &ds.lines[di], &line); break;
            }
        }
        put(&line, t->parts[t->n].lit);
        buf_putc(&line, '\n');
        fwrite(line.data, 1, line.len, f);
    }
    buf_free(&line);
    if (have_dl) defline_set_free(&ds);
    buf_free(&seqbuf);
    buf_free(&hash);
    return 0;
}

/* ------------------------------------------------------------------ */
/* -info                                                               */
/* ------------------------------------------------------------------ */

/* SeqDB_CompareVolume: by file name, then by path */
static int cmp_vol_path(const void* a, const void* b)
{
    const char* x = *(const char* const*)a;
    const char* y = *(const char* const*)b;
    const char* fx = pf_last_dir_sep(x);
    const char* fy = pf_last_dir_sep(y);
    int c = strcmp(fx ? fx + 1 : x, fy ? fy + 1 : y);
    return c ? c : strcmp(x, y);
}

static void print_info(FILE* f, const BlastDb* db, int exact)
{
    const char* letters = db->is_prot ? "residues" : "bases";
    char n1[32], n2[32], n3[32];
    /* with alias filters that need it, the totals of SeqDB's scan */
    int scanned = db->alias_need_scan;
    with_commas((uint64_t)(scanned ? db->search_nseq : db->num_seqs), n1);
    uint64_t total = (uint64_t)(scanned ? db->search_len : db->seq_len);
    int64_t max_len = db->search_max_len;
    /* GetExactTotalLength: a scan of the included sequences when the alias
       filters need one (which sets the longest length as well) */
    if (exact && db->alias_need_scan) {
        total = 0;
        max_len = 0;
        for (int oid = 0; oid < db->num_oids; oid++) {
            if (!dbfilter_included(db, oid)) continue;
            int l = blastdb_seq_length(db, oid);
            total += (uint64_t)l;
            if (l > max_len) max_len = l;
        }
    }
    with_commas(total, n2);
    with_commas((uint64_t)max_len, n3);
    const char* date = blastdb_date(db);
    int v5 = db->nvols > 0 && db->vols[0].version == 5;
    fprintf(f, "Database: %s\n\t%s sequences; %s total %s\n\n", db->info_title, n1, n2, letters);
    fprintf(f, "Date: %s\tLongest sequence: %s %s\n\n", date, n3, letters);
    fprintf(f, "BLASTDB Version: %d\n", v5 ? 5 : 4);
    /* FindVolumePaths(recursive = false): the volumes the databases name,
       and the alias files they name, sorted as SeqDB_CompareVolume */
    fprintf(f, "\nVolumes:\n");
    const AliasNode* root = db->tree;
    StrList paths = {0};
    for (int i = 0; root && i < root->nvols; i++) strlist_add(&paths, xstrdup(root->vols[i]));
    for (int i = 0; root && i < root->nsubs; i++) {
        const AliasNode* s = root->subs[i];
        for (int k = 0; k < s->nvols; k++) strlist_add(&paths, xstrdup(s->vols[k]));
        for (int k = 0; k < s->nsubs; k++)
            if (s->subs[k]->path) strlist_add(&paths, xstrdup(s->subs[k]->path));
    }
    for (int i = 0; i < paths.n; i++) {
        char* abs = pf_absolute_path(paths.items[i]);
        free(paths.items[i]);
        paths.items[i] = abs;
    }
    qsort(paths.items, (size_t)paths.n, sizeof *paths.items, cmp_vol_path);
    for (int i = 0; i < paths.n; i++)
        if (!i || strcmp(paths.items[i], paths.items[i - 1])) fprintf(f, "\t%s\n", paths.items[i]);
    strlist_free(&paths);
}

/* ------------------------------------------------------------------ */
/* -taxids, -taxidlist                                                 */
/* ------------------------------------------------------------------ */

/* a failed NStr::StringToNumeric<TTaxId>, reported as its exception */
typedef struct {
    char* text;
    int line;
    const char* what;
    size_t pos;
} ConvertError;

static void convert_error(const ConvertError* e) CB_NORETURN;
static void convert_error(const ConvertError* e)
{
    /* NCBI BLAST+ exits with status 255 and an uncaught NStr exception dump
       here; cblast gives a plain message (README, "Known differences") */
    die("'%s' is not a valid taxid%s", e->text, e->line == 640 ? " (too large)" : "");
}

/* NStr::StringToNumeric<TTaxId>(fAllowLeadingSpaces | fAllowTrailingSpaces):
   0, or -1 with *e set */
static int taxid_number(const char* s, int64_t* out, ConvertError* e)
{
    size_t i = 0;
    while (isspace((unsigned char)s[i])) i++;
    int neg = 0;
    if (s[i] == '+' || s[i] == '-') neg = s[i++] == '-';
    size_t digits = i;
    int64_t v = 0;
    int big = 0;
    while (isdigit((unsigned char)s[i])) {
        if (v > (INT64_MAX - 9) / 10) big = 1;
        else v = v * 10 + (s[i] - '0');
        i++;
    }
    *e = (ConvertError){NULL, 0, NULL, 0};
    if (i == digits) *e = (ConvertError){xstrdup(s), 861, "Int8", digits};
    else {
        while (isspace((unsigned char)s[i])) i++;
        if (s[i]) *e = (ConvertError){xstrdup(s), 870, "Int8", i};
        else if (big || (neg ? -v : v) > INT32_MAX || (neg ? -v : v) < INT32_MIN)
            *e = (ConvertError){xstrdup(s), 640, "int", 0};
    }
    if (e->text) return -1;
    *out = neg ? -v : v;
    return 0;
}

static int cmp_taxid(const void* a, const void* b)
{
    int64_t x = *(const int64_t*)a, y = *(const int64_t*)b;
    return x < y ? -1 : x > y;
}

/* x_InitBlastDB_TaxIdList: the taxids (sorted, unique, as a std::set), with
   their descendants unless -no_taxid_expansion */
static void read_taxids(const Args* a, IdList* l)
{
    memset(l, 0, sizeof *l);
    StrList ids = {0};
    if (a->taxids) {
        /* NStr::Split: an empty string gives no tokens, an empty token is kept */
        if (*a->taxids)
            for (const char* p = a->taxids;;) {
                const char* c = strchr(p, ',');
                size_t n = c ? (size_t)(c - p) : strlen(p);
                strlist_add(&ids, xstrndup(p, n));
                if (!c) break;
                p = c + 1;
            }
    } else {
        FILE* f = fopen(a->taxidlist, "rb");
        if (!f) die("cannot read '%s'", a->taxidlist);
        char* line = NULL;
        size_t cap = 0;
        long n;
        while ((n = pf_getline(&line, &cap, f)) >= 0) {
            while (n && (line[n - 1] == '\n' || line[n - 1] == '\r')) line[--n] = 0;
            if (n) strlist_add(&ids, xstrdup(line));
        }
        free(line);
        fclose(f);
    }
    /* the ids up to the first that does not convert (whose exception
       follows the taxonomy database's warning) */
    ConvertError err = {NULL, 0, NULL, 0};
    for (int i = 0; i < ids.n; i++) {
        int64_t t;
        if (taxid_number(ids.items[i], &t, &err)) break;
        l->taxids = xrealloc(l->taxids, (size_t)(l->ntaxids + 1) * sizeof *l->taxids);
        l->taxids[l->ntaxids++] = t;
    }
    strlist_free(&ids);
    if (!a->no_taxid_expansion && idlist_expand_taxids(l))
        fputs("The -taxids command line option requires additional data files. Please see the "
              "section 'Taxonomic filtering for BLAST databases' in "
              "https://www.ncbi.nlm.nih.gov/books/NBK569839/ for details.\n",
              stderr);
    if (err.text) convert_error(&err);
    if (l->ntaxids) qsort(l->taxids, (size_t)l->ntaxids, sizeof *l->taxids, cmp_taxid);
    int k = 0;
    for (int i = 0; i < l->ntaxids; i++)
        if (!k || l->taxids[k - 1] != l->taxids[i]) l->taxids[k++] = l->taxids[i];
    l->ntaxids = k;
}

/* ------------------------------------------------------------------ */
/* -tax_info                                                           */
/* ------------------------------------------------------------------ */

enum { TF_TAXID, TF_SCI, TF_COMMON, TF_KINGDOM, TF_BLAST, TF_NSEQS };

/* CPrintTaxFields: the fields, and a separate list of texts; field i is
   printed after text i, and the last text ends the line. %f pushes its
   leading text twice, so texts after it shift by one, as in NCBI. A '%'
   ending the format adds the string's terminating NUL. */
typedef struct {
    int* fields;
    int nfields;
    Buf* seps;
    int nseps;
    int need_names, need_nseqs;
} TaxFormat;

static void taxfmt_field(TaxFormat* t, int field)
{
    t->fields = xrealloc(t->fields, (size_t)(t->nfields + 1) * sizeof *t->fields);
    t->fields[t->nfields++] = field;
}

static void taxfmt_sep(TaxFormat* t, const Buf* sep)
{
    t->seps = xrealloc(t->seps, (size_t)(t->nseps + 1) * sizeof *t->seps);
    Buf* b = &t->seps[t->nseps++];
    memset(b, 0, sizeof *b);
    if (sep->len) buf_put(b, sep->data, sep->len);
}

static void taxfmt_parse(const char* fmt, TaxFormat* t)
{
    memset(t, 0, sizeof *t);
    Buf sp = {0};
    size_t n = strlen(fmt);
    for (size_t i = 0; i < n; i++) {
        if (fmt[i] != '%') {
            buf_put(&sp, fmt + i, 1);
            continue;
        }
        if (fmt[i + 1] == '%') {
            buf_put(&sp, "%", 1);
            continue;
        }
        i++;
        switch (fmt[i]) {
        case 'f': {
            t->need_names = 1;
            taxfmt_sep(t, &sp);
            Buf tab = {0};
            buf_put(&tab, "\t", 1);
            static const int kAll[] = {TF_TAXID, TF_SCI, TF_COMMON, TF_KINGDOM, TF_BLAST};
            for (int k = 0; k < 5; k++) {
                taxfmt_field(t, kAll[k]);
                taxfmt_sep(t, &tab);
            }
            buf_free(&tab);
            break;
        }
        case 'T': taxfmt_field(t, TF_TAXID); break;
        case 'S': t->need_names = 1; taxfmt_field(t, TF_SCI); break;
        case 'L': t->need_names = 1; taxfmt_field(t, TF_COMMON); break;
        case 'K': t->need_names = 1; taxfmt_field(t, TF_KINGDOM); break;
        case 'B': t->need_names = 1; taxfmt_field(t, TF_BLAST); break;
        case 'n': t->need_nseqs = 1; taxfmt_field(t, TF_NSEQS); break;
        default:
            /* fmt[i] is the NUL when '%' ends the format */
            buf_put(&sp, fmt + i - 1, 2);
            if (!fmt[i]) i--;
            continue;
        }
        taxfmt_sep(t, &sp);
        sp.len = 0;
    }
    taxfmt_sep(t, &sp);
    buf_free(&sp);
    if (!t->nfields) {
        fprintf(stderr, "BLAST query/options error: Invalid format options for tax_info.\n"
                        "Please refer to the BLAST+ user manual.\n");
        exit(1);
    }
}

static void taxfmt_free(TaxFormat* t)
{
    for (int i = 0; i < t->nseps; i++) buf_free(&t->seps[i]);
    free(t->seps);
    free(t->fields);
}

static void put_taxstr(FILE* out, TaxStr s) { fwrite(s.p, 1, s.n, out); }

/* x_PrintBlastDatabaseTaxInformation */
static void print_tax_info(FILE* out, const BlastDb* db, const char* fmt)
{
    TaxFormat tf;
    taxfmt_parse(fmt, &tf);
    int64_t* taxids;
    int* counts;
    int n;
    if (dbfilter_db_taxids(db, &taxids, &counts, &n)) {
        fprintf(stderr, "BLAST Database error: Taxonomy list is not supported in v4 BLAST db\n");
        exit(2);
    }
    fprintf(out, "# of Tax IDs in Database: %d\n", n);
    for (int i = 0; i < n; i++) {
        /* GetTaxNames: N/A when the taxid is not in taxdb; empty names
           when it is indexed but its record is incomplete */
        TaxNames nm;
        memset(&nm, 0, sizeof nm);
        int in_index = 0, na = 0;
        if (tf.need_names && !taxdb_lookup(taxids[i], &nm, &in_index)) {
            memset(&nm, 0, sizeof nm);
            na = !in_index;
        }
        for (int f = 0; f < tf.nfields; f++) {
            fwrite(tf.seps[f].data ? (const char*)tf.seps[f].data : "", 1, tf.seps[f].len, out);
            int field = tf.fields[f];
            if (field == TF_TAXID) fprintf(out, "%lld", (long long)taxids[i]);
            else if (field == TF_NSEQS) fprintf(out, "%d", tf.need_nseqs ? counts[i] : 0);
            else if (na) fputs("N/A", out);
            else if (field == TF_SCI) put_taxstr(out, nm.sci);
            else if (field == TF_COMMON) put_taxstr(out, nm.common);
            else if (field == TF_KINGDOM) put_taxstr(out, nm.kingdom);
            else put_taxstr(out, nm.blast);
        }
        const Buf* last = &tf.seps[tf.nseps - 1];
        fwrite(last->data ? (const char*)last->data : "", 1, last->len, out);
        fputc('\n', out);
    }
    free(taxids);
    free(counts);
    taxfmt_free(&tf);
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */

static void target_error(int fasta, const char* target)
{
    if (fasta)
        fprintf(stderr, "Error: [blastdbcmd] Error: oid headers do not contain target gi/seq_id.\n");
    else
        fprintf(stderr, "Error: [blastdbcmd] Failed to find target id %s\n", target ? target : "");
}

typedef struct {
    Query q;
    Loc loc;
    int skip; /* bad line */
} BatchItem;

int blastdbcmd_main(int argc, char** argv)
{
    Args a;
    parse_args(argc, argv, &a);

    int is_prot;
    if (!strcmp(a.dbtype, "prot")) is_prot = 1;
    else if (!strcmp(a.dbtype, "nucl")) is_prot = 0;
    else if (blastdb_exists(a.db, 1)) is_prot = 1;
    else if (blastdb_exists(a.db, 0)) is_prot = 0;
    else die("BLAST Database error: No alias or index file found for protein "
             "or nucleotide database [%s] in search path", a.db);
    BlastDb db;
    int* tax_oids = NULL; /* -taxids: the sequences to print */
    int ntax_oids = 0;
    /* -taxids/-taxidlist read before the database opens; with -target_only
       the database is opened with them as a taxid list */
    IdList tax;
    memset(&tax, 0, sizeof tax);
    int by_tax = a.taxids || a.taxidlist;
    if (by_tax) read_taxids(&a, &tax);
    blastdb_open(&db, a.db, is_prot);
    DbListOpts lists;
    memset(&lists, 0, sizeof lists);
    Buf taxtext = {0};
    if (by_tax && a.target_only) {
        for (int i = 0; i < tax.ntaxids; i++) {
            char t[32];
            snprintf(t, sizeof t, "%s%lld", i ? "," : "", (long long)tax.taxids[i]);
            put(&taxtext, t);
        }
        buf_putc(&taxtext, 0);
        lists.taxids = (const char*)taxtext.data;
        lists.no_taxid_expansion = 1;
    }
    dbfilter_apply(&db, &lists, "blastdbcmd"); /* alias-file filters, -target_only list */
    buf_free(&taxtext);

    FILE* out = stdout;
    if (a.out && strcmp(a.out, "-")) {
        out = fopen(a.out, "wb");
        if (!out) die("cannot create '%s'", a.out);
    }

    if (by_tax) {
        /* x_ProcessTaxIdList */
        int* oids = NULL;
        int noids = 0;
        int rc = dbfilter_taxid_oids(&db, tax.taxids, tax.ntaxids, &oids, &noids);
        idlist_free(&tax);
        if (rc == -1)
            fprintf(stderr, "Error: [blastdbcmd] Taxonomy list is not supported in v4 BLAST db\n");
        else if (rc == 0 && noids == 0)
            fprintf(stderr, "Error: [blastdbcmd] No seq found in db for taxonomy list\n");
        if (rc || noids == 0) {
            free(oids);
            if (out != stdout) fclose(out);
            blastdb_close(&db);
            return 1;
        }
        tax_oids = oids;
        ntax_oids = noids;
    }
    if (a.tax_info) {
        print_tax_info(out, &db, a.outfmt ? a.outfmt : "%f");
        if (out != stdout) fclose(out);
        blastdb_close(&db);
        return 0;
    }
    if (a.info) {
        print_info(out, &db, a.exact_length);
        if (out != stdout) fclose(out);
        blastdb_close(&db);
        return 0;
    }

    int v5 = db.nvols && db.vols[0].version == 5;
    int fasta = !a.outfmt || strstr(a.outfmt, "%f");
    Template tmpl;
    if (!fasta) template_parse(a.outfmt, &tmpl);

    Loc base_loc = {0, 0, -1, 0};
    if (a.range && parse_range(a.range, &base_loc))
        die("invalid range '%s' (expected FROM-TO or FROM-, 1-based)", a.range);
    if (a.strand && !strcmp(a.strand, "minus")) base_loc.minus = 1;

    int status = 0;
    /* owned by the -entry / -entry_batch paths, freed at the end */
    StrList ids = {0};
    Query* qs = NULL;
    int nq = 0;
    BatchItem* items = NULL;
    char* text = NULL;
    /* a target id missing from the sequence's deflines ends the run, as the
       exception does in NCBI blastdbcmd */
#define EMIT(oid, tgt, loc) do { \
        int rc_ = fasta ? write_fasta(out, &db, (oid), (tgt), (loc), &a) \
                        : write_template(out, &tmpl, &db, (oid), (tgt), (loc)); \
        if (rc_ < 0) { \
            target_error(fasta, (tgt)); \
            status = 1; \
            goto finish; \
        } } while (0)

    if (tax_oids) {
        for (int i = 0; i < ntax_oids; i++) EMIT(tax_oids[i], NULL, &base_loc);
    } else if (a.entry && !strcmp(a.entry, "all")) {
        /* DumpAll: the first CheckOrFindOID sets the OID list up unless
           the constructor's totals scan did */
        unsigned char* walk = dbfilter_walk(&db, !db.alias_need_scan);
        for (int oid = 0; oid < db.num_oids; oid++)
            if (walk ? walk[oid] : dbfilter_included(&db, oid)) EMIT(oid, NULL, &base_loc);
        free(walk);
    } else if (a.entry) {
        /* comma-separated ids; every OID with the id is printed */
        const char* p = a.entry;
        for (;;) {
            const char* c = strchr(p, ',');
            size_t n = c ? (size_t)(c - p) : strlen(p);
            strlist_add(&ids, xstrndup(p, n));
            if (!c) break;
            p = c + 1;
        }
        qs = xcalloc((size_t)ids.n, sizeof *qs);
        nq = ids.n;
        for (int i = 0; i < ids.n; i++) query_init(&qs[i], ids.items[i], is_prot, v5);
        lookup(&db, qs, ids.n);
        int missing = 0;
        for (int i = 0; i < ids.n; i++) {
            if (!qs[i].noids) {
                fprintf(stderr, "Error: [blastdbcmd] Entry not found: %s\n", qs[i].text);
                missing++;
                continue;
            }
            for (int j = 0; j < qs[i].noids; j++)
                EMIT(qs[i].oids[j], a.target_only ? qs[i].text : NULL, &base_loc);
        }
        if (missing == ids.n) {
            fprintf(stderr, "Error: [blastdbcmd] Entry or entries not found in BLAST database\n");
        }
        if (missing) status = 1;
    } else {
        /* batch file: "id [from-to] [minus]" per line */
        size_t flen;
        text = read_file(a.entry_batch, &flen);
        if (!text) die("cannot read '%s'", a.entry_batch);
        int n = 0;
        char* save = NULL;
        for (char* line = strtok_r(text, "\r\n", &save); line; line = strtok_r(NULL, "\r\n", &save)) {
            char* tok_save = NULL;
            char* id = strtok_r(line, " \t", &tok_save);
            if (!id) continue;
            items = xrealloc(items, (size_t)(n + 1) * sizeof *items);
            BatchItem* it = &items[n++];
            memset(it, 0, sizeof *it);
            it->loc.to = -1;
            query_init(&it->q, id, is_prot, v5);
            for (char* spec = strtok_r(NULL, " \t", &tok_save); spec;
                 spec = strtok_r(NULL, " \t", &tok_save)) {
                if (strchr(spec, '-')) {
                    Loc l = it->loc;
                    if (parse_range(spec, &l) == 0) it->loc = l; /* NCBI ignores bad ranges */
                } else if (!is_prot && !strcasecmp(spec, "minus")) {
                    it->loc.minus = 1;
                } else if (all_digits(spec)) {
                    /* a mask algorithm id: cblast databases have none */
                    fprintf(stderr, "Error: [blastdbcmd] Invalid filtering algorithm ID: %s\n", spec);
                    it->skip = 1;
                }
                /* anything else is ignored, as by NCBI blastdbcmd */
            }
        }
        qs = xcalloc((size_t)(n ? n : 1), sizeof *qs);
        nq = n;
        for (int i = 0; i < n; i++) qs[i] = items[i].q; /* qs owns the queries */
        lookup(&db, qs, n);
        for (int i = 0; i < n; i++) {
            if (items[i].skip || !qs[i].noids) {
                if (!qs[i].noids && a.get_dups)
                    fprintf(stderr, "Error: [blastdbcmd] Entry not found: %s\n", qs[i].text);
                fprintf(stderr, "Error: [blastdbcmd] Skipped %s\n", qs[i].text);
                status = 1;
                continue;
            }
            if (a.get_dups) {
                for (int j = 0; j < qs[i].noids; j++) EMIT(qs[i].oids[j], NULL, &items[i].loc);
            } else {
                EMIT(qs[i].oids[0], a.target_only ? qs[i].text : NULL, &items[i].loc);
            }
        }
    }
finish:
#undef EMIT
    for (int i = 0; i < nq; i++) query_free(&qs[i]);
    free(qs);
    free(items);
    free(text);
    strlist_free(&ids);
    free(tax_oids);
    if (!fasta) template_free(&tmpl);
    if (fflush(out) != 0 || (out != stdout && fclose(out) != 0)) die("error writing output");
    blastdb_close(&db);
    return status;
}

/* ------------------------------------------------------------------ */
/* id keys for the search's id lists (idkey.h)                         */
/* ------------------------------------------------------------------ */

char* idkey_simplify(const char* text, int is_prot)
{
    Query q;
    query_init(&q, text, is_prot, 0);
    char* k = xstrdup(q.key);
    query_free(&q);
    return k;
}

char* idkey_taxmap_id(const SeqId* id)
{
    Buf b = {0};
    if (id->type == SID_GENERAL) { /* fLabel_GeneralDbIsContent: the tag */
        if (id->is_num) {
            char t[32];
            snprintf(t, sizeof t, "%lld", (long long)id->num);
            buf_put(&b, t, strlen(t));
        } else if (id->str) {
            buf_put(&b, id->str, strlen(id->str));
        }
    } else {
        seqid_label_content(id, 0, &b);
        if (is_textseq_type(id->type) && id->acc)
            for (size_t i = 0; i < b.len; i++) b.data[i] = (unsigned char)toupper(b.data[i]);
    }
    buf_putc(&b, 0);
    return (char*)b.data;
}

char* idkey_taxmap(const char* text, int is_prot, int* bad)
{
    *bad = 0;
    if (all_digits(text)) { /* a gi */
        errno = 0;
        char* end;
        unsigned long long g = strtoull(text, &end, 10);
        if (errno || g > 0x7FFFFFFFFFFFFFFFull) {
            *bad = 1;
            return NULL;
        }
        if (g == 0) return NULL;
        char t[32];
        snprintf(t, sizeof t, "%llu", g);
        return xstrdup(t);
    }
    if (strchr(text, '|')) {
        if (!looks_like_fasta_id(text)) return NULL;
        SeqId* ids = NULL;
        int n = seqid_parse_fasta(text, is_prot, &ids);
        char* r = n > 0 ? idkey_taxmap_id(&ids[0]) : NULL;
        for (int i = 0; i < n; i++) seqid_free(&ids[i]);
        free(ids);
        if (r && !*r) {
            free(r);
            r = NULL;
        }
        return r;
    }
    if (is_accession(text)) {
        const char* dot = strchr(text, '.');
        char* r = dot ? xstrndup(text, (size_t)(dot - text)) : xstrdup(text);
        for (char* p = r; *p; p++) *p = (char)toupper((unsigned char)*p);
        return r;
    }
    return xstrdup(text); /* "lcl|" + text */
}

char* idkey_v5(const char* text, int is_prot)
{
    /* parsed without fParse_RawGI: a number is a local id, not a gi */
    if (all_digits(text)) return xstrdup(text);
    if (!looks_like_fasta_id(text)) return xstrdup(text);
    SeqId* ids = NULL;
    int n = seqid_parse_fasta(text, is_prot, &ids);
    char* r = NULL;
    if (n > 0 && ids[0].type != SID_GI) {
        if (ids[0].type == SID_PIR || ids[0].type == SID_PRF) {
            Buf b = {0};
            seqid_fasta_string(&ids[0], &b);
            buf_putc(&b, 0);
            r = (char*)b.data;
        } else {
            r = lmdb_key(text, is_prot);
        }
    }
    for (int i = 0; i < n; i++) seqid_free(&ids[i]);
    free(ids);
    return r;
}
