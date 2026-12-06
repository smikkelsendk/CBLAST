/* cblast: identifier lists (see idlist.h) */
#include "idlist.h"

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#include "blastdb.h"
#include "platform.h"
#include "sqlite_read.h"
#include "util.h"

void idlist_free(IdList* l)
{
    free(l->gis);
    for (int i = 0; i < l->nsis; i++) free(l->sis[i]);
    free(l->sis);
    free(l->taxids);
    memset(l, 0, sizeof *l);
}

static char* msg(const char* fmt, ...) CB_PRINTF(1, 2);
static char* msg(const char* fmt, ...)
{
    char buf[1024];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    return xstrdup(buf);
}

static uint32_t be32(const unsigned char* p)
{
    return (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3];
}

static int map_list(const char* path, PfMap* m, char** err)
{
    if (pf_map(path, m) != 0) {
        *err = msg("NCBI C++ Exception: CMemoryFile: cannot map file '%s'", path);
        return -1;
    }
    return 0;
}

/* s_SeqDB_IsBinaryNumericList: 1 binary, 0 text, -1 error */
static int is_binary_list(const unsigned char* p, size_t n, char** err)
{
    if (n == 0) {
        *err = msg("Specified file is empty.");
        return -1;
    }
    if (isdigit(p[0]) || p[0] == '#') return 0;
    if (n >= 8 && p[0] == 0xFF) return 1;
    *err = msg("Specified file is not a valid GI/TI list.");
    return -1;
}

/* the text form: digits; blank, \n and \r end a number (0 is skipped);
   anything else is an error. A number not followed by a separator (at the
   end of the file) is dropped, as by NCBI. */
static int read_text_numbers(const unsigned char* p, size_t n, const char* type, int is_signed,
                             int64_t** out, int* nout, char** err)
{
    uint64_t elem = 0;
    for (size_t i = 0; i < n; i++) {
        unsigned char c = p[i];
        if (c >= '0' && c <= '9') {
            elem = elem * 10 + (uint64_t)(c - '0');
            elem &= 0xFFFFFFFFu; /* Uint4 / Int4 arithmetic */
            continue;
        }
        if (c == ' ' || c == '\n' || c == '\r') {
            if (elem) {
                *out = xrealloc(*out, (size_t)(*nout + 1) * sizeof **out);
                (*out)[(*nout)++] = is_signed ? (int64_t)(int32_t)(uint32_t)elem : (int64_t)elem;
            }
            elem = 0;
            continue;
        }
        *err = msg("Invalid byte in text%s list [%u].", type, (unsigned)c);
        return -1;
    }
    return 0;
}

int idlist_read_gis(const char* path, IdList* l, char** err)
{
    PfMap m;
    if (map_list(path, &m, err)) return -1;
    int rc = -1;
    int bin = is_binary_list(m.data, m.len, err);
    if (bin == 1) {
        size_t nwords = m.len / 4;
        if (nwords < 2 || be32(m.data) != 0xFFFFFFFFu || be32(m.data + 4) != nwords - 2) {
            *err = msg("Specified file is not a valid binary GI file.");
        } else {
            l->gis = xmalloc((nwords - 2 + 1) * sizeof *l->gis);
            for (size_t i = 2; i < nwords; i++) l->gis[l->ngis++] = be32(m.data + 4 * i);
            rc = 0;
        }
    } else if (bin == 0) {
        rc = read_text_numbers(m.data, m.len, "GI", 0, &l->gis, &l->ngis, err);
    }
    pf_unmap(&m);
    return rc;
}

static int cmp_i64(const void* a, const void* b)
{
    int64_t x = *(const int64_t*)a, y = *(const int64_t*)b;
    return (x > y) - (x < y);
}

static void sort_unique(int64_t* v, int* n)
{
    if (*n < 2) return;
    qsort(v, (size_t)*n, sizeof *v, cmp_i64);
    int u = 1;
    for (int i = 1; i < *n; i++)
        if (v[i] != v[u - 1]) v[u++] = v[i];
    *n = u;
}

int idlist_read_taxid_file(const char* path, IdList* l, char** err)
{
    PfMap m;
    if (map_list(path, &m, err)) return -1;
    int rc = -1;
    int bin = is_binary_list(m.data, m.len, err);
    if (bin == 1) {
        size_t nwords = m.len / 4;
        if (nwords < 2 || be32(m.data) != 0xFFFFFFFFu || be32(m.data + 4) != nwords - 2) {
            *err = msg("Specified file is not a valid binary Tax Id List file.");
        } else {
            l->taxids = xmalloc((nwords - 2 + 1) * sizeof *l->taxids);
            for (size_t i = 2; i < nwords; i++)
                l->taxids[l->ntaxids++] = (int32_t)be32(m.data + 4 * i);
            rc = 0;
        }
    } else if (bin == 0) {
        rc = read_text_numbers(m.data, m.len, "TAXID", 1, &l->taxids, &l->ntaxids, err);
    }
    pf_unmap(&m);
    if (!rc) sort_unique(l->taxids, &l->ntaxids);
    return rc;
}

static void add_si(IdList* l, const char* p, size_t n)
{
    if (!(l->nsis & (l->nsis - 1)) || !l->nsis)
        l->sis = xrealloc(l->sis, (size_t)(l->nsis ? 2 * l->nsis : 16) * sizeof *l->sis);
    l->sis[l->nsis++] = xstrndup(p, n);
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

/* CSeqidlistRead: 0, file size, number of ids, title, date, database info,
   then (length byte or 0xFF + 4-byte length, id) per id; little-endian */
static int read_binary_sis(const unsigned char* p, size_t n, IdList* l, char** err)
{
    const unsigned char* end = p + n;
    const unsigned char* c = p + 1;
#define NEED(k) do { if ((size_t)(end - c) < (size_t)(k)) goto bad; } while (0)
    NEED(8);
    if (le64(c) != n) {
        *err = msg("Invalid seqidlist file");
        return -1;
    }
    c += 8;
    NEED(8);
    uint64_t num = le64(c);
    c += 8;
    NEED(4);
    uint32_t tl = le32(c);
    c += 4;
    NEED(tl);
    c += tl;
    NEED(1);
    unsigned dl = *c++;
    NEED(dl);
    c += dl;
    NEED(8);
    uint64_t vol_len = le64(c);
    c += 8;
    if (vol_len) {
        NEED(1);
        unsigned cl = *c++;
        NEED(cl);
        c += cl;
        NEED(4);
        uint32_t vl = le32(c);
        c += 4;
        NEED(vl);
        c += vl;
    }
    uint64_t i = 0;
    for (; c < end && i < num; i++) {
        uint32_t len = *c++;
        if (len == 0xFF) {
            NEED(4);
            len = le32(c);
            c += 4;
        }
        NEED(len);
        add_si(l, (const char*)c, len);
        c += len;
    }
    if (i != num) {
        *err = msg("Invalid total num of ids in seqidlist file");
        return -1;
    }
    l->si_binary = 1;
    return 0;
bad:
    *err = msg("Invalid seqidlist file");
    return -1;
#undef NEED
}

/* SeqDB_ReadMemorySiList */
static void read_text_sis(const unsigned char* p, size_t n, IdList* l)
{
    const unsigned char* end = p + n;
    while (p < end) {
        while (p < end && (*p == '>' || *p == ' ' || *p == '\t' || *p == '\n' || *p == '\r')) p++;
        if (p < end && *p == '#') {
            while (p < end && *p != '\n') p++;
            continue;
        }
        const unsigned char* head = p;
        while (p < end && *p != ' ' && *p != '\t' && *p != '\n' && *p != '\r') p++;
        if (p > head) add_si(l, (const char*)head, (size_t)(p - head));
    }
}

int idlist_read_sis(const char* path, int text_only, IdList* l, char** err)
{
    PfMap m;
    if (pf_map(path, &m) != 0 || m.len == 0) {
        if (m.len == 0) pf_unmap(&m);
        *err = msg("Failed to map seqidlist file ");
        return -1;
    }
    int rc = 0;
    if (!text_only && m.data[0] == 0) rc = read_binary_sis(m.data, m.len, l, err);
    else read_text_sis(m.data, m.len, l);
    pf_unmap(&m);
    return rc;
}

/* ------------------------------------------------------------------ */
/* -taxids / -taxidlist                                                */
/* ------------------------------------------------------------------ */

typedef struct {
    int64_t* parent; /* parallel arrays sorted by parent */
    int64_t* child;
    size_t n, cap;
} Edges;

static void edge_row(int64_t taxid, int64_t parent, void* arg)
{
    Edges* e = arg;
    if (e->n == e->cap) {
        e->cap = e->cap ? 2 * e->cap : 4096;
        e->parent = xrealloc(e->parent, e->cap * sizeof *e->parent);
        e->child = xrealloc(e->child, e->cap * sizeof *e->child);
    }
    e->parent[e->n] = parent;
    e->child[e->n] = taxid;
    e->n++;
}

static const Edges* g_sort_edges;
static int cmp_edge(const void* a, const void* b)
{
    size_t x = *(const size_t*)a, y = *(const size_t*)b;
    int64_t px = g_sort_edges->parent[x], py = g_sort_edges->parent[y];
    if (px != py) return px < py ? -1 : 1;
    return (x > y) - (x < y);
}

/* the TaxidInfo table of taxonomy4blast.sqlite3 as (parent, child) pairs
   sorted by parent; -1 if the database is not usable (CTaxonomy4BlastSQLite
   checks for the table and the index TaxidInfoCompositeIdx_parent) */
static int load_tree(Edges* e)
{
    memset(e, 0, sizeof *e);
    char* path = blastdb_resolve_file("taxonomy4blast.sqlite3");
    if (!path) return -1;
    SqliteDb* db = sqlite_open(path);
    free(path);
    if (!db) return -1;
    int rc = -1;
    if (sqlite_has(db, "table", "TaxidInfo") && sqlite_has(db, "index", "TaxidInfoCompositeIdx_parent") &&
        sqlite_scan_pair(db, "TaxidInfo", "taxid", "parent", edge_row, e) == 0)
        rc = 0;
    sqlite_close(db);
    if (rc) return -1;
    size_t* idx = xmalloc((e->n + 1) * sizeof *idx);
    for (size_t i = 0; i < e->n; i++) idx[i] = i;
    g_sort_edges = e;
    qsort(idx, e->n, sizeof *idx, cmp_edge);
    int64_t* p = xmalloc((e->n + 1) * sizeof *p);
    int64_t* c = xmalloc((e->n + 1) * sizeof *c);
    for (size_t i = 0; i < e->n; i++) {
        p[i] = e->parent[idx[i]];
        c[i] = e->child[idx[i]];
    }
    free(idx);
    free(e->parent);
    free(e->child);
    e->parent = p;
    e->child = c;
    return 0;
}

/* GetLeafNodeTaxids: the descendants of taxid (WITH RECURSIVE over parent) */
static void add_descendants(const Edges* e, int64_t taxid, IdList* l)
{
    if (taxid <= 0) return;
    int64_t* stack = xmalloc(sizeof *stack);
    size_t ns = 1, cap = 1;
    stack[0] = taxid;
    size_t guard = e->n + 1; /* the query never ends on a cycle; stop instead */
    while (ns && guard) {
        int64_t t = stack[--ns];
        size_t lo = 0, hi = e->n;
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if (e->parent[mid] < t) lo = mid + 1;
            else hi = mid;
        }
        for (; lo < e->n && e->parent[lo] == t && guard; lo++, guard--) {
            int64_t ch = e->child[lo];
            if (ch != taxid) {
                l->taxids = xrealloc(l->taxids, (size_t)(l->ntaxids + 1) * sizeof *l->taxids);
                l->taxids[l->ntaxids++] = ch;
            }
            if (ns == cap) {
                cap *= 2;
                stack = xrealloc(stack, cap * sizeof *stack);
            }
            stack[ns++] = ch;
        }
    }
    free(stack);
}

int idlist_expand_taxids(IdList* l)
{
    Edges tree;
    if (load_tree(&tree)) return -1;
    int n = l->ntaxids;
    for (int i = 0; i < n; i++) add_descendants(&tree, l->taxids[i], l);
    free(tree.parent);
    free(tree.child);
    sort_unique(l->taxids, &l->ntaxids);
    return 0;
}

/* NStr::StringToNumeric<TTaxId> with leading and trailing spaces allowed */
static int parse_taxid(const char* s, size_t n, int64_t* v)
{
    char* t = xstrndup(s, n);
    char* p = t;
    while (isspace((unsigned char)*p)) p++;
    size_t m = strlen(p);
    while (m && isspace((unsigned char)p[m - 1])) p[--m] = 0;
    int ok = 0;
    if (*p && (isdigit((unsigned char)*p) || ((*p == '-' || *p == '+') && isdigit((unsigned char)p[1])))) {
        char* end;
        errno = 0;
        long long x = strtoll(p, &end, 10);
        if (!*end && !errno && x >= INT32_MIN && x <= INT32_MAX) {
            *v = x;
            ok = 1;
        }
    }
    free(t);
    return ok;
}

static int is_blank(const char* s, size_t n)
{
    for (size_t i = 0; i < n; i++)
        if (!isspace((unsigned char)s[i])) return 0;
    return 1;
}

int idlist_user_taxids(const char* text, int is_file, int expand, IdList* l, char** err,
                       const char* program)
{
    (void)program;
    /* the ids: lines of the file, or the comma-separated tokens */
    StrList ids = {0};
    if (is_file) {
        char* path = blastdb_resolve_file(text);
        if (!path) {
            *err = msg("File is not acessible: %s", text);
            return -1;
        }
        FILE* f = fopen(path, "rb");
        free(path);
        if (!f) {
            *err = msg("File is not acessible: %s", text);
            return -1;
        }
        char* line = NULL;
        size_t cap = 0;
        long n;
        while ((n = pf_getline(&line, &cap, f)) >= 0) {
            while (n && (line[n - 1] == '\n' || line[n - 1] == '\r')) line[--n] = 0;
            strlist_add(&ids, xstrdup(line));
        }
        free(line);
        fclose(f);
    } else {
        for (const char* p = text; *p;) {
            const char* c = strchr(p, ',');
            size_t n = c ? (size_t)(c - p) : strlen(p);
            if (n) strlist_add(&ids, xstrndup(p, n));
            p += n + (c ? 1 : 0);
        }
    }
    Edges tree;
    int have_tree = 0;
    if (expand) {
        have_tree = load_tree(&tree) == 0;
        if (!have_tree)
            fputs("The -taxids command line option requires additional data files. Please see "
                  "the section 'Taxonomic filtering for BLAST databases' in "
                  "https://www.ncbi.nlm.nih.gov/books/NBK569839/ for details.\n",
                  stderr);
    }
    int rc = 0;
    for (int i = 0; i < ids.n; i++) {
        const char* s = ids.items[i];
        if (is_blank(s, strlen(s))) continue;
        int64_t t;
        if (!parse_taxid(s, strlen(s), &t)) {
            *err = msg("Invalid taxidlist file ");
            rc = -1;
            break;
        }
        if (expand && !have_tree) continue;
        l->taxids = xrealloc(l->taxids, (size_t)(l->ntaxids + 1) * sizeof *l->taxids);
        l->taxids[l->ntaxids++] = t;
        if (expand) add_descendants(&tree, t, l);
    }
    if (have_tree) {
        free(tree.parent);
        free(tree.child);
    }
    strlist_free(&ids);
    sort_unique(l->taxids, &l->ntaxids);
    return rc;
}
