/* cblast: a minimal read-only SQLite reader (see sqlite_read.h)
 *
 * The file format (https://www.sqlite.org/fileformat.html): a 100-byte
 * header on page 1, then B-tree pages. Table B-trees have interior pages
 * (type 5: child pointers and rowid keys) and leaf pages (type 13: cells of
 * payload size, rowid and the record). A record is a header of serial
 * types followed by the values. Payloads too large for the page continue
 * on a chain of overflow pages. sqlite_master is the table at page 1. */
#include "sqlite_read.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

#include "platform.h"
#include "util.h"

struct SqliteDb {
    PfMap map;
    uint32_t page_size, usable;
    uint32_t npages;
};

static uint32_t be16(const unsigned char* p) { return (uint32_t)p[0] << 8 | p[1]; }
static uint32_t be32(const unsigned char* p)
{
    return (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3];
}

SqliteDb* sqlite_open(const char* path)
{
    SqliteDb* db = xcalloc(1, sizeof *db);
    if (pf_map(path, &db->map) != 0) {
        free(db);
        return NULL;
    }
    const unsigned char* h = db->map.data;
    if (db->map.len < 100 || memcmp(h, "SQLite format 3", 16) != 0) {
        sqlite_close(db);
        return NULL;
    }
    uint32_t ps = be16(h + 16);
    db->page_size = ps == 1 ? 65536 : ps;
    if (db->page_size < 512 || (db->page_size & (db->page_size - 1))) {
        sqlite_close(db);
        return NULL;
    }
    db->usable = db->page_size - h[20];
    db->npages = (uint32_t)(db->map.len / db->page_size);
    return db;
}

void sqlite_close(SqliteDb* db)
{
    if (!db) return;
    pf_unmap(&db->map);
    free(db);
}

static const unsigned char* page_at(const SqliteDb* db, uint32_t n)
{
    if (n < 1 || n > db->npages) return NULL;
    return db->map.data + (size_t)(n - 1) * db->page_size;
}

/* a varint at p (at most 9 bytes, not past end); returns its length, 0 if cut */
static int varint(const unsigned char* p, const unsigned char* end, uint64_t* v)
{
    uint64_t x = 0;
    for (int i = 0; i < 9; i++) {
        if (p + i >= end) return 0;
        if (i == 8) {
            x = (x << 8) | p[i];
            *v = x;
            return 9;
        }
        x = (x << 7) | (p[i] & 0x7f);
        if (!(p[i] & 0x80)) {
            *v = x;
            return i + 1;
        }
    }
    return 0;
}

/* The payload of a table leaf cell: a pointer into the page if it is all
   there, else a malloc'ed copy with the overflow pages (*owned set). */
static const unsigned char* cell_payload(const SqliteDb* db, const unsigned char* local,
                                         const unsigned char* page_end, uint64_t size,
                                         unsigned char** owned)
{
    *owned = NULL;
    uint32_t u = db->usable;
    uint64_t x = u - 35;
    if (size <= x) return local + size <= page_end ? local : NULL;
    uint64_t m = ((uint64_t)(u - 12) * 32 / 255) - 23;
    uint64_t k = m + ((size - m) % (u - 4));
    uint64_t nlocal = k <= x ? k : m;
    if (local + nlocal + 4 > page_end || size > ((uint64_t)1 << 31)) return NULL;
    unsigned char* buf = xmalloc((size_t)size);
    memcpy(buf, local, (size_t)nlocal);
    uint64_t have = nlocal;
    uint32_t next = be32(local + nlocal);
    uint32_t guard = db->npages;
    while (have < size) {
        const unsigned char* pg = page_at(db, next);
        if (!pg || !guard--) {
            free(buf);
            return NULL;
        }
        uint64_t n = size - have < u - 4 ? size - have : u - 4;
        memcpy(buf + have, pg + 4, (size_t)n);
        have += n;
        next = be32(pg);
    }
    *owned = buf;
    return buf;
}

typedef struct {
    int nwant;
    const int* cols;      /* record columns to extract */
    int64_t* ints;        /* their integer values */
    const unsigned char** texts; /* their text values (NULL if not text) */
    size_t* tlens;
} RecWant;

static int parse_record(const unsigned char* p, uint64_t size, RecWant* w)
{
    const unsigned char* end = p + size;
    uint64_t hsize;
    int n = varint(p, end, &hsize);
    if (!n || hsize > size) return -1;
    const unsigned char* h = p + n;
    const unsigned char* hend = p + hsize;
    const unsigned char* body = hend;
    for (int i = 0; i < w->nwant; i++) {
        w->ints[i] = 0;
        w->texts[i] = NULL;
        w->tlens[i] = 0;
    }
    for (int col = 0; h < hend; col++) {
        uint64_t st;
        int k = varint(h, hend, &st);
        if (!k) return -1;
        h += k;
        uint64_t len;
        static const unsigned char kIntLen[10] = {0, 1, 2, 3, 4, 6, 8, 8, 0, 0};
        if (st < 10) len = kIntLen[st];
        else if (st >= 12) len = (st - 12) / 2;
        else return -1;
        if (body + len > end) return -1;
        for (int i = 0; i < w->nwant; i++) {
            if (w->cols[i] != col) continue;
            if (st >= 1 && st <= 6) {
                int64_t v = (body[0] & 0x80) ? -1 : 0;
                for (uint64_t b = 0; b < len; b++) v = (int64_t)((uint64_t)v << 8 | body[b]);
                w->ints[i] = v;
            } else if (st == 9) {
                w->ints[i] = 1;
            } else if (st >= 13 && (st & 1)) {
                w->texts[i] = body;
                w->tlens[i] = (size_t)len;
            }
        }
        body += len;
    }
    return 0;
}

typedef void (*CellFn)(int64_t rowid, const unsigned char* rec, uint64_t size, void* arg);

static int walk_table(const SqliteDb* db, uint32_t pgno, int depth, CellFn fn, void* arg)
{
    if (depth > 40) return -1;
    const unsigned char* pg = page_at(db, pgno);
    if (!pg) return -1;
    const unsigned char* hdr = pg + (pgno == 1 ? 100 : 0);
    const unsigned char* page_end = pg + db->usable;
    int type = hdr[0];
    uint32_t ncells = be16(hdr + 3);
    int interior = type == 5;
    if (type != 5 && type != 13) return -1;
    const unsigned char* ptrs = hdr + (interior ? 12 : 8);
    if (ptrs + 2 * (size_t)ncells > page_end) return -1;
    for (uint32_t i = 0; i < ncells; i++) {
        uint32_t off = be16(ptrs + 2 * i);
        if (off >= db->usable) return -1;
        const unsigned char* c = pg + off;
        if (interior) {
            if (c + 4 > page_end || walk_table(db, be32(c), depth + 1, fn, arg)) return -1;
            continue;
        }
        uint64_t size, rowid;
        int a = varint(c, page_end, &size);
        if (!a) return -1;
        int b = varint(c + a, page_end, &rowid);
        if (!b) return -1;
        unsigned char* owned;
        const unsigned char* payload = cell_payload(db, c + a + b, page_end, size, &owned);
        if (!payload) return -1;
        fn((int64_t)rowid, payload, size, arg);
        free(owned);
    }
    if (interior) return walk_table(db, be32(hdr + 8), depth + 1, fn, arg);
    return 0;
}

/* sqlite_master rows: type, name, tbl_name, rootpage, sql */
typedef struct {
    const char* type;
    const char* name;
    int found;
    uint32_t rootpage;
    char* sql;
} MasterFind;

static int text_eq(const unsigned char* t, size_t n, const char* s)
{
    return t && n == strlen(s) && !memcmp(t, s, n);
}

static void master_row(int64_t rowid, const unsigned char* rec, uint64_t size, void* arg)
{
    (void)rowid;
    MasterFind* m = arg;
    if (m->found) return;
    int cols[5] = {0, 1, 2, 3, 4};
    int64_t ints[5];
    const unsigned char* texts[5];
    size_t tl[5];
    RecWant w = {5, cols, ints, texts, tl};
    if (parse_record(rec, size, &w)) return;
    if (!text_eq(texts[0], tl[0], m->type) || !text_eq(texts[1], tl[1], m->name)) return;
    m->found = 1;
    m->rootpage = (uint32_t)ints[3];
    m->sql = texts[4] ? xstrndup((const char*)texts[4], tl[4]) : xstrdup("");
}

static int master_find(SqliteDb* db, const char* type, const char* name, MasterFind* m)
{
    memset(m, 0, sizeof *m);
    m->type = type;
    m->name = name;
    if (walk_table(db, 1, 0, master_row, m)) {
        free(m->sql);
        m->sql = NULL;
        return -1;
    }
    return m->found ? 0 : -1;
}

int sqlite_has(SqliteDb* db, const char* type, const char* name)
{
    MasterFind m;
    int ok = master_find(db, type, name, &m) == 0;
    free(m.sql);
    return ok;
}

/* the next comma-separated column definition of a CREATE TABLE body */
static const char* next_def(const char* s, const char** end)
{
    int depth = 0;
    const char* p = s;
    for (; *p; p++) {
        if (*p == '(') depth++;
        else if (*p == ')') {
            if (!depth) break;
            depth--;
        } else if (*p == ',' && !depth) break;
        else if (*p == '\'' || *p == '"' || *p == '`' || *p == '[') {
            char close = *p == '[' ? ']' : *p;
            for (p++; *p && *p != close; p++) {}
            if (!*p) break;
        }
    }
    *end = p;
    return s;
}

/* a word of a column definition, unquoted, lower case */
static const char* word(const char* p, const char* end, char* out, size_t cap)
{
    while (p < end && isspace((unsigned char)*p)) p++;
    size_t n = 0;
    if (p < end && (*p == '"' || *p == '`' || *p == '[' || *p == '\'')) {
        char close = *p == '[' ? ']' : *p;
        for (p++; p < end && *p != close; p++)
            if (n + 1 < cap) out[n++] = (char)tolower((unsigned char)*p);
        if (p < end) p++;
    } else {
        for (; p < end && !isspace((unsigned char)*p) && *p != '('; p++)
            if (n + 1 < cap) out[n++] = (char)tolower((unsigned char)*p);
    }
    out[n] = 0;
    return p;
}

/* column index of name in CREATE TABLE sql; *rowid_alias set if it is an
   INTEGER PRIMARY KEY; -1 if missing */
static int column_index(const char* sql, const char* name, int* rowid_alias, int* without_rowid)
{
    *rowid_alias = 0;
    const char* open = strchr(sql, '(');
    if (!open) return -1;
    {
        const char* close = strrchr(sql, ')');
        char tail[64];
        size_t n = 0;
        for (const char* c = close ? close + 1 : sql; *c && n + 1 < sizeof tail; c++)
            if (!isspace((unsigned char)*c)) tail[n++] = (char)tolower((unsigned char)*c);
        tail[n] = 0;
        *without_rowid = strstr(tail, "withoutrowid") != NULL;
    }
    const char* p = open + 1;
    int col = 0, found = -1;
    while (*p && *p != ')') {
        const char* end;
        next_def(p, &end);
        char w1[128], w2[128];
        const char* q = word(p, end, w1, sizeof w1);
        int constraint = !strcmp(w1, "primary") || !strcmp(w1, "unique") || !strcmp(w1, "check") ||
                         !strcmp(w1, "foreign") || !strcmp(w1, "constraint");
        if (!constraint) {
            if (!strcasecmp(w1, name)) {
                found = col;
                word(q, end, w2, sizeof w2);
                char rest[512];
                size_t n = 0;
                for (const char* c = q; c < end && n + 1 < sizeof rest; c++)
                    if (!isspace((unsigned char)*c)) rest[n++] = (char)tolower((unsigned char)*c);
                rest[n] = 0;
                *rowid_alias = !strcmp(w2, "integer") && strstr(rest, "primarykey") &&
                               !strstr(rest, "primarykeydesc");
            }
            col++;
        }
        p = *end ? end + 1 : end;
        if (*end == ')') break;
    }
    return found;
}

typedef struct {
    int ca, cb, alias_a, alias_b;
    SqliteRowFn fn;
    void* arg;
    int bad;
} PairScan;

static void pair_row(int64_t rowid, const unsigned char* rec, uint64_t size, void* arg)
{
    PairScan* s = arg;
    int cols[2] = {s->ca, s->cb};
    int64_t ints[2];
    const unsigned char* texts[2];
    size_t tl[2];
    RecWant w = {2, cols, ints, texts, tl};
    if (parse_record(rec, size, &w)) {
        s->bad = 1;
        return;
    }
    s->fn(s->alias_a ? rowid : ints[0], s->alias_b ? rowid : ints[1], s->arg);
}

int sqlite_scan_pair(SqliteDb* db, const char* table, const char* col_a, const char* col_b,
                     SqliteRowFn fn, void* arg)
{
    MasterFind m;
    if (master_find(db, "table", table, &m)) return -1;
    PairScan s = {0};
    int wr_a = 0, wr_b = 0;
    s.ca = column_index(m.sql, col_a, &s.alias_a, &wr_a);
    s.cb = column_index(m.sql, col_b, &s.alias_b, &wr_b);
    int bad = s.ca < 0 || s.cb < 0 || wr_a; /* WITHOUT ROWID tables are index B-trees */
    free(m.sql);
    if (bad) return -1;
    s.fn = fn;
    s.arg = arg;
    if (walk_table(db, m.rootpage, 0, pair_row, &s) || s.bad) return -1;
    return 0;
}
