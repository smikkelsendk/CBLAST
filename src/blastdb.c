/* cblast: reader for NCBI BLAST databases (see blastdb.h) */
#define _POSIX_C_SOURCE 200809L
#include "blastdb.h"
#include "dbfilter.h"
#include "subjects.h"
#include "util.h"

#include <algo/blast/core/blast_encoding.h>

#include <ctype.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ------------------------------------------------------------------ */
/* files                                                               */
/* ------------------------------------------------------------------ */

static char* path_with_ext(const char* base, const char* ext)
{
    size_t n = strlen(base), e = strlen(ext);
    char* p = xmalloc(n + e + 2);
    memcpy(p, base, n);
    p[n] = '.';
    memcpy(p + n + 1, ext, e + 1);
    return p;
}

/* ------------------------------------------------------------------ */
/* volume parsing                                                      */
/* ------------------------------------------------------------------ */

static const unsigned char* rd_string(const unsigned char* p,
                                      const unsigned char* end, char** out)
{
    if (p + 4 > end) return NULL;
    uint32_t n = rd_be32(p);
    p += 4;
    if (p + n > end) return NULL;
    size_t k = n;
    while (k > 0 && p[k - 1] == 0) k--; /* String# padding */
    *out = xstrndup((const char*)p, k);
    return p + n;
}

static void open_volume(DbVolume* v, const char* base, int is_prot)
{
    memset(v, 0, sizeof *v);
    v->base = xstrdup(base);
    const char* e_idx = is_prot ? "pin" : "nin";
    const char* e_hdr = is_prot ? "phr" : "nhr";
    const char* e_seq = is_prot ? "psq" : "nsq";
    char* p;

    p = path_with_ext(base, e_idx);
    if (pf_map(p, &v->idx) != 0) die("cannot open database file '%s'", p);
    free(p);
    p = path_with_ext(base, e_hdr);
    if (pf_map(p, &v->hdr) != 0) die("cannot open database file '%s'", p);
    free(p);
    p = path_with_ext(base, e_seq);
    if (pf_map(p, &v->seq) != 0) die("cannot open database file '%s'", p);
    free(p);

    const unsigned char* d = v->idx.data;
    const unsigned char* end = d + v->idx.len;
    if (v->idx.len < 8) die("database index '%s' is truncated", base);
    v->version = (int)rd_be32(d);
    if (v->version != 4 && v->version != 5)
        die("'%s' is not a version 4 or 5 BLAST database", base);
    uint32_t type = rd_be32(d + 4);
    if ((type == 1) != (is_prot != 0))
        die("'%s' is a %s database, but a %s database is needed", base,
            type == 1 ? "protein" : "nucleotide",
            is_prot ? "protein" : "nucleotide");
    d += 8;
    if (v->version == 5) d += 4; /* volume number */
    d = rd_string(d, end, &v->title);
    if (!d) die("database index '%s' is corrupt", base);
    if (v->version == 5) {
        char* lmdb = NULL;
        d = rd_string(d, end, &lmdb);
        free(lmdb);
        if (!d) die("database index '%s' is corrupt", base);
    }
    d = rd_string(d, end, &v->date);
    if (!d || d + 16 > end) die("database index '%s' is corrupt", base);
    v->num_oids = (int)rd_be32(d);
    v->total_len = rd_le64(d + 4);
    v->max_len = (int)rd_be32(d + 12);
    d += 16;
    size_t arr = 4 * ((size_t)v->num_oids + 1);
    size_t narr = is_prot ? 2 : 3;
    if (d + narr * arr > end) die("database index '%s' is truncated", base);
    v->hdr_off = d;
    v->seq_off = d + arr;
    v->amb_off = is_prot ? NULL : d + 2 * arr;
}

static void close_volume(DbVolume* v)
{
    pf_unmap(&v->idx);
    pf_unmap(&v->hdr);
    pf_unmap(&v->seq);
    free(v->base);
    free(v->title);
    free(v->date);
}

/* ------------------------------------------------------------------ */
/* name resolution and alias files                                     */
/* ------------------------------------------------------------------ */

static char* dir_of(const char* path)
{
    const char* s = pf_last_dir_sep(path);
    if (!s) return xstrdup("");
    return xstrndup(path, (size_t)(s - path + 1));
}

static char* join_path(const char* dir, const char* name)
{
    if (pf_is_absolute(name) || !dir[0]) return xstrdup(name);
    size_t a = strlen(dir), b = strlen(name);
    char* p = xmalloc(a + b + 1);
    memcpy(p, dir, a);
    memcpy(p + a, name, b + 1);
    return p;
}

/* Find base path for name: returns base (no extension) and whether it is
   an alias, or NULL when not found. */
static char* resolve(const char* name, const char* rel_dir, int is_prot,
                     int* is_alias)
{
    const char* e_idx = is_prot ? "pin" : "nin";
    const char* e_al = is_prot ? "pal" : "nal";
    StrList cands = {0};
    if (pf_is_absolute(name)) {
        strlist_add(&cands, xstrdup(name));
    } else {
        strlist_add(&cands, join_path(rel_dir, name));
        if (!rel_dir[0]) {
            const char* env = getenv("BLASTDB");
            if (env) {
                char* copy = xstrdup(env);
                for (char* tok = strtok(copy, PF_PATH_LIST_SEP); tok;
                     tok = strtok(NULL, PF_PATH_LIST_SEP)) {
                    if (!*tok) continue;
                    size_t n = strlen(tok);
                    char* dir = xmalloc(n + 2);
                    memcpy(dir, tok, n);
                    dir[n] = pf_is_dir_sep(tok[n - 1]) ? 0 : '/';
                    dir[n + 1] = 0;
                    strlist_add(&cands, join_path(dir, name));
                    free(dir);
                }
                free(copy);
            }
        }
    }
    char* found = NULL;
    for (int i = 0; i < cands.n && !found; i++) {
        char* p = path_with_ext(cands.items[i], e_idx);
        if (file_exists(p)) {
            found = xstrdup(cands.items[i]);
            *is_alias = 0;
        }
        free(p);
        if (found) break;
        p = path_with_ext(cands.items[i], e_al);
        if (file_exists(p)) {
            found = xstrdup(cands.items[i]);
            *is_alias = 1;
        }
        free(p);
    }
    strlist_free(&cands);
    return found;
}

char* blastdb_resolve_file(const char* name)
{
    if (file_exists(name)) return xstrdup(name);
    if (pf_is_absolute(name)) return NULL;
    const char* env = getenv("BLASTDB");
    if (!env) return NULL;
    char* copy = xstrdup(env);
    char* found = NULL;
    for (char* tok = strtok(copy, PF_PATH_LIST_SEP); tok && !found;
         tok = strtok(NULL, PF_PATH_LIST_SEP)) {
        size_t n = strlen(tok);
        if (!n) continue;
        size_t m = strlen(name);
        char* p = xmalloc(n + m + 2);
        memcpy(p, tok, n);
        if (!pf_is_dir_sep(tok[n - 1])) p[n++] = '/';
        memcpy(p + n, name, m + 1);
        if (file_exists(p)) found = p;
        else free(p);
    }
    free(copy);
    return found;
}

/* split a DBLIST-style value: whitespace separated, "quoted" allowed */
static void split_names(const char* s, StrList* out)
{
    while (*s) {
        while (*s && isspace((unsigned char)*s)) s++;
        if (!*s) break;
        if (*s == '"') {
            const char* e = strchr(s + 1, '"');
            if (!e) e = s + strlen(s);
            strlist_add(out, xstrndup(s + 1, (size_t)(e - s - 1)));
            s = *e ? e + 1 : e;
        } else {
            const char* e = s;
            while (*e && !isspace((unsigned char)*e)) e++;
            strlist_add(out, xstrndup(s, (size_t)(e - s)));
            s = e;
        }
    }
}

typedef struct {
    int64_t nseq, len, stats_nseq, stats_len;
    char* title; /* CSeqDB_TitleWalker: alias TITLE, else children joined */
    int need_scan; /* CSeqDB_IdListValuesTest */
    int is_alias;
} DbCounts;

/* SeqDB_JoinDelim(a, b, "; ") */
static void join_title(char** a, const char* b)
{
    if (!b || !*b) return;
    if (!*a) { *a = xstrdup(b); return; }
    size_t n = strlen(*a) + strlen(b) + 3;
    char* r = xmalloc(n);
    snprintf(r, n, "%s; %s", *a, b);
    free(*a);
    *a = r;
}

static DbCounts add_db(BlastDb* db, const char* name, const char* rel_dir,
                       int depth, AliasNode* parent);

static AliasNode* node_new(AliasNode* parent)
{
    AliasNode* n = xcalloc(1, sizeof *n);
    if (parent) {
        parent->subs = xrealloc(parent->subs, (size_t)(parent->nsubs + 1) * sizeof *parent->subs);
        parent->subs[parent->nsubs++] = n;
    }
    return n;
}

static void node_free(AliasNode* n)
{
    if (!n) return;
    for (int i = 0; i < n->nmasks; i++) free(n->masks[i].path);
    free(n->masks);
    for (int i = 0; i < n->nsubs; i++) node_free(n->subs[i]);
    free(n->subs);
    for (int i = 0; i < n->nvols; i++) free(n->vols[i]);
    free(n->vols);
    free(n->path);
    free(n);
}

static void node_mask(AliasNode* n, int type, char* path, int64_t first, int64_t last)
{
    n->masks = xrealloc(n->masks, (size_t)(n->nmasks + 1) * sizeof *n->masks);
    n->masks[n->nmasks++] = (AliasMask){type, path, first, last};
}

/* the list file of an alias key, relative to the alias file */
static char* list_path(const char* dir, const char* path, const char* val, const char* what)
{
    for (const char* c = val; *c; c++)
        if (*c == ' ') {
            /* m_DBPath.GetDirNameS(): the absolute directory, without the
               separator */
            char* abs = pf_absolute_path(dir[0] ? dir : ".");
            size_t n = strlen(abs);
            if (n > 1 && pf_is_dir_sep(abs[n - 1])) n--;
            fprintf(stderr, "BLAST Database error: Alias file (%.*s) has multiple %s (%s).\n",
                    (int)n, abs, what, val);
            (void)path;
            exit(2);
        }
    return join_path(dir, val);
}

static DbCounts read_alias(BlastDb* db, const char* base, int depth, AliasNode* node)
{
    DbCounts c = {0, 0, 0, 0, NULL, 0};
    char* a_title = NULL;
    int64_t a_nseq = -1, a_len = -1, a_snseq = -1, a_slen = -1;
    char* path = path_with_ext(base, db->is_prot ? "pal" : "nal");
    char* text = read_file(path, NULL);
    if (!text) die("cannot read alias file '%s'", path);
    char* dir = dir_of(path);
    StrList names = {0};
    const char *v_gi = NULL, *v_si = NULL, *v_tax = NULL, *v_oid = NULL, *v_first = NULL,
               *v_last = NULL;
    char* save = NULL;
    for (char* line = strtok_r(text, "\n", &save); line;
         line = strtok_r(NULL, "\n", &save)) {
        while (*line && isspace((unsigned char)*line)) line++;
        if (!*line || *line == '#') continue;
        char* key = line;
        char* val = line;
        while (*val && !isspace((unsigned char)*val)) val++;
        if (*val) *val++ = 0;
        while (*val && isspace((unsigned char)*val)) val++;
        size_t vl = strlen(val);
        while (vl && isspace((unsigned char)val[vl - 1])) val[--vl] = 0;
        if (strcmp(key, "DBLIST") == 0) {
            strlist_free(&names);
            split_names(val, &names);
        } else if (strcmp(key, "TITLE") == 0) {
            free(a_title);
            a_title = xstrdup(val);
        } else if (strcmp(key, "NSEQ") == 0) {
            a_nseq = strtoll(val, NULL, 10);
        } else if (strcmp(key, "LENGTH") == 0) {
            a_len = strtoll(val, NULL, 10);
        } else if (strcmp(key, "STATS_NSEQ") == 0) {
            a_snseq = strtoll(val, NULL, 10);
        } else if (strcmp(key, "STATS_TOTLEN") == 0) {
            a_slen = strtoll(val, NULL, 10);
        } else if (strcmp(key, "GILIST") == 0) {
            v_gi = val;
        } else if (strcmp(key, "SEQIDLIST") == 0) {
            v_si = val;
        } else if (strcmp(key, "TAXIDLIST") == 0) {
            v_tax = val;
        } else if (strcmp(key, "OIDLIST") == 0) {
            v_oid = val;
        } else if (strcmp(key, "FIRST_OID") == 0) {
            v_first = val;
        } else if (strcmp(key, "LAST_OID") == 0) {
            v_last = val;
        } else if ((strcmp(key, "OID_MASK_TYPE") == 0 && strtol(val, NULL, 10) != 0) ||
                   strcmp(key, "TILIST") == 0 || strcmp(key, "MEMB_BIT") == 0 ||
                   strcmp(key, "SIDLIST") == 0) {
            die("alias file '%s' uses %s filtering, which cblast does not "
                "support", path, key);
        }
    }
    if (names.n == 0) die("alias file '%s' has no DBLIST", path);
    /* CSeqDBAliasNode::ComputeMasks */
    if (v_first || v_last) {
        int64_t first = v_first ? strtoll(v_first, NULL, 10) : 0;
        if (first) first--; /* FIRST_OID counts from one */
        int64_t last = v_last ? strtoll(v_last, NULL, 10) : INT32_MAX;
        node_mask(node, AM_RANGE, NULL, first, last);
    }
    if (v_oid) node_mask(node, AM_OIDLIST, list_path(dir, path, v_oid, "OID lists"), 0, 0);
    if (v_gi) node_mask(node, AM_GILIST, list_path(dir, path, v_gi, "GI lists"), 0, 0);
    if (v_si) node_mask(node, AM_SILIST, list_path(dir, path, v_si, "SEQID lists"), 0, 0);
    if (v_tax) node_mask(node, AM_TAXIDLIST, list_path(dir, path, v_tax, "Tax ids lists"), 0, 0);
    if (node->nmasks) db->alias_filters = 1;
    int child_scan = 0;
    /* CSeqDBAliasNode::WalkNodes: the alias files' titles, then the volumes' */
    char* vol_titles = NULL;
    for (int i = 0; i < names.n; i++) {
        DbCounts k = add_db(db, names.items[i], dir, depth + 1, node);
        c.nseq += k.nseq;
        c.len += k.len;
        c.stats_nseq += k.stats_nseq;
        c.stats_len += k.stats_len;
        child_scan |= k.need_scan;
        join_title(k.is_alias ? &c.title : &vol_titles, k.title);
        free(k.title);
    }
    join_title(&c.title, vol_titles);
    free(vol_titles);
    /* the totals must be counted unless NSEQ and LENGTH give them */
    if (a_nseq >= 0 && a_len >= 0) c.need_scan = 0;
    else c.need_scan = (v_gi || v_si || v_tax || v_oid) ? 1 : child_scan;
    /* OIDLIST: a missing file is looked for next to the node's first volume */
    for (int m = 0; m < node->nmasks; m++) {
        AliasMask* am = &node->masks[m];
        if (am->type != AM_OIDLIST || file_exists(am->path) || !node->nvols) continue;
        char* vdir = dir_of(node->vols[0]);
        const char* fname = pf_last_dir_sep(am->path);
        char* alt = join_path(vdir, fname ? fname + 1 : am->path);
        free(am->path);
        am->path = alt;
        free(vdir);
    }
    if (a_title) {
        free(c.title);
        c.title = a_title;
    }
    if (a_nseq >= 0) c.nseq = a_nseq;
    if (a_len >= 0) c.len = a_len;
    if (a_snseq >= 0) c.stats_nseq = a_snseq;
    if (a_slen >= 0) c.stats_len = a_slen;
    strlist_free(&names);
    free(dir);
    free(text);
    free(path);
    return c;
}

static DbCounts add_db(BlastDb* db, const char* name, const char* rel_dir,
                       int depth, AliasNode* parent)
{
    DbCounts c = {0, 0, 0, 0, NULL, 0};
    if (depth > 20) die("alias files nest too deeply (loop?) at '%s'", name);
    int is_alias = 0;
    char* base = resolve(name, rel_dir, db->is_prot, &is_alias);
    if (!base)
        die("BLAST database '%s' not found (looked for %s.%s or %s.%s)", name,
            name, db->is_prot ? "pin" : "nin", name, db->is_prot ? "pal" : "nal");
    if (is_alias) {
        AliasNode* node = node_new(parent);
        node->path = path_with_ext(base, db->is_prot ? "pal" : "nal");
        c = read_alias(db, base, depth, node);
        c.is_alias = 1;
    } else {
        db->vols = xrealloc(db->vols, (db->nvols + 1) * sizeof *db->vols);
        DbVolume* v = &db->vols[db->nvols++];
        open_volume(v, base, db->is_prot);
        v->oid_base = db->num_oids;
        db->num_oids += v->num_oids;
        db->total_len += v->total_len;
        if (v->max_len > db->max_len) db->max_len = v->max_len;
        c.title = xstrdup(v->title ? v->title : "");
        c.nseq = v->num_oids;
        c.len = (int64_t)v->total_len;
        parent->vols = xrealloc(parent->vols, (size_t)(parent->nvols + 1) * sizeof *parent->vols);
        parent->vols[parent->nvols++] = xstrdup(base);
    }
    free(base);
    return c;
}

static time_t parse_date(const char* s)
{
    static const char* kMon[] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                 "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
    char mon[8], ampm[4];
    int day, year, hh, mm;
    if (sscanf(s, "%3s %d, %d %d:%d %2s", mon, &day, &year, &hh, &mm, ampm) != 6) return 0;
    struct tm tm;
    memset(&tm, 0, sizeof tm);
    for (int i = 0; i < 12; i++)
        if (!strcmp(mon, kMon[i])) tm.tm_mon = i;
    tm.tm_mday = day;
    tm.tm_year = year - 1900;
    tm.tm_hour = hh % 12 + (ampm[0] == 'P' ? 12 : 0);
    tm.tm_min = mm;
    return mktime(&tm);
}

static const char* latest_date(const DbVolume* vols, int nvols);

/* SeqDB_CompareVolume: by file name, then by path */
static int cmp_volume(const void* a, const void* b)
{
    const DbVolume* x = a;
    const DbVolume* y = b;
    const char* fx = pf_last_dir_sep(x->base);
    const char* fy = pf_last_dir_sep(y->base);
    int c = strcmp(fx ? fx + 1 : x->base, fy ? fy + 1 : y->base);
    return c ? c : strcmp(x->base, y->base);
}

/* CSeqDBAliasNode::FindVolumePaths: the volumes are numbered in sorted
   order, each once however often the alias tree names it */
static void order_volumes(BlastDb* db)
{
    qsort(db->vols, (size_t)db->nvols, sizeof *db->vols, cmp_volume);
    int n = 0;
    for (int i = 0; i < db->nvols; i++) {
        if (n && !strcmp(db->vols[n - 1].base, db->vols[i].base)) {
            close_volume(&db->vols[i]);
            continue;
        }
        db->vols[n++] = db->vols[i];
    }
    db->nvols = n;
    db->num_oids = 0;
    db->total_len = 0;
    db->max_len = 0;
    for (int i = 0; i < n; i++) {
        DbVolume* v = &db->vols[i];
        v->oid_base = db->num_oids;
        db->num_oids += v->num_oids;
        db->total_len += v->total_len;
        if (v->max_len > db->max_len) db->max_len = v->max_len;
    }
}

/* CSeqDBLMDBSet: version 4 and version 5 volumes do not mix */
static void check_versions(const BlastDb* db)
{
    for (int i = 1; i < db->nvols; i++)
        if ((db->vols[i].version == 5) != (db->vols[0].version == 5)) {
            fprintf(stderr, "BLAST Database error: DB list contains both Version 4 and Version 5 dbs\n");
            exit(2);
        }
}

/* -db: names separated by spaces, as SeqDB_SplitQuoted splits them. NCBI
   then fails on a path with a space that is not quoted ("/my dir/db");
   cblast takes the whole value as one name when the parts are not all
   databases but the whole is (README, "Known differences"). */
static void split_db_names(const char* names, int is_prot, StrList* out)
{
    split_names(names, out);
    if (out->n < 2 || strchr(names, '"')) return;
    int all = 1;
    for (int i = 0; all && i < out->n; i++) {
        int is_alias = 0;
        char* b = resolve(out->items[i], "", is_prot, &is_alias);
        if (!b) all = 0;
        free(b);
    }
    if (all) return;
    int is_alias = 0;
    char* whole = resolve(names, "", is_prot, &is_alias);
    if (!whole) return;
    free(whole);
    strlist_free(out);
    strlist_add(out, xstrdup(names));
}

void blastdb_open(BlastDb* db, const char* names, int is_prot)
{
    memset(db, 0, sizeof *db);
    db->is_prot = is_prot;
    db->name = xstrdup(names);
    StrList list = {0};
    split_db_names(names, is_prot, &list);
    if (list.n == 0) die("no database name given");
    db->tree = node_new(NULL);
    char* vol_titles = NULL;
    db->parts = xcalloc((size_t)list.n, sizeof *db->parts);
    db->nparts = list.n;
    for (int i = 0; i < list.n; i++) {
        int first_vol = db->nvols;
        DbCounts k = add_db(db, list.items[i], "", 0, db->tree);
        db->alias_need_scan |= k.need_scan;
        db->num_seqs += k.nseq;
        db->seq_len += k.len;
        db->stats_nseq += k.stats_nseq;
        db->stats_len += k.stats_len;
        /* the search counts a database named twice once (SeqDB's alias
           tree); the report lists every name given */
        int repeat = 0;
        for (int j = 0; j < i; j++) repeat |= !strcmp(list.items[j], list.items[i]);
        if (!repeat) {
            db->search_nseq += k.nseq;
            db->search_len += k.len;
        }
        struct DbPart* part = &db->parts[i];
        part->name = xstrdup(list.items[i]);
        part->title = xstrdup(k.title ? k.title : "");
        part->date = xstrdup(latest_date(db->vols + first_vol, db->nvols - first_vol));
        part->num_seqs = k.nseq;
        part->seq_len = k.len;
        part->need_scan = k.need_scan;
        part->node = k.is_alias ? db->tree->subs[db->tree->nsubs - 1] : NULL;
        part->nvols = db->nvols - first_vol;
        part->vols = xmalloc((size_t)(part->nvols + 1) * sizeof *part->vols);
        for (int v = 0; v < part->nvols; v++) part->vols[v] = xstrdup(db->vols[first_vol + v].base);
        join_title(&db->title, k.title);
        if (!repeat) join_title(k.is_alias ? &db->info_title : &vol_titles, k.title);
        free(k.title);
    }
    join_title(&db->info_title, vol_titles);
    free(vol_titles);
    strlist_free(&list);
    order_volumes(db);
    check_versions(db);
    if (!db->title) db->title = xstrdup("");
    if (!db->info_title) db->info_title = xstrdup("");
    db->search_max_len = db->max_len;
}

void blastdb_close(BlastDb* db)
{
    dbfilter_free(db);
    for (int i = 0; i < db->nparts; i++) {
        free(db->parts[i].name);
        free(db->parts[i].title);
        free(db->parts[i].date);
        for (int v = 0; v < db->parts[i].nvols; v++) free(db->parts[i].vols[v]);
        free(db->parts[i].vols);
    }
    free(db->parts);
    node_free(db->tree);
    for (int i = 0; i < db->nvols; i++) close_volume(&db->vols[i]);
    free(db->vols);
    free(db->name);
    free(db->title);
    free(db->info_title);
    memset(db, 0, sizeof *db);
}

/* ------------------------------------------------------------------ */
/* access                                                              */
/* ------------------------------------------------------------------ */

const DbVolume* blastdb_volume(const BlastDb* db, int oid, int* local)
{
    int lo = 0, hi = db->nvols - 1;
    while (lo < hi) {
        int mid = (lo + hi + 1) / 2;
        if (db->vols[mid].oid_base <= oid)
            lo = mid;
        else
            hi = mid - 1;
    }
    const DbVolume* v = &db->vols[lo];
    *local = oid - v->oid_base;
    return v;
}

static uint32_t off_at(const unsigned char* arr, int i)
{
    return rd_be32(arr + 4 * (size_t)i);
}

int blastdb_seq_length(const BlastDb* db, int oid)
{
    if (db->subj) return db->subj->s[oid].len;
    int l;
    const DbVolume* v = blastdb_volume(db, oid, &l);
    uint32_t s = off_at(v->seq_off, l);
    if (db->is_prot) return (int)(off_at(v->seq_off, l + 1) - s - 1);
    uint32_t e = off_at(v->amb_off, l);
    if (e <= s) return 0;
    int whole = (int)(e - s - 1);
    return whole * 4 + (v->seq.data[e - 1] & 3);
}

int blastdb_raw_sequence(const BlastDb* db, int oid, const unsigned char** p)
{
    if (db->subj) {
        *p = db->subj->s[oid].seq + (db->is_prot ? 1 : 0);
        return db->subj->s[oid].len;
    }
    int l;
    const DbVolume* v = blastdb_volume(db, oid, &l);
    *p = v->seq.data + off_at(v->seq_off, l);
    return blastdb_seq_length(db, oid);
}

/* one packed ncbi2na byte -> 4 bases, in ncbi4na (A=1 C=2 G=4 T=8) or
   blastna (A=0 C=1 G=2 T=3, the 2-bit codes themselves) */
#define NA_ROW(b, t0, t1, t2, t3) \
    {t0[((b) >> 6) & 3], t1[((b) >> 4) & 3], t2[((b) >> 2) & 3], t3[(b) & 3]}
#define NA_ROWS4(b, t) NA_ROW(b, t, t, t, t), NA_ROW(b + 1, t, t, t, t), \
                       NA_ROW(b + 2, t, t, t, t), NA_ROW(b + 3, t, t, t, t)
#define NA_ROWS16(b, t) NA_ROWS4(b, t), NA_ROWS4(b + 4, t), NA_ROWS4(b + 8, t), NA_ROWS4(b + 12, t)
#define NA_ROWS64(b, t) NA_ROWS16(b, t), NA_ROWS16(b + 16, t), NA_ROWS16(b + 32, t), \
                        NA_ROWS16(b + 48, t)
#define NA_TABLE(t) {NA_ROWS64(0, t), NA_ROWS64(64, t), NA_ROWS64(128, t), NA_ROWS64(192, t)}
static const unsigned char kNa4[4] = {1, 2, 4, 8};
static const unsigned char kNa2[4] = {0, 1, 2, 3};
static const unsigned char kUnpack4na[256][4] = NA_TABLE(kNa4);
static const unsigned char kUnpackBlastna[256][4] = NA_TABLE(kNa2);

void blastdb_nucl_range(const BlastDb* db, int oid, int from, int to, int blastna,
                        unsigned char* dst)
{
    if (db->subj) {
        const SubjectSeq* s = &db->subj->s[oid];
        if (from < 0) from = 0;
        if (to > s->len) to = s->len;
        for (int i = from; i < to; i++)
            dst[i - from] = blastna ? NCBI4NA_TO_BLASTNA[s->seq[i]] : s->seq[i];
        return;
    }
    int l;
    const DbVolume* v = blastdb_volume(db, oid, &l);
    int len = blastdb_seq_length(db, oid);
    if (from < 0) from = 0;
    if (to > len) to = len;
    if (from >= to) return;
    const unsigned char* packed = v->seq.data + off_at(v->seq_off, l);
    const unsigned char (*tab)[4] = blastna ? kUnpackBlastna : kUnpack4na;
    /* dst[pos - from] holds base pos */
    int pos = from;
    for (; pos < to && (pos & 3); pos++) dst[pos - from] = tab[packed[pos >> 2]][pos & 3];
    for (; pos + 4 <= to; pos += 4) memcpy(dst + (pos - from), tab[packed[pos >> 2]], 4);
    for (; pos < to; pos++) dst[pos - from] = tab[packed[pos >> 2]][pos & 3];

    /* apply ambiguities (stored as ncbi4na codes) */
    uint32_t a0 = off_at(v->amb_off, l);
    uint32_t a1 = off_at(v->seq_off, l + 1);
    if (a1 > a0 + 4) {
        const unsigned char* a = v->seq.data + a0;
        uint32_t nwords = (a1 - a0) / 4;
        uint32_t hdr = rd_be32(a);
        int new_format = (hdr & 0x80000000u) != 0;
        uint32_t count = hdr & 0x7FFFFFFFu;
        if (count > nwords - 1) count = nwords - 1;
        /* the runs are in position order (NCBI's s_SeqDBRebuildDNA_NA8 stops
           at the first run past the range too): the first run that can
           reach `from` is found by bisection, as a long sequence (a
           chromosome) has thousands of runs and is fetched a range at a
           time, once per alignment */
        uint32_t step = new_format ? 2 : 1, nruns = count / step;
        uint32_t lo = 0, hi = nruns;
        while (lo < hi) {
            uint32_t mid = lo + (hi - lo) / 2;
            int64_t end;
            if (new_format) {
                uint32_t w = rd_be32(a + 4 * (size_t)(1 + 2 * mid));
                end = (int64_t)rd_be32(a + 4 * (size_t)(2 + 2 * mid)) + ((w >> 16) & 0xFFF) + 1;
            } else {
                uint32_t w = rd_be32(a + 4 * (size_t)(1 + mid));
                end = (int64_t)(w & 0xFFFFFF) + ((w >> 24) & 0xF) + 1;
            }
            if (end <= from) lo = mid + 1;
            else hi = mid;
        }
        for (uint32_t k = lo; k < nruns; k++) {
            uint32_t w = rd_be32(a + 4 * (size_t)(1 + step * k));
            unsigned char ch = (unsigned char)((w >> 28) & 0xF);
            if (blastna) ch = NCBI4NA_TO_BLASTNA[ch];
            int64_t run, p0;
            if (new_format) {
                run = ((w >> 16) & 0xFFF) + 1;
                p0 = rd_be32(a + 4 * (size_t)(2 + 2 * k));
            } else {
                run = ((w >> 24) & 0xF) + 1;
                p0 = w & 0xFFFFFF;
            }
            if (p0 >= to) break;
            int64_t b = p0 > from ? p0 : from, e = p0 + run < to ? p0 + run : to;
            for (int64_t j = b; j < e; j++) dst[j - from] = ch;
        }
    }
}

unsigned char* blastdb_nucl_sequence(const BlastDb* db, int oid, int blastna,
                                     int* len_out)
{
    int len = blastdb_seq_length(db, oid);
    /* room for the sentinels */
    unsigned char* buf = xmalloc((size_t)len + 5);
    blastdb_nucl_range(db, oid, 0, len, blastna, buf + (blastna ? 1 : 0));
    if (blastna) {
        buf[0] = 15;
        buf[len + 1] = 15;
    }
    *len_out = len;
    return buf;
}

int blastdb_deflines(const BlastDb* db, int oid, DeflineSet* out)
{
    if (db->subj) {
        /* a local id Subject_<n> and the defline as the title, as
           CBlastFastaInputSource makes them without -parse_deflines */
        char tmp[32];
        snprintf(tmp, sizeof tmp, "Subject_%d", oid + 1);
        out->n = 1;
        out->lines = xcalloc(1, sizeof *out->lines);
        out->lines[0].title = xstrdup(db->subj->s[oid].title);
        out->lines[0].nids = 1;
        out->lines[0].ids = xcalloc(1, sizeof *out->lines[0].ids);
        out->lines[0].ids[0].type = SID_LOCAL;
        out->lines[0].ids[0].str = xstrdup(tmp);
        out->lines[0].pig = -1;
        out->lines[0].bl2seq = 1;
        return 0;
    }
    int l;
    const DbVolume* v = blastdb_volume(db, oid, &l);
    uint32_t s = off_at(v->hdr_off, l), e = off_at(v->hdr_off, l + 1);
    if (e < s || e > v->hdr.len) return -1;
    if (defline_set_decode(v->hdr.data + s, e - s, out)) return -1;
    /* BL_ORD_ID ids hold the OID within the volume; like CSeqDB, report
       the database OID */
    if (v->oid_base)
        for (int i = 0; i < out->n; i++)
            for (int k = 0; k < out->lines[i].nids; k++)
                if (seqid_is_bl_ord_id(&out->lines[i].ids[k]))
                    out->lines[i].ids[k].num += v->oid_base;
    dbfilter_deflines(db, oid, out);
    return 0;
}

int blastdb_exists(const char* names, int is_prot)
{
    StrList list = {0};
    split_db_names(names, is_prot, &list);
    int ok = list.n > 0;
    for (int i = 0; ok && i < list.n; i++) {
        int is_alias = 0;
        char* base = resolve(list.items[i], "", is_prot, &is_alias);
        if (!base) ok = 0;
        free(base);
    }
    strlist_free(&list);
    return ok;
}

const char* blastdb_date(const BlastDb* db)
{
    if (db->subj) return "Unknown";
    return latest_date(db->vols, db->nvols);
}

static const char* latest_date(const DbVolume* vols, int nvols)
{
    const char* date = "";
    time_t best = 0;
    for (int i = 0; i < nvols; i++) {
        const char* d = vols[i].date ? vols[i].date : "";
        if (!*date) {
            date = d;
            best = parse_date(d);
        } else if (strcmp(d, date)) {
            time_t t = parse_date(d);
            if (t > best) {
                date = d;
                best = t;
            }
        }
    }
    return date;
}
