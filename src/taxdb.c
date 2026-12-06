/* cblast: taxonomy names from NCBI's taxdb.bti / taxdb.btd, read as
   CSeqDBTaxInfo (objtools/blast/seqdb_reader/seqdbtax.cpp) reads them.

   taxdb.bti: magic 0x8739, the number of taxids, 4 reserved words, then a
   (taxid, offset into taxdb.btd) pair per taxid, sorted by taxid; all
   big-endian 32-bit. taxdb.btd: "scientific\tcommon\tblast name\tkingdom"
   records, one after the other. */
#include "taxdb.h"

#include <stdlib.h>
#include <string.h>

#include "platform.h"
#include "util.h"
#include "blastdb.h"

static int g_init, g_found;
static PfMap g_index, g_data;
static int32_t g_count;

static uint32_t be32(const unsigned char* p)
{
    return (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3];
}

static int32_t tax_at(int32_t i) { return (int32_t)be32(g_index.data + 24 + 8 * (size_t)i); }
static uint32_t off_at(int32_t i) { return be32(g_index.data + 24 + 8 * (size_t)i + 4); }

static int load(void)
{
    char* bti = blastdb_resolve_file("taxdb.bti");
    if (!bti) return 0;
    char* btd = xstrdup(bti);
    btd[strlen(btd) - 1] = 'd';
    int ok = 0;
    if (file_exists(btd) && pf_map(bti, &g_index) == 0) {
        if (g_index.len >= 24 + 8 && be32(g_index.data) == 0x8739) {
            g_count = (int32_t)be32(g_index.data + 4);
            if ((int64_t)(g_index.len - 24) / 8 == g_count && pf_map(btd, &g_data) == 0)
                ok = 1;
        } else if (g_index.len >= 24 + 8) {
            fprintf(stderr, "Error: Tax database file has wrong magic number.\n");
        }
        if (!ok) pf_unmap(&g_index);
    }
    free(bti);
    free(btd);
    return ok;
}

int taxdb_found(void)
{
    if (!g_init) {
        g_found = load();
        g_init = 1;
    }
    return g_found;
}

/* the next tab-separated field of [*p, end): 0 if there is no tab */
static int split(const char** p, const char* end, TaxStr* s)
{
    const char* t = memchr(*p, '\t', (size_t)(end - *p));
    if (!t) return 0;
    s->p = *p;
    s->n = (size_t)(t - *p);
    *p = t + 1;
    return 1;
}

int taxdb_lookup(int64_t taxid, TaxNames* out, int* in_index)
{
    if (in_index) *in_index = 0;
    if (!taxdb_found() || g_count <= 0) return 0;
    int32_t lo = 0, hi = g_count - 1;
    if (taxid < tax_at(lo) || taxid > tax_at(hi)) return 0;
    /* NCBI's binary search, kept as it is: its "last record" test below
       compares with the current upper bound */
    int32_t cur = (lo + hi) / 2, old = cur;
    for (;;) {
        int32_t c = tax_at(cur);
        if (taxid < c) hi = cur;
        else if (taxid > c) lo = cur;
        else break;
        cur = (lo + hi) / 2;
        if (cur == old) {
            if (taxid > c) cur++;
            break;
        }
        old = cur;
    }
    if (tax_at(cur) != taxid) return 0;
    if (in_index) *in_index = 1;
    uint32_t begin = off_at(cur), end;
    if (cur == hi) {
        end = (uint32_t)g_data.len;
        if (end < begin) {
            fprintf(stderr, "Error: Offset error at end of taxdb file.\n");
            return 0;
        }
    } else {
        end = off_at(cur + 1);
    }
    if (end < begin || end > g_data.len) return 0; /* a broken file */
    const char* p = (const char*)g_data.data + begin;
    const char* e = (const char*)g_data.data + end;
    if (!split(&p, e, &out->sci) || !split(&p, e, &out->common) ||
        !split(&p, e, &out->blast) || p == e)
        return 0;
    out->kingdom.p = p;
    out->kingdom.n = (size_t)(e - p);
    return 1;
}

int taxdb_valid_name(TaxStr s)
{
    return !(s.n == 1 && s.p[0] == '-') && !(s.n == 12 && !memcmp(s.p, "unclassified", 12));
}
