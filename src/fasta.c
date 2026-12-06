/* cblast: streaming FASTA reader
 *
 * Mirrors what NCBI's CFastaReader does for the inputs BLAST cares about:
 * '>' starts a record, ';' lines are comments, digits and whitespace inside
 * sequence lines are ignored and residues are upper-cased.
 */
#define _POSIX_C_SOURCE 200809L
#include "fasta.h"
#include "util.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

void fasta_open(FastaReader* r, const char* path)
{
    memset(r, 0, sizeof *r);
    if (strcmp(path, "-") == 0) {
        r->f = stdin;
        r->owns = 0;
    } else {
        r->f = fopen(path, "rb");
        if (!r->f) die("cannot open FASTA file '%s'", path);
        r->owns = 1;
    }
}

void fasta_close(FastaReader* r)
{
    if (r->owns && r->f) fclose(r->f);
    free(r->line);
    free(r->pending_defline);
    memset(r, 0, sizeof *r);
}

void fasta_record_free(FastaRecord* rec)
{
    free(rec->defline);
    free(rec->seq);
    memset(rec, 0, sizeof *rec);
}

static char* trim_defline(const char* s)
{
    size_t n = strlen(s);
    while (n > 0 && isspace((unsigned char)s[n - 1])) n--;
    return xstrndup(s, n);
}

static void append_residues(FastaRecord* rec, const char* s, int keep_case)
{
    for (; *s; s++) {
        unsigned char c = (unsigned char)*s;
        if (isspace(c) || isdigit(c)) continue;
        if (rec->len + 1 >= rec->cap) {
            rec->cap = rec->cap ? rec->cap * 2 : 1024;
            rec->seq = xrealloc(rec->seq, rec->cap);
        }
        rec->seq[rec->len++] = keep_case ? (char)c : (char)toupper(c);
    }
}

int fasta_next(FastaReader* r, FastaRecord* rec)
{
    free(rec->defline);
    rec->defline = NULL;
    rec->len = 0;
    if (!rec->seq) {
        rec->cap = 1024;
        rec->seq = xmalloc(rec->cap);
    }

    int have_record = 0;
    if (r->pending_defline) {
        rec->defline = r->pending_defline;
        r->pending_defline = NULL;
        have_record = 1;
    }
    if (r->at_eof) {
        if (have_record) {
            rec->seq[rec->len] = 0;
            r->recno++;
        }
        return have_record;
    }

    while (pf_getline(&r->line, &r->line_cap, r->f) >= 0) {
        char* ln = r->line;
        if (ln[0] == '>') {
            if (have_record) {
                r->pending_defline = trim_defline(ln + 1);
                rec->seq[rec->len] = 0;
                r->recno++;
                return 1;
            }
            rec->defline = trim_defline(ln + 1);
            have_record = 1;
            continue;
        }
        if (ln[0] == ';') continue;
        if (!have_record) {
            /* sequence data before any defline: an anonymous record */
            const char* p = ln;
            while (*p && isspace((unsigned char)*p)) p++;
            if (!*p) continue;
            rec->defline = xstrdup("");
            have_record = 1;
        }
        append_residues(rec, ln, r->keep_case);
    }
    r->at_eof = 1;
    if (have_record) {
        rec->seq[rec->len] = 0;
        r->recno++;
    }
    return have_record;
}
