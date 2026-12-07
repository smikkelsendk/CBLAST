/* cblast: streaming FASTA reader
 *
 * Mirrors what NCBI's CFastaReader does for the inputs BLAST cares about:
 * '>' starts a record; lines starting (after blanks) with '!', '#' or ';'
 * are comments, as is the rest of a line after ';'; digits and whitespace
 * inside sequence lines are ignored and residues are upper-cased.
 */
#define _POSIX_C_SOURCE 200809L
#include "fasta.h"
#include "gzip.h"
#include "util.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

enum { kChunk = 1 << 16 };

void fasta_open(FastaReader* r, const char* path)
{
    memset(r, 0, sizeof *r);
    r->path = path;
    if (strcmp(path, "-") == 0) {
        r->f = stdin;
        r->owns = 0;
    } else {
        r->f = fopen(path, "rb");
        if (!r->f) die("cannot open FASTA file '%s'", path);
        r->owns = 1;
    }
    r->buf = xmalloc(kChunk);
    r->len = fread(r->buf, 1, kChunk, r->f);
    const unsigned char* b = r->buf;
    if (r->len >= 2 && b[0] == 0x1f && b[1] == 0x8b) {
        r->gz = gz_open(r->f, path, r->buf, r->len);
        r->len = gz_read(r->gz, r->buf, kChunk);
    } else if (r->len >= 3 && b[0] == 'B' && b[1] == 'Z' && b[2] == 'h') {
        die("'%s' is bzip2-compressed, which cblast cannot read; decompress it first "
            "(bunzip2) or use gzip", path);
    } else if (r->len >= 4 && b[0] == 0x28 && b[1] == 0xb5 && b[2] == 0x2f && b[3] == 0xfd) {
        die("'%s' is zstd-compressed, which cblast cannot read; decompress it first "
            "(unzstd) or use gzip", path);
    } else if (r->len >= 6 && !memcmp(b, "\xfd" "7zXZ\0", 6)) {
        die("'%s' is xz-compressed, which cblast cannot read; decompress it first "
            "(unxz) or use gzip", path);
    }
    /* a UTF-8 byte order mark (Windows editors write one) */
    if (r->len >= 3 && r->buf[0] == 0xef && r->buf[1] == 0xbb && r->buf[2] == 0xbf)
        r->pos = 3;
}

void fasta_close(FastaReader* r)
{
    if (r->gz) gz_close(r->gz);
    if (r->owns && r->f) fclose(r->f);
    free(r->buf);
    free(r->line);
    free(r->pending_defline);
    memset(r, 0, sizeof *r);
}

static int refill(FastaReader* r)
{
    if (r->src_eof) return 0;
    r->pos = 0;
    r->len = r->gz ? gz_read(r->gz, r->buf, kChunk) : fread(r->buf, 1, kChunk, r->f);
    if (r->len == 0) r->src_eof = 1;
    return r->len > 0;
}

/* the next line without its end (LF, CRLF or CR); -1 at the end */
static long read_line(FastaReader* r)
{
    size_t n = 0;
    int any = 0;
    for (;;) {
        if (r->pos == r->len && !refill(r)) break;
        if (r->skip_lf) {
            r->skip_lf = 0;
            if (r->buf[r->pos] == '\n') {
                r->pos++;
                continue;
            }
        }
        any = 1;
        const unsigned char* start = r->buf + r->pos;
        size_t avail = r->len - r->pos, k = 0;
        while (k < avail && start[k] != '\n' && start[k] != '\r') k++;
        if (n + k + 1 > r->line_cap) {
            r->line_cap = (n + k + 1) * 2;
            r->line = xrealloc(r->line, r->line_cap);
        }
        memcpy(r->line + n, start, k);
        n += k;
        r->pos += k;
        if (k < avail) { /* line end */
            if (start[k] == '\r') r->skip_lf = 1;
            r->pos++;
            r->line[n] = 0;
            r->lineno++;
            return (long)n;
        }
    }
    if (!any) return -1;
    if (!r->line) r->line = xmalloc(1);
    r->line[n] = 0;
    r->lineno++;
    return (long)n;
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

/* CFastaReader keeps, for nucleotides, the IUPAC codes and '-'; for
   proteins, letters, '*' and '-'; anything else in a sequence line is
   dropped (with a warning), not replaced */
/* per alphabet and input byte: what append_residues does with it */
enum { CH_SKIP, CH_KEEP, CH_DROP, CH_STOP };
static unsigned char g_class[3][256];
static unsigned char g_upper[256];

static void init_classes(void)
{
    if (g_class[FASTA_ANY]['A']) return;
    for (int c = 0; c < 256; c++) {
        g_upper[c] = (unsigned char)(c < 128 ? toupper(c) : c);
        int nucl = c == '-' || (c < 128 && c && strchr("ACGTUMRWSYKVHDBN", toupper(c)));
        int prot = c == '-' || c == '*' || (c < 128 && isalpha(c));
        for (int a = 0; a < 3; a++) {
            unsigned char k;
            if (c == ';') k = CH_STOP; /* the rest of the line is a comment */
            else if (c < 128 && (isspace(c) || isdigit(c))) k = CH_SKIP;
            else if (a == FASTA_NUCL) k = nucl ? CH_KEEP : CH_DROP;
            else if (a == FASTA_PROT) k = prot ? CH_KEEP : CH_DROP;
            else k = CH_KEEP;
            g_class[a][c] = k;
        }
    }
}

static void append_residues(FastaReader* r, FastaRecord* rec, const char* s)
{
    init_classes();
    const unsigned char* cls = g_class[r->alphabet];
    size_t n = strlen(s);
    if (rec->len + n + 1 > rec->cap) {
        rec->cap = (rec->len + n + 1) * 2;
        rec->seq = xrealloc(rec->seq, rec->cap);
    }
    char* out = rec->seq + rec->len;
    for (const unsigned char* p = (const unsigned char*)s; *p; p++) {
        unsigned char k = cls[*p];
        if (k == CH_KEEP) *out++ = r->keep_case ? (char)*p : (char)g_upper[*p];
        else if (k == CH_DROP) rec->dropped++;
        else if (k == CH_STOP) break;
    }
    rec->len = (size_t)(out - rec->seq);
}

int fasta_next(FastaReader* r, FastaRecord* rec)
{
    free(rec->defline);
    rec->defline = NULL;
    rec->len = 0;
    rec->no_defline = 0;
    rec->dropped = 0;
    if (!rec->seq) {
        rec->cap = 1024;
        rec->seq = xmalloc(rec->cap);
    }

    int have_record = 0;
    if (r->pending_defline) {
        rec->defline = r->pending_defline;
        rec->lineno = r->pending_lineno;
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

    while (read_line(r) >= 0) {
        char* ln = r->line;
        if (ln[0] == '>') {
            if (have_record) {
                r->pending_defline = trim_defline(ln + 1);
                r->pending_lineno = r->lineno;
                rec->seq[rec->len] = 0;
                r->recno++;
                return 1;
            }
            rec->defline = trim_defline(ln + 1);
            rec->lineno = r->lineno;
            have_record = 1;
            continue;
        }
        /* CFastaReader: a line whose first non-blank character is '!', '#'
           or ';' is a comment */
        const char* p = ln;
        while (*p && isspace((unsigned char)*p)) p++;
        if (*p == '!' || *p == '#' || *p == ';') continue;
        if (!have_record) {
            /* sequence data before any defline: an anonymous record */
            if (!*p) continue;
            rec->defline = xstrdup("");
            rec->no_defline = 1;
            rec->lineno = r->lineno;
            have_record = 1;
        }
        append_residues(r, rec, ln);
    }
    r->at_eof = 1;
    if (have_record) {
        rec->seq[rec->len] = 0;
        r->recno++;
    }
    return have_record;
}
