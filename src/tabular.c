/* cblast: tabular output (-outfmt 6, 7, 10), and what all output
 * formats share: the formatter state, subject loading and alignment strings
 *
 * Follows NCBI's CBlastFormatterInfo (objtools/align_format/tabular.cpp):
 * identities and positives are counted on the aligned letter strings,
 * minus-strand blastn alignments are shown with the query on the plus
 * strand, translated coordinates are reported in nucleotides, and numbers
 * are printed with the same formats.
 */
#define _POSIX_C_SOURCE 200809L
#include "format_int.h"
#include "seqid.h"
#include "util.h"
#include "gencode.h"
#include "taxdb.h"

#include <algo/blast/core/blast_encoding.h>
#include <algo/blast/core/blast_util.h>
#include <util/tables/raw_scoremat.h>

#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef enum {
    F_QSEQID, F_QGI, F_QACC, F_QACCVER, F_QLEN, F_SSEQID, F_SALLSEQID, F_SGI,
    F_SALLGI, F_SACC, F_SACCVER, F_SALLACC, F_SLEN, F_QSTART, F_QEND, F_SSTART,
    F_SEND, F_QSEQ, F_SSEQ, F_EVALUE, F_BITSCORE, F_SCORE, F_LENGTH, F_PIDENT,
    F_NIDENT, F_MISMATCH, F_POSITIVE, F_GAPOPEN, F_GAPS, F_PPOS, F_FRAMES,
    F_QFRAME, F_SFRAME, F_BTOP, F_STAXID, F_SSCINAME, F_SCOMNAME, F_SBLASTNAME,
    F_SSKINGDOM, F_STAXIDS, F_SSCINAMES, F_SCOMNAMES, F_SBLASTNAMES,
    F_SSKINGDOMS, F_STITLE, F_SALLTITLES, F_SSTRAND, F_QCOVS, F_QCOVHSP,
    F_QCOVUS, F_COUNT
} Field;

static const struct {
    const char* name;
    const char* header;
} kFields[F_COUNT] = {
    {"qseqid", "query id"}, {"qgi", "query gi"}, {"qacc", "query acc."},
    {"qaccver", "query acc.ver"}, {"qlen", "query length"}, {"sseqid", "subject id"},
    {"sallseqid", "subject ids"}, {"sgi", "subject gi"}, {"sallgi", "subject gis"},
    {"sacc", "subject acc."}, {"saccver", "subject acc.ver"}, {"sallacc", "subject accs."},
    {"slen", "subject length"}, {"qstart", "q. start"}, {"qend", "q. end"},
    {"sstart", "s. start"}, {"send", "s. end"}, {"qseq", "query seq"},
    {"sseq", "subject seq"}, {"evalue", "evalue"}, {"bitscore", "bit score"},
    {"score", "score"}, {"length", "alignment length"}, {"pident", "% identity"},
    {"nident", "identical"}, {"mismatch", "mismatches"}, {"positive", "positives"},
    {"gapopen", "gap opens"}, {"gaps", "gaps"}, {"ppos", "% positives"},
    {"frames", "query/sbjct frames"}, {"qframe", "query frame"},
    {"sframe", "sbjct frame"}, {"btop", "BTOP"}, {"staxid", "subject tax id"},
    {"ssciname", "subject sci name"}, {"scomname", "subject com names"},
    {"sblastname", "subject blast name"}, {"sskingdom", "subject super kingdom"},
    {"staxids", "subject tax ids"}, {"sscinames", "subject sci names"},
    {"scomnames", "subject com names"}, {"sblastnames", "subject blast names"},
    {"sskingdoms", "subject super kingdoms"}, {"stitle", "subject title"},
    {"salltitles", "subject titles"}, {"sstrand", "subject strand"},
    {"qcovs", "% query coverage per subject"}, {"qcovhsp", "% query coverage per hsp"},
    {"qcovus", "% query coverage per uniq subject"},
};

static const Field kStd[] = {F_QACCVER, F_SACCVER, F_PIDENT, F_LENGTH, F_MISMATCH,
                             F_GAPOPEN, F_QSTART, F_QEND, F_SSTART, F_SEND,
                             F_EVALUE, F_BITSCORE};


static void init_complement(void);

void fmt_clear_query_cache(Formatter* t)
{
    for (int i = 0; i < 7; i++) {
        free(t->cache_frames[i]);
        t->cache_frames[i] = NULL;
    }
    t->cache_qidx = -1;
}

static void add_field(Formatter* t, Field f)
{
    t->fields = xrealloc(t->fields, (size_t)(t->nfields + 1) * sizeof *t->fields);
    t->fields[t->nfields++] = (int)f;
}

/* CAlignFormatUtil::GetAsciiProteinMatrix */
static void build_codon_table(const char* ncbieaa, char* tab);

static void init_matrix(Formatter* t, const char* name)
{
    for (int i = 0; i < 128; i++)
        for (int j = 0; j < 128; j++) t->matrix[i][j] = -1000;
    t->have_matrix = 0;
    if (!name) return;
    const SNCBIPackedScoreMatrix* pm = NCBISM_GetStandardMatrix(name);
    if (!pm) return;
    SNCBIFullScoreMatrix* fm = xmalloc(sizeof *fm);
    NCBISM_Unpack(pm, fm);
    static const char kSym[] = "ARNDCQEGHILKMFPSTWYVBZX";
    for (const char* a = kSym; *a; a++)
        for (const char* b = kSym; *b; b++)
            t->matrix[(int)*a][(int)*b] = fm->s[(int)*a][(int)*b];
    for (const char* a = kSym; *a; a++) t->matrix[(int)*a]['*'] = t->matrix['*'][(int)*a] = -4;
    t->matrix['*']['*'] = 1;
    t->matrix['U']['U'] = t->matrix['U']['C'] = t->matrix['C']['U'] = t->matrix['C']['C'];
    for (int i = 0; i < 128; i++)
        for (int j = 0; j < 128; j++) t->xml_matrix[i][j] = fm->s[i][j];
    free(fm);
    t->have_matrix = 1;
}

Formatter* formatter_new(const char* spec, FILE* out, const SearchInfo* info)
{
    Formatter* t = xcalloc(1, sizeof *t);
    t->cache_qidx = -1;
    init_complement();
    t->out = out;
    t->info = *info;
    char* s = xstrdup(spec);
    char* save = NULL;
    char* tok = strtok_r(s, " \t", &save);
    if (tok && (!strcmp(tok, "0") || !strcmp(tok, "5") || !strcmp(tok, "15"))) {
        /* field names after a non-tabular format are ignored, as by NCBI */
        t->kind = !strcmp(tok, "0") ? FMT_REPORT : !strcmp(tok, "5") ? FMT_XML : FMT_JSON;
        t->fmt = atoi(tok);
        t->need_seq = 1;
        free(s);
        goto done;
    }
    if (!tok || (strcmp(tok, "6") && strcmp(tok, "7") && strcmp(tok, "10"))) {
        fprintf(stderr, "%s: error: supported output formats: -outfmt 0 (pairwise), "
                        "5 (XML), 15 (JSON), and 6, 7 or 10 (tabular, optionally followed by "
                        "field names)\n", g_progname);
        free(s);
        free(t);
        return NULL;
    }
    t->kind = FMT_TABULAR;
    t->fmt = atoi(tok);
    t->sep = t->fmt == 10 ? ',' : '\t';
    while ((tok = strtok_r(NULL, " \t", &save))) {
        if (!strcmp(tok, "std")) {
            for (size_t i = 0; i < sizeof kStd / sizeof kStd[0]; i++) add_field(t, kStd[i]);
            continue;
        }
        int found = -1;
        for (int f = 0; f < F_COUNT; f++)
            if (!strcmp(tok, kFields[f].name)) found = f;
        if (found < 0) {
            fprintf(stderr, "%s: error: unknown output field '%s'\n", g_progname, tok);
            free(s);
            free(t->fields);
            free(t);
            return NULL;
        }
        add_field(t, (Field)found);
    }
    free(s);
    if (t->nfields == 0)
        for (size_t i = 0; i < sizeof kStd / sizeof kStd[0]; i++) add_field(t, kStd[i]);
    for (int i = 0; i < t->nfields; i++) {
        switch (t->fields[i]) {
        case F_QSEQ: case F_SSEQ: case F_LENGTH: case F_PIDENT: case F_NIDENT:
        case F_MISMATCH: case F_POSITIVE: case F_GAPOPEN: case F_GAPS: case F_PPOS:
        case F_BTOP: case F_QCOVUS:
            t->need_seq = 1;
            break;
        default:
            break;
        }
    }
done:
    taxdb_found(); /* looked up once, before any thread formats */
    init_matrix(t, info->matrix);
    build_codon_table(gencode_ncbieaa(info->query_gencode), t->qcodon);
    /* (also for -subject, which the engine translates with genetic code 1:
       NCBI's formatter shows -db_gencode translations) */
    build_codon_table(gencode_ncbieaa(info->db_gencode), t->scodon);
    return t;
}

void formatter_free(Formatter* t)
{
    if (!t) return;
    fmt_clear_query_cache(t);
    free(t->fields);
    free(t);
}

/* ------------------------------------------------------------------ */
/* number formatting (CBlastFormatterInfo / CAlignFormatUtil)            */
/* ------------------------------------------------------------------ */

static void fmt_evalue(double e, char* buf, size_t n)
{
    if (e < 1.0e-180) snprintf(buf, n, "0.0");
    else if (e < 0.0009) {
        /* NStr::DoubleToString(e, 2, fDoubleScientific) */
        snprintf(buf, n, "%.2e", e);
    } else if (e < 0.1) snprintf(buf, n, "%4.3lf", e);
    else if (e < 1.0) snprintf(buf, n, "%3.2lf", e);
    else if (e < 10.0) snprintf(buf, n, "%2.1lf", e);
    else snprintf(buf, n, "%2.0lf", e);
}

static void fmt_bits(double b, char* buf, size_t n)
{
    if (b > 99999.0) snprintf(buf, n, "%5.3le", b);
    else if (b > 99.9) snprintf(buf, n, "%3.0ld", (long)b);
    else snprintf(buf, n, "%4.1lf", b);
}

/* ------------------------------------------------------------------ */
/* subject information                                                 */
/* ------------------------------------------------------------------ */


static int frame_index(int frame) { return frame > 0 ? frame - 1 : 2 - frame; }

static unsigned char complement4na(unsigned char c)
{
    return (unsigned char)(((c & 1) << 3) | ((c & 2) << 1) | ((c & 4) >> 1) | ((c & 8) >> 3));
}

/* translate codons [c0, c1) of a subject frame */
static char* translate_codons(const Subject* s, int frame, int c0, int c1, const char* codons)
{
    int a = (frame > 0 ? frame : -frame) - 1;
    char* out = xmalloc((size_t)(c1 - c0) + 1);
    const unsigned char* na = s->na;
    for (int c = c0; c < c1; c++) {
        int m = a + 3 * c; /* codon start on the frame's strand */
        unsigned char x0, x1, x2;
        if (frame > 0) {
            int p = m - s->nbase;
            x0 = na[p], x1 = na[p + 1], x2 = na[p + 2];
        } else {
            int p = s->len - 1 - m - s->nbase;
            x0 = complement4na(na[p]), x1 = complement4na(na[p - 1]),
            x2 = complement4na(na[p - 2]);
        }
        out[c - c0] = codons[((x0 & 15) << 8) | ((x1 & 15) << 4) | (x2 & 15)];
    }
    out[c1 - c0] = 0;
    return out;
}

void fmt_subject_load(Formatter* t, Subject* s, int oid)
{
    memset(s, 0, sizeof *s);
    s->oid = oid;
    s->ok = blastdb_deflines(t->info.db, oid, &s->ds) == 0;
    s->len = blastdb_seq_length(t->info.db, oid);
}

/* Decode the subject letters one HSP covers; *sl, *sbase are set so that
   (*sl)[i - *sbase] is letter i of the HSP's subject frame. */
static void subject_span(Formatter* t, Subject* s, const BlastHSP* h, const char** sl, int* sbase)
{
    const BlastDb* db = t->info.db;
    int lo = h->subject.offset, hi = h->subject.end;
    if (Blast_SubjectIsTranslated(t->info.ptype)) {
        int f = h->subject.frame, k = frame_index(f), a = (f > 0 ? f : -f) - 1;
        int m0 = a + 3 * lo, m1 = a + 3 * hi;
        int p0 = f > 0 ? m0 : s->len - m1, p1 = f > 0 ? m1 : s->len - m0;
        if (p0 < 0) p0 = 0;
        if (p1 > s->len) p1 = s->len;
        free(s->na);
        s->na = xmalloc((size_t)(p1 > p0 ? p1 - p0 : 0) + 1);
        s->nbase = p0;
        if (p1 > p0) blastdb_nucl_range(db, s->oid, p0, p1, 0, s->na);
        free(s->frames[k]);
        s->frames[k] = translate_codons(s, f, lo, hi, t->scodon);
        *sl = s->frames[k];
        *sbase = lo;
        return;
    }
    if (lo < 0) lo = 0;
    if (hi > s->len) hi = s->len;
    int n = hi > lo ? hi - lo : 0;
    free(s->letters);
    s->letters = xmalloc((size_t)n + 1);
    if (db->is_prot) {
        const unsigned char* p;
        blastdb_raw_sequence(db, s->oid, &p);
        for (int i = 0; i < n; i++) s->letters[i] = NCBISTDAA_TO_AMINOACID[p[lo + i]];
    } else if (n) {
        unsigned char* na = xmalloc((size_t)n);
        blastdb_nucl_range(db, s->oid, lo, hi, 0, na);
        for (int i = 0; i < n; i++) s->letters[i] = NCBI4NA_TO_IUPACNA[na[i]];
        free(na);
    }
    s->letters[n] = 0;
    *sl = s->letters;
    *sbase = lo;
}

void fmt_subject_free(Subject* s)
{
    if (s->ok) defline_set_free(&s->ds);
    free(s->letters);
    free(s->na);
    for (int i = 0; i < 6; i++) free(s->frames[i]);
}

/* Codon table over ncbi4na triplets, as CTrans_table builds it for the
   formatter (not the BLAST engine): an ambiguous codon translates to the
   amino acid all its expansions agree on, B/Z/J for Asx/Glx/Xle, else X. */
static void build_codon_table(const char* ncbieaa, char* tab)
{
    static const int kExp[4] = {1, 2, 4, 8};        /* A C G T */
    static const int kIdx[9] = {0, 2, 1, 0, 3, 0, 0, 0, 0}; /* TCAG order */
    for (int i = 0; i < 4096; i++) tab[i] = 'X';
    if (!ncbieaa) return;
    for (int i = 1; i < 16; i++)
        for (int j = 1; j < 16; j++)
            for (int k = 1; k < 16; k++) {
                char aa = 0;
                for (int p = 0; p < 4; p++) {
                    if (!(kExp[p] & i)) continue;
                    for (int q = 0; q < 4; q++) {
                        if (!(kExp[q] & j)) continue;
                        for (int r = 0; r < 4; r++) {
                            if (!(kExp[r] & k)) continue;
                            char ch = ncbieaa[16 * kIdx[kExp[p]] + 4 * kIdx[kExp[q]] + kIdx[kExp[r]]];
                            if (!aa) aa = ch;
                            else if (aa != ch) {
                                if ((aa == 'B' || aa == 'D' || aa == 'N') && (ch == 'D' || ch == 'N')) aa = 'B';
                                else if ((aa == 'Z' || aa == 'E' || aa == 'Q') && (ch == 'E' || ch == 'Q')) aa = 'Z';
                                else if ((aa == 'J' || aa == 'I' || aa == 'L') && (ch == 'I' || ch == 'L')) aa = 'J';
                                else aa = 'X';
                            }
                        }
                    }
                }
                tab[(i << 8) | (j << 4) | k] = aa ? aa : 'X';
            }
}

/* translate a ncbi4na [S][plus][S][minus][S] buffer in one frame (queries) */
static char* translate_frame(const unsigned char* na4, int len, int frame,
                             const char* codons, int* out_len)
{
    const unsigned char* src = frame > 0 ? na4 + 1 : na4 + len + 2;
    int off = (frame > 0 ? frame : -frame) - 1;
    int n = len > off ? (len - off) / 3 : 0;
    char* s = xmalloc((size_t)n + 1);
    for (int c = 0; c < n; c++) {
        const unsigned char* x = src + off + 3 * c;
        s[c] = codons[((x[0] & 15) << 8) | ((x[1] & 15) << 4) | (x[2] & 15)];
    }
    s[n] = 0;
    *out_len = n;
    return s;
}

/* ------------------------------------------------------------------ */
/* id formatting                                                       */
/* ------------------------------------------------------------------ */

const Defline* fmt_first_defline(const Subject* s)
{
    return (s->ok && s->ds.n > 0) ? &s->ds.lines[0] : NULL;
}

/* is this a database built without -parse_seqids? */
int fmt_is_ord_id_line(const Defline* d)
{
    return d && d->nids == 1 && seqid_is_bl_ord_id(&d->ids[0]);
}

static void first_word(const char* title, Buf* out)
{
    if (!title) return;
    size_t n = 0;
    while (title[n] && !isspace((unsigned char)title[n])) n++;
    buf_put(out, title, n);
}

/* the id of a -subject sequence: the first word of its title, else its
   local id Subject_<n>. unnamed: a protein without a defline, whose title
   is "unnamed protein product" (CDeflineGenerator), except in sallseqid */
void fmt_bl2seq_id(const Defline* d, int unnamed, Buf* out)
{
    if (d->title && *d->title) first_word(d->title, out);
    else if (unnamed) buf_put(out, "unnamed", 7);
    else buf_put(out, d->ids[0].str, strlen(d->ids[0].str));
}

/* CBlastFormatterInfo: the "seqid" of a defline: gi|N| + best id */
static void defline_seqid(const Defline* d, int unnamed, Buf* out)
{
    if (d->bl2seq) {
        fmt_bl2seq_id(d, unnamed, out);
        return;
    }
    if (fmt_is_ord_id_line(d)) {
        first_word(d->title, out);
        return;
    }
    int gi = seqid_gi_index(d->ids, d->nids);
    int best = seqid_best_index(d->ids, d->nids);
    if (gi >= 0 && best != gi) {
        char tmp[40];
        snprintf(tmp, sizeof tmp, "gi|%lld|", (long long)d->ids[gi].num);
        buf_put(out, tmp, strlen(tmp));
    }
    if (best < 0) return;
    if (d->ids[best].type == SID_LOCAL)
        seqid_label_content(&d->ids[best], 1, out);
    else
        seqid_fasta_string(&d->ids[best], out);
}

static void defline_acc(const Defline* d, int with_version, int unnamed, Buf* out)
{
    if (d->bl2seq) {
        fmt_bl2seq_id(d, unnamed, out);
        return;
    }
    if (fmt_is_ord_id_line(d)) {
        first_word(d->title, out);
        return;
    }
    int best = seqid_best_index(d->ids, d->nids);
    if (best >= 0) seqid_label_content(&d->ids[best], with_version, out);
}

static long long defline_gi(const Defline* d)
{
    int gi = d ? seqid_gi_index(d->ids, d->nids) : -1;
    return gi >= 0 ? (long long)d->ids[gi].num : 0;
}

/* ------------------------------------------------------------------ */
/* alignment                                                           */
/* ------------------------------------------------------------------ */


static unsigned char kComplement[256];

static void init_complement(void)
{
    static const char from[] = "ACGTRYKMSWBDHVN-";
    static const char to[] = "TGCAYRMKSWVHDBN-";
    for (int i = 0; i < 256; i++) kComplement[i] = (unsigned char)i;
    for (int i = 0; from[i]; i++) kComplement[(unsigned char)from[i]] = (unsigned char)to[i];
}

static char iupac_complement(char c) { return (char)kComplement[(unsigned char)c]; }

/* the query's letters on the given strand/frame (cached per query) */
static const char* query_letters(Formatter* t, const Query* q, int qidx, Program prog, int qframe)
{
    if (t->cache_qidx != qidx) {
        fmt_clear_query_cache(t);
        t->cache_qidx = qidx;
    }
    int qlen = q->len;
    if (prog == P_BLASTN) {
        if (qframe >= 0) return q->seq;
        if (!t->cache_frames[6]) {
            char* rc = xmalloc((size_t)qlen + 1);
            for (int i = 0; i < qlen; i++) rc[i] = iupac_complement(q->seq[qlen - 1 - i]);
            rc[qlen] = 0;
            t->cache_frames[6] = rc;
        }
        return t->cache_frames[6];
    }
    if (prog != P_BLASTX && prog != P_TBLASTX) return q->seq;
    int k = frame_index(qframe);
    if (!t->cache_frames[k]) {
        unsigned char* na = xmalloc((size_t)2 * qlen + 3);
        na[0] = na[qlen + 1] = na[2 * qlen + 2] = 0xF;
        for (int i = 0; i < qlen; i++) {
            unsigned char c = IUPACNA_TO_NCBI4NA[(unsigned char)q->seq[i]];
            if (!c) c = 0xF;
            na[1 + i] = c;
            na[qlen + 2 + (qlen - 1 - i)] =
                (unsigned char)(((c & 1) << 3) | ((c & 2) << 1) | ((c & 4) >> 1) | ((c & 8) >> 3));
        }
        int n;
        t->cache_frames[k] = translate_frame(na, qlen, qframe, t->qcodon, &n);
        free(na);
    }
    return t->cache_frames[k];
}

void fmt_build_alignment(Formatter* t, const QueryBatch* b, int qidx, const BlastHSP* h,
                            Subject* s, Aln* a)
{
    Program prog = t->info.program;
    const Query* q = &b->queries[qidx];
    int qlen = q->len;
    int qframe = h->query.frame, sframe = h->subject.frame;
    a->q.len = a->s.len = a->btop.len = 0;

    /* coordinates */
    if (prog == P_BLASTX || prog == P_TBLASTX) {
        int f = qframe, k = f > 0 ? f : -f;
        if (f > 0) {
            a->qstart = 3 * h->query.offset + f;
            a->qend = 3 * h->query.end + f - 1;
        } else {
            a->qstart = qlen - 3 * h->query.offset - k + 1;
            a->qend = qlen - 3 * h->query.end - k + 2;
        }
    } else if (prog == P_BLASTN && qframe < 0) {
        a->qstart = qlen - h->query.end + 1;
        a->qend = qlen - h->query.offset;
    } else {
        a->qstart = h->query.offset + 1;
        a->qend = h->query.end;
    }
    if (prog == P_TBLASTN || prog == P_TBLASTX) {
        int f = sframe, k = f > 0 ? f : -f, slen = s->len;
        if (f > 0) {
            a->sstart = 3 * h->subject.offset + f;
            a->send = 3 * h->subject.end + f - 1;
        } else {
            a->sstart = slen - 3 * h->subject.offset - k + 1;
            a->send = slen - 3 * h->subject.end - k + 2;
        }
    } else if (prog == P_BLASTN && qframe < 0) {
        a->sstart = h->subject.end;
        a->send = h->subject.offset + 1;
    } else {
        a->sstart = h->subject.offset + 1;
        a->send = h->subject.end;
    }
    /* the untranslated side of a translated search has frame 0 */
    if (prog == P_BLASTX || prog == P_TBLASTX) a->qframe = qframe;
    else a->qframe = prog == P_TBLASTN ? 0 : 1;
    if (prog == P_TBLASTN || prog == P_TBLASTX) a->sframe = sframe;
    else if (prog == P_BLASTX) a->sframe = 0;
    else a->sframe = (a->sstart > a->send) ? -1 : 1;

    if (!t->need_seq) return;

    /* letters of the query and subject in alignment coordinates */
    const char* ql = query_letters(t, q, qidx, prog, qframe);
    const char* sl; /* sl[i - sbase] is subject letter i */
    int sbase;
    subject_span(t, s, h, &sl, &sbase);

    int qi = h->query.offset, si = h->subject.offset;
    if (h->gap_info) {
        const GapEditScript* e = h->gap_info;
        size_t total = 0;
        for (int k = 0; k < e->size; k++)
            if (e->num[k] > 0) total += (size_t)e->num[k];
        buf_reserve(&a->q, total);
        buf_reserve(&a->s, total);
        unsigned char *qd = a->q.data, *sd = a->s.data;
        size_t n = 0;
        for (int k = 0; k < e->size; k++) {
            int r = e->num[k];
            if (r <= 0) continue;
            switch (e->op_type[k]) {
            case eGapAlignSub:
                memcpy(qd + n, ql + qi, (size_t)r);
                memcpy(sd + n, sl + (si - sbase), (size_t)r);
                qi += r;
                si += r;
                break;
            case eGapAlignDel:
                memset(qd + n, '-', (size_t)r);
                memcpy(sd + n, sl + (si - sbase), (size_t)r);
                si += r;
                break;
            case eGapAlignIns:
                memcpy(qd + n, ql + qi, (size_t)r);
                memset(sd + n, '-', (size_t)r);
                qi += r;
                break;
            default: /* out-of-frame ops are not used */
                continue;
            }
            n += (size_t)r;
        }
        a->q.len = a->s.len = n;
    } else {
        int n = h->query.end - h->query.offset;
        if (n > 0) {
            buf_put(&a->q, ql + qi, (size_t)n);
            buf_put(&a->s, sl + (si - sbase), (size_t)n);
        }
    }
    /* minus-strand blastn: show the query on the plus strand */
    if (prog == P_BLASTN && qframe < 0) {
        size_t n = a->q.len;
        for (size_t i = 0; i < n / 2; i++) {
            char x = (char)a->q.data[i];
            a->q.data[i] = a->q.data[n - 1 - i];
            a->q.data[n - 1 - i] = (unsigned char)x;
            x = (char)a->s.data[i];
            a->s.data[i] = a->s.data[n - 1 - i];
            a->s.data[n - 1 - i] = (unsigned char)x;
        }
        for (size_t i = 0; i < n; i++) {
            a->q.data[i] = (unsigned char)iupac_complement((char)a->q.data[i]);
            a->s.data[i] = (unsigned char)iupac_complement((char)a->s.data[i]);
        }
    }

    /* counts and BTOP */
    a->length = (int)a->q.len;
    a->ident = a->positives = a->gaps = a->gapopens = 0;
    int run = 0, prev_gap = 0; /* 0 none, 1 gap in query, 2 gap in subject */
    for (int i = 0; i < a->length; i++) {
        char c1 = (char)a->q.data[i], c2 = (char)a->s.data[i];
        int g = c1 == '-' ? 1 : (c2 == '-' ? 2 : 0);
        if (g) {
            a->gaps++;
            if (g != prev_gap) a->gapopens++;
        }
        prev_gap = g;
        if (c1 == c2) {
            a->ident++;
            a->positives++;
            run++;
        } else {
            if (run) {
                char tmp[16];
                snprintf(tmp, sizeof tmp, "%d", run);
                buf_put(&a->btop, tmp, strlen(tmp));
                run = 0;
            }
            buf_putc(&a->btop, c1);
            buf_putc(&a->btop, c2);
            if (t->have_matrix && (unsigned char)c1 < 128 && (unsigned char)c2 < 128 &&
                t->matrix[(int)c1][(int)c2] > 0)
                a->positives++;
        }
    }
    if (run) {
        char tmp[16];
        snprintf(tmp, sizeof tmp, "%d", run);
        buf_put(&a->btop, tmp, strlen(tmp));
    }
}

/* ------------------------------------------------------------------ */
/* output                                                              */
/* ------------------------------------------------------------------ */

static void put_str(Buf* line, const char* s) { buf_put(line, s, strlen(s)); }

static void put_int(Buf* line, long long v)
{
    char tmp[32];
    snprintf(tmp, sizeof tmp, "%lld", v);
    put_str(line, tmp);
}

static void put_buf(Buf* line, const Buf* b) { buf_put(line, b->data, b->len); }

/* ------------------------------------------------------------------ */
/* taxonomy names (CBlastTabularInfo::x_SetTaxInfo, x_SetTaxInfoAll)    */
/* ------------------------------------------------------------------ */

static int has_field(const Formatter* t, Field f)
{
    for (int i = 0; i < t->nfields; i++)
        if (t->fields[i] == f) return 1;
    return 0;
}

/* NStr::Quote(s) for -outfmt 10: "" stays empty */
static void put_quoted(Buf* line, const char* p, size_t n, int csv)
{
    if (!csv || !n) {
        buf_put(line, p, n);
        return;
    }
    buf_putc(line, '"');
    for (size_t i = 0; i < n; i++) {
        if (p[i] == '"' || p[i] == '\\') buf_putc(line, '\\');
        buf_putc(line, (unsigned char)p[i]);
    }
    buf_putc(line, '"');
}

static const TaxStr kNA = {"N/A", 3};

/* staxid, ssciname, scomname, sblastname, sskingdom: the first nonzero
   taxid of the subject's deflines. On a failed lookup the names are "N/A"
   fillers when staxids is shown, else empty; empty prints N/A. */
static void tax_single(const Formatter* t, const Subject* s, int field, Buf* line)
{
    int64_t tx = 0;
    for (int i = 0; s->ok && i < s->ds.n && !tx; i++) tx = s->ds.lines[i].taxid;
    TaxStr v = {"", 0};
    if (tx) {
        TaxNames nm;
        if (taxdb_lookup(tx, &nm, NULL)) {
            switch (field) {
            case F_SSCINAME: v = nm.sci; break;
            case F_SCOMNAME: v = nm.common; break;
            case F_SBLASTNAME: if (taxdb_valid_name(nm.blast)) v = nm.blast; break;
            default: if (taxdb_valid_name(nm.kingdom)) v = nm.kingdom; break;
            }
        } else if (has_field(t, F_STAXIDS) && (field == F_SSCINAME || field == F_SCOMNAME)) {
            v = kNA;
        }
    }
    if (!v.n) put_str(line, "N/A");
    else put_quoted(line, v.p, v.n, t->fmt == 10 && field != F_SSKINGDOM);
}

static int taxstr_cmp(const void* a, const void* b)
{
    const TaxStr *x = a, *y = b;
    int c = memcmp(x->p, y->p, x->n < y->n ? x->n : y->n);
    return c ? c : (x->n > y->n) - (x->n < y->n);
}

/* sscinames, scomnames (one name per taxid, in taxid order), sblastnames,
   sskingdoms (sorted sets of the valid names) for the sorted set of the
   taxids of all deflines */
static void tax_all(const Formatter* t, const Subject* s, int field, Buf* line)
{
    int n = s->ok ? s->ds.n : 0, nv = 0;
    TaxStr* v = xmalloc((size_t)(n + 1) * sizeof *v);
    int64_t prev = -1;
    int fill = has_field(t, F_STAXIDS);
    for (;;) {
        int64_t next = -1;
        for (int i = 0; i < n; i++) {
            if (!s->ds.lines[i].has_taxid) continue;
            int64_t x = s->ds.lines[i].taxid;
            if (x > prev && (next < 0 || x < next)) next = x;
        }
        if (next < 0) break;
        prev = next;
        TaxNames nm;
        if (taxdb_lookup(next, &nm, NULL)) {
            TaxStr x = field == F_SSCINAMES ? nm.sci : field == F_SCOMNAMES ? nm.common
                     : field == F_SBLASTNAMES ? nm.blast : nm.kingdom;
            if ((field != F_SBLASTNAMES && field != F_SSKINGDOMS) || taxdb_valid_name(x))
                v[nv++] = x;
        } else if (fill && (field == F_SSCINAMES || field == F_SCOMNAMES)) {
            v[nv++] = kNA;
        }
    }
    if (field == F_SBLASTNAMES || field == F_SSKINGDOMS) {
        cb_qsort(v, (size_t)nv, sizeof *v, taxstr_cmp);
        int u = 0;
        for (int i = 0; i < nv; i++)
            if (!u || taxstr_cmp(&v[u - 1], &v[i])) v[u++] = v[i];
        nv = u;
    }
    Buf joined = {0};
    if (!nv) buf_put(&joined, "N/A", 3);
    for (int i = 0; i < nv; i++) {
        if (i) buf_putc(&joined, ';');
        buf_put(&joined, v[i].p, v[i].n);
    }
    put_quoted(line, (const char*)joined.data, joined.len,
               t->fmt == 10 && field != F_SSKINGDOMS);
    buf_free(&joined);
    free(v);
}

/* the warning CBlastTabularInfo's constructor prints (x_CheckTaxDB): once
   per query and for the -outfmt 7 footer */
static void tax_warning(const Formatter* t)
{
    if ((has_field(t, F_SSCINAMES) || has_field(t, F_SCOMNAMES) ||
         has_field(t, F_SBLASTNAMES) || has_field(t, F_SSKINGDOMS)) && !taxdb_found())
        fprintf(stderr, "Warning: [%s] Taxonomy name lookup from taxid requires installation "
                        "of taxdb database with ftp://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz\n",
                fmt_warn_tag(t));
}

/* query coverage of all HSPs of one subject (union of query ranges) */
static int subject_coverage(const BlastHSPList* hl, const QueryBatch* b, int qidx,
                            Formatter* t, Subject* s)
{
    int n = hl->hspcnt;
    int (*r)[2] = xmalloc((size_t)n * sizeof *r);
    Aln a;
    memset(&a, 0, sizeof a);
    int save = t->need_seq;
    t->need_seq = 0;
    for (int i = 0; i < n; i++) {
        fmt_build_alignment(t, b, qidx, hl->hsp_array[i], s, &a);
        int lo = a.qstart < a.qend ? a.qstart : a.qend;
        int hi = a.qstart < a.qend ? a.qend : a.qstart;
        r[i][0] = lo;
        r[i][1] = hi;
    }
    t->need_seq = save;
    /* sort and merge */
    for (int i = 1; i < n; i++) {
        int x0 = r[i][0], x1 = r[i][1], j = i - 1;
        while (j >= 0 && r[j][0] > x0) {
            r[j + 1][0] = r[j][0];
            r[j + 1][1] = r[j][1];
            j--;
        }
        r[j + 1][0] = x0;
        r[j + 1][1] = x1;
    }
    long covered = 0;
    int cur0 = 0, cur1 = -1;
    for (int i = 0; i < n; i++) {
        if (r[i][0] > cur1 + 1 || cur1 < 0) {
            if (cur1 >= 0) covered += cur1 - cur0 + 1;
            cur0 = r[i][0];
            cur1 = r[i][1];
        } else if (r[i][1] > cur1) {
            cur1 = r[i][1];
        }
    }
    if (cur1 >= 0) covered += cur1 - cur0 + 1;
    free(r);
    int qlen = b->queries[qidx].len;
    if (!covered || qlen <= 0) return -1;
    double pct = 100.0 * (double)covered / (double)qlen;
    if (pct < 99) pct += 0.5;
    return (int)pct;
}

/* qcovus: query coverage per unique subject, as NCBI computes it
   (CAlignFormatUtil::GetUniqSeqCoverage): the HSPs of a subject are taken in
   order, and each adds the query positions aligned to the part of its subject
   range that earlier HSPs did not cover. The range sets follow NCBI's
   CRangeCollection<TSeqPos> operation for operation, unsigned arithmetic
   included, so that even its corner cases give the same numbers. */
typedef struct { uint32_t from, to_open; } URange;
typedef struct { URange* r; int n, cap; } URangeSet;

static void urs_insert(URangeSet* c, int at, URange x)
{
    if (c->n == c->cap) {
        c->cap = c->cap ? c->cap * 2 : 8;
        c->r = xrealloc(c->r, (size_t)c->cap * sizeof *c->r);
    }
    memmove(c->r + at + 1, c->r + at, (size_t)(c->n - at) * sizeof *c->r);
    c->r[at] = x;
    c->n++;
}
static void urs_erase(URangeSet* c, int from, int to)
{
    memmove(c->r + from, c->r + to, (size_t)(c->n - to) * sizeof *c->r);
    c->n -= to - from;
}
/* first range at or after 'lo' with to_open > pos (PRangeLessPos) */
static int urs_lower_bound(const URangeSet* c, int lo, uint32_t pos)
{
    int hi = c->n;
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (c->r[mid].to_open <= pos) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}
static int ur_empty(URange x) { return x.to_open <= x.from; }

static void urs_combine(URangeSet* c, URange x)
{
    uint32_t pos_from = x.from, pos_to_open = x.to_open;
    if (pos_from == 0) pos_from++;
    int b = urs_lower_bound(c, 0, pos_from - 1);
    if (b != c->n && c->r[b].from <= pos_to_open) {
        int e = urs_lower_bound(c, b, pos_to_open);
        URange* m = &c->r[b];
        if (!ur_empty(x)) { /* CRange::CombineWith */
            if (!ur_empty(*m)) {
                if (x.from < m->from) m->from = x.from;
                if (x.to_open > m->to_open) m->to_open = x.to_open;
            } else {
                *m = x;
            }
        }
        if (e != c->n && c->r[e].from <= pos_to_open) {
            c->r[b].to_open = c->r[e].to_open;
            e++;
        }
        urs_erase(c, b + 1, e);
    } else {
        urs_insert(c, b, x);
    }
}

static void urs_subtract(URangeSet* c, URange x)
{
    uint32_t pos_from = x.from, pos_to_open = x.to_open;
    int b = urs_lower_bound(c, 0, pos_from);
    if (b == c->n) return;
    if (c->r[b].from < pos_from && c->r[b].to_open > pos_to_open) {
        URange r = c->r[b];
        urs_insert(c, b, r);
        c->r[b].to_open = pos_from;
        c->r[b + 1].from = pos_to_open;
    } else {
        if (c->r[b].from < pos_from) {
            c->r[b].to_open = pos_from;
            b++;
        }
        int e = urs_lower_bound(c, b, pos_to_open);
        if (e != c->n && c->r[e].from < pos_to_open) c->r[e].from = pos_to_open;
        urs_erase(c, b, e);
    }
}

static uint32_t urs_covered(const URangeSet* c)
{
    uint32_t len = 0;
    for (int i = 0; i < c->n; i++)
        if (!ur_empty(c->r[i])) len += c->r[i].to_open - c->r[i].from;
    return len;
}

/* CRange::Set(from, to) with s_FixMinusStrandRange */
static URange ur_fixed(uint32_t from, uint32_t to)
{
    URange x = {from, to + 1};
    if (x.from > x.to_open - 1) x = (URange){x.to_open - 1, x.from + 1};
    return x;
}

/* the query position (0-based, -1 in a query gap) aligned to subject
   position spos (0-based, plus strand) */
static int64_t aln_query_pos_at(const Aln* a, uint32_t spos)
{
    int sdir = a->sstart <= a->send ? 1 : -1;
    int64_t qp = a->qstart - 1, sp = a->sstart - 1;
    for (size_t i = 0; i < a->q.len; i++) {
        int qgap = a->q.data[i] == '-', sgap = a->s.data[i] == '-';
        if (!sgap && sp == (int64_t)spos) return qgap ? -1 : qp;
        if (!qgap) qp++;
        if (!sgap) sp += sdir;
    }
    return -1;
}

static int subject_uniq_coverage(const BlastHSPList* hl, const QueryBatch* b, int qidx,
                                 Formatter* t, Subject* s)
{
    URangeSet subj = {0}, query = {0}, piece = {0};
    Aln a;
    memset(&a, 0, sizeof a);
    for (int i = 0; i < hl->hspcnt; i++) {
        fmt_build_alignment(t, b, qidx, hl->hsp_array[i], s, &a);
        uint32_t s0 = (uint32_t)(a.sstart < a.send ? a.sstart : a.send) - 1;
        uint32_t s1 = (uint32_t)(a.sstart < a.send ? a.send : a.sstart) - 1;
        URange sr = {s0, s1 + 1};
        URange qr = ur_fixed((uint32_t)a.qstart - 1, (uint32_t)a.qend - 1);
        if (i == 0) {
            urs_insert(&subj, 0, sr);
            urs_insert(&query, 0, qr);
            continue;
        }
        piece.n = 0;
        urs_insert(&piece, 0, sr);
        for (int k = 0; k < subj.n; k++) urs_subtract(&piece, subj.r[k]);
        if (piece.n == 0) continue;
        if (piece.r[0].from == sr.from && piece.r[0].to_open == sr.to_open) {
            urs_combine(&query, qr);
            urs_combine(&subj, sr);
            continue;
        }
        for (int k = 0; k < piece.n; k++) {
            URange p = piece.r[k];
            uint32_t qf = (uint32_t)aln_query_pos_at(&a, p.from);
            uint32_t qt = (uint32_t)aln_query_pos_at(&a, p.to_open - 1);
            urs_combine(&query, ur_fixed(qf, qt));
            urs_combine(&subj, p);
        }
    }
    int covered = (int)urs_covered(&query);
    free(subj.r);
    free(query.r);
    free(piece.r);
    fmt_aln_free(&a);
    int qlen = b->queries[qidx].len;
    if (!covered || qlen <= 0) return -1;
    double pct = 100.0 * (double)covered / (double)qlen;
    if (pct < 99) pct += 0.5;
    return (int)pct;
}

static void write_hsp(Formatter* t, const QueryBatch* b, int qidx, const BlastHSP* h,
                      int hsp_count, Subject* s, int qcovs, int qcovus, Buf* line, Aln* a)
{
    const Query* q = &b->queries[qidx];
    const Defline* d0 = fmt_first_defline(s);
    fmt_build_alignment(t, b, qidx, h, s, a);
    line->len = 0;
    char tmp[64];
    for (int fi = 0; fi < t->nfields; fi++) {
        if (fi) buf_putc(line, t->sep);
        switch (t->fields[fi]) {
        case F_QSEQID: case F_QACC: case F_QACCVER: put_str(line, q->id); break;
        case F_QGI: put_str(line, "0"); break;
        case F_QLEN: put_int(line, q->len); break;
        case F_SSEQID:
            if (d0) defline_seqid(d0, t->info.db->is_prot, line);
            break;
        case F_SALLSEQID:
            for (int i = 0; s->ok && i < s->ds.n; i++) {
                if (i) buf_putc(line, ';');
                defline_seqid(&s->ds.lines[i], 0, line);
            }
            break;
        case F_SGI: put_int(line, defline_gi(d0)); break;
        case F_SALLGI:
            for (int i = 0; s->ok && i < s->ds.n; i++) {
                if (i) buf_putc(line, ';');
                put_int(line, defline_gi(&s->ds.lines[i]));
            }
            break;
        case F_SACC: if (d0) defline_acc(d0, 0, t->info.db->is_prot, line); break;
        case F_SACCVER: if (d0) defline_acc(d0, 1, t->info.db->is_prot, line); break;
        case F_SALLACC:
            for (int i = 0; s->ok && i < s->ds.n; i++) {
                if (i) buf_putc(line, ';');
                defline_acc(&s->ds.lines[i], 0, 0, line);
            }
            break;
        case F_SLEN: put_int(line, s->len); break;
        case F_QSTART: put_int(line, a->qstart); break;
        case F_QEND: put_int(line, a->qend); break;
        case F_SSTART: put_int(line, a->sstart); break;
        case F_SEND: put_int(line, a->send); break;
        case F_QSEQ: put_buf(line, &a->q); break;
        case F_SSEQ: put_buf(line, &a->s); break;
        case F_EVALUE: fmt_evalue(h->evalue, tmp, sizeof tmp); put_str(line, tmp); break;
        case F_BITSCORE: fmt_bits(h->bit_score, tmp, sizeof tmp); put_str(line, tmp); break;
        case F_SCORE: put_int(line, h->score); break;
        case F_LENGTH: put_int(line, a->length); break;
        case F_PIDENT:
            snprintf(tmp, sizeof tmp, "%.3f", a->length ? (double)a->ident / a->length * 100 : 0.0);
            put_str(line, tmp);
            break;
        case F_NIDENT: put_int(line, a->ident); break;
        case F_MISMATCH: put_int(line, a->length - a->ident - a->gaps); break;
        case F_POSITIVE: put_int(line, a->positives); break;
        case F_GAPOPEN: put_int(line, a->gapopens); break;
        case F_GAPS: put_int(line, a->gaps); break;
        case F_PPOS:
            snprintf(tmp, sizeof tmp, "%.2f", a->length ? (double)a->positives / a->length * 100 : 0.0);
            put_str(line, tmp);
            break;
        case F_FRAMES:
            snprintf(tmp, sizeof tmp, "%d/%d", a->qframe, a->sframe);
            put_str(line, tmp);
            break;
        case F_QFRAME: put_int(line, a->qframe); break;
        case F_SFRAME: put_int(line, a->sframe); break;
        case F_BTOP: put_buf(line, &a->btop); break;
        case F_STAXID: {
            /* the first nonzero taxid of the deflines (x_SetTaxInfo) */
            long long tx = 0;
            for (int i = 0; s->ok && i < s->ds.n && !tx; i++) tx = s->ds.lines[i].taxid;
            if (tx) put_int(line, tx);
            else put_str(line, "N/A");
            break;
        }
        case F_STAXIDS: {
            /* sorted set of the taxids of all deflines (0 included) */
            int n = s->ok ? s->ds.n : 0, printed = 0;
            long long prev = -1;
            for (;;) {
                long long next = -1;
                for (int i = 0; i < n; i++) {
                    if (!s->ds.lines[i].has_taxid) continue; /* GetTaxIds() */
                    long long v = s->ds.lines[i].taxid;
                    if (v > prev && (next < 0 || v < next)) next = v;
                }
                if (next < 0) break;
                if (printed++) buf_putc(line, ';');
                put_int(line, next);
                prev = next;
            }
            if (!printed) put_str(line, "N/A");
            break;
        }
        case F_SSCINAME: case F_SCOMNAME: case F_SBLASTNAME: case F_SSKINGDOM:
            tax_single(t, s, t->fields[fi], line);
            break;
        case F_SSCINAMES: case F_SCOMNAMES: case F_SBLASTNAMES: case F_SSKINGDOMS:
            tax_all(t, s, t->fields[fi], line);
            break;
        case F_QCOVUS:
            if (qcovus < 0) put_str(line, "N/A");
            else put_int(line, qcovus);
            break;
        case F_STITLE:
            put_str(line, d0 && !d0->bl2seq && d0->title && *d0->title ? d0->title : "N/A");
            break;
        case F_SALLTITLES:
            for (int i = 0; s->ok && i < s->ds.n; i++) {
                if (i) put_str(line, "<>");
                const char* ti = s->ds.lines[i].title;
                put_str(line, ti && *ti && !s->ds.lines[i].bl2seq ? ti : "N/A");
            }
            break;
        case F_SSTRAND:
            if (t->info.db->is_prot) put_str(line, "N/A");
            else put_str(line, a->sstart > a->send ? "minus" : "plus");
            break;
        case F_QCOVS:
            if (qcovs < 0) put_str(line, "N/A");
            else put_int(line, qcovs);
            break;
        case F_QCOVHSP: {
            /* Blast_HSPGetQueryCoverage; in gapped searches a translated
               query is measured against its nucleotide length / 3
               (BLASTHspListToSeqAlign), in ungapped ones against its length */
            int translated = t->info.program == P_BLASTX || t->info.program == P_TBLASTX;
            int clen = q->len, n = h->query.end - h->query.offset;
            if (translated && t->info.gapped) clen /= 3;
            /* in ungapped translated searches a subject with a single HSP
               loses the score, and the formatter falls back to the
               nucleotide range (x_SetQueryCovSeqalign); found empirically */
            if (translated && !t->info.gapped && hsp_count == 1) n = abs(a->qend - a->qstart) + 1;
            double pct = 100.0 * (double)n / (double)clen;
            if (pct < 99) pct += 0.5;
            put_int(line, (long long)pct);
            break;
        }
        default:
            break;
        }
    }
    buf_putc(line, '\n');
    fwrite(line->data, 1, line->len, t->out);
}

const char* fmt_program_upper(const char* p)
{
    if (!strcmp(p, "blastn")) return "BLASTN";
    if (!strcmp(p, "blastp")) return "BLASTP";
    if (!strcmp(p, "blastx")) return "BLASTX";
    if (!strcmp(p, "tblastn")) return "TBLASTN";
    return "TBLASTX";
}

const char* fmt_warn_tag(const Formatter* f)
{
    return f->warn_tag[0] ? f->warn_tag : f->info.program_name;
}

void fmt_query_warnings(const Formatter* f, const QueryBatch* b, int qidx)
{
    if (b->warnings && b->warnings[qidx])
        fprintf(stderr, "Warning: [%s] %s\n", fmt_warn_tag(f), b->warnings[qidx]);
}

static void tabular_write_batch(Formatter* t, const QueryBatch* b,
                                const BlastHSPResults* results)
{
    int need_qcovs = 0, need_qcovus = 0;
    for (int i = 0; i < t->nfields; i++) {
        if (t->fields[i] == F_QCOVS) need_qcovs = 1;
        /* NCBI computes it for blastn only (CBlastFormat::PrintOneResultSet) */
        if (t->fields[i] == F_QCOVUS && !strcmp(t->info.program_name, "blastn"))
            need_qcovus = 1;
    }
    fmt_clear_query_cache(t); /* query indices restart with every batch */
    Buf line = {0};
    Aln a;
    memset(&a, 0, sizeof a);
    for (int qi = 0; qi < b->nqueries; qi++) {
        const BlastHitList* hl =
            (results && qi < results->num_queries) ? results->hitlist_array[qi] : NULL;
        long nhsps = 0;
        if (hl)
            for (int k = 0; k < hl->hsplist_count; k++) nhsps += hl->hsplist_array[k]->hspcnt;
        if (t->fmt == 7) {
            fprintf(t->out, "# %s 2.17.0+\n# Query: %s\n# Database: %s\n",
                    fmt_program_upper(t->info.program_name), b->queries[qi].defline,
                    t->info.db_name);
            if (nhsps > 0) {
                fprintf(t->out, "# Fields: ");
                for (int i = 0; i < t->nfields; i++)
                    fprintf(t->out, "%s%s", i ? ", " : "", kFields[t->fields[i]].header);
                fprintf(t->out, "\n");
            }
            fprintf(t->out, "# %ld hits found\n", nhsps);
        }
        fmt_query_warnings(t, b, qi);
        tax_warning(t);
        t->queries_done++;
        if (!hl) continue;
        for (int k = 0; k < hl->hsplist_count; k++) {
            BlastHSPList* hsl = hl->hsplist_array[k];
            /* the C++ layer orders each subject's HSPs by e-value, then
               score, before making Seq-aligns */
            if (!t->info.bl2seq) Blast_HSPListSortByEvalue(hsl);
            Subject s;
            fmt_subject_load(t, &s, hsl->oid);
            int qcovs = need_qcovs ? subject_coverage(hsl, b, qi, t, &s) : -1;
            int qcovus = need_qcovus ? subject_uniq_coverage(hsl, b, qi, t, &s) : -1;
            for (int h = 0; h < hsl->hspcnt; h++)
                write_hsp(t, b, qi, hsl->hsp_array[h], hsl->hspcnt, &s, qcovs, qcovus,
                          &line, &a);
            fmt_subject_free(&s);
        }
    }
    buf_free(&line);
    buf_free(&a.q);
    buf_free(&a.s);
    buf_free(&a.btop);
}

void fmt_aln_free(Aln* a)
{
    buf_free(&a->q);
    buf_free(&a->s);
    buf_free(&a->btop);
}

int fmt_first_context(const Formatter* t, const QueryBatch* b, int qidx)
{
    int n = BLAST_GetNumberOfContexts(t->info.ptype);
    for (int i = 0; i < n; i++) {
        int c = qidx * n + i;
        if (c <= b->qinfo->last_context && b->qinfo->contexts[c].is_valid) return c;
    }
    return -1;
}

/* Blast_GetSeqLocInfoVector (algo/blast/api/blast_aux.cpp): masks clipped to
   the query; a mask that covers the whole query is dropped */
int fmt_query_masks(const Formatter* t, const QueryBatch* b, int qidx, MaskRange** out)
{
    *out = NULL;
    if (!b->masks) return 0;
    EBlastProgramType pt = t->info.ptype;
    int nctx = BLAST_GetNumberOfContexts(pt), n = 0, cap = 0;
    int qlen = b->queries[qidx].len;
    MaskRange* r = NULL;
    int first = qidx * nctx, last = qidx * nctx + nctx - 1, reverse = 0;
    if (pt == eBlastTypeBlastn) {
        /* s_GetBlastnMask: the plus strand's list, else (minus strand only
           searches) the minus strand's in reverse order */
        last = first;
        if (!b->masks->seqloc_array[first]) {
            first = last = first + 1;
            reverse = 1;
        }
    }
    for (int c = first; c <= last; c++) {
        for (const BlastSeqLoc* l = b->masks->seqloc_array[c]; l; l = l->next) {
            int from = l->ssr->left < 0 ? 0 : l->ssr->left;
            int to = l->ssr->right > qlen - 1 ? qlen - 1 : l->ssr->right;
            if (from > to || (from == 0 && to == qlen - 1)) continue;
            if (n == cap) {
                cap = cap ? 2 * cap : 8;
                r = xrealloc(r, (size_t)cap * sizeof *r);
            }
            r[n].from = from;
            r[n].to = to;
            r[n].frame = pt == eBlastTypeBlastn ? 0 : BLAST_ContextToFrame(pt, (Uint4)(c % nctx));
            n++;
        }
    }
    if (reverse)
        for (int i = 0; i < n / 2; i++) {
            MaskRange x = r[i];
            r[i] = r[n - 1 - i];
            r[n - 1 - i] = x;
        }
    *out = r;
    return n;
}

int fmt_mask_frame(const Formatter* t, const Aln* a)
{
    Program p = t->info.program;
    return (p == P_BLASTX || p == P_TBLASTX) ? a->qframe : 0;
}

void fmt_row_cursor(const Formatter* t, const Aln* a, int row, RowCursor* c)
{
    Program p = t->info.program;
    int translated = row == 0 ? (p == P_BLASTX || p == P_TBLASTX)
                              : (p == P_TBLASTN || p == P_TBLASTX);
    int start = row == 0 ? a->qstart : a->sstart, end = row == 0 ? a->qend : a->send;
    int frame = row == 0 ? a->qframe : a->sframe;
    int sign = translated ? (frame < 0 ? -1 : 1) : (start <= end ? 1 : -1);
    c->width = translated ? 3 : 1;
    c->step = sign * c->width;
    c->pos = start;
}

void fmt_row_residue(RowCursor* c, int* lead, int* trail)
{
    *lead = c->pos;
    *trail = c->pos + (c->step > 0 ? c->width - 1 : 1 - c->width);
    c->pos += c->step;
}

void formatter_write_batch(Formatter* t, const QueryBatch* b, const BlastHSPResults* results)
{
    fmt_clear_query_cache(t); /* query indices restart with every batch */
    if (t->per_node && b->nqueries > 0)
        snprintf(t->warn_tag, sizeof t->warn_tag, "Query %ld-%ld", b->queries[0].index + 1,
                 b->queries[b->nqueries - 1].index + 1);
    switch (t->kind) {
    case FMT_REPORT: report_write_batch(t, b, results); break;
    case FMT_JSON: json_write_batch(t, b, results); break;
    case FMT_XML: xml_write_batch(t, b, results); break;
    default: tabular_write_batch(t, b, results); break;
    }
}

void formatter_set_per_node(Formatter* t) { t->per_node = 1; }

void formatter_finish(Formatter* t)
{
    switch (t->kind) {
    case FMT_REPORT: report_finish(t); break;
    case FMT_JSON: json_finish(t); break;
    case FMT_XML: xml_finish(t); break;
    default:
        if (t->fmt == 7) {
            tax_warning(t);
            fprintf(t->out, "# BLAST processed %ld queries\n", t->queries_done);
        }
        break;
    }
}
