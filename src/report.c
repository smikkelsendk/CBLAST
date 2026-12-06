/* cblast: pairwise report (-outfmt 0)
 *
 * Follows the plain-text paths of CBlastFormat (algo/blast/format/
 * blast_format.cpp), CShowBlastDefline (objtools/align_format/
 * showdefline.cpp), CDisplaySeqalign (objtools/align_format/showalign.cpp)
 * and CAlignFormatUtil: the header with references and database, per query
 * the one-line descriptions, the alignments and the Karlin-Altschul
 * parameters, and the database and option summary at the end.
 */
#define _POSIX_C_SOURCE 200809L
#include "format_int.h"
#include "subjects.h"
#include "blastdb.h"

#include <algo/blast/core/blast_stat.h>

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

enum { kFormatLineLength = 68 }; /* CBlastFormat::kFormatLineLength */

static const char kRefGapped[] =
    "Stephen F. Altschul, Thomas L. Madden, Alejandro A. Schaffer, Jinghui Zhang, "
    "Zheng Zhang, Webb Miller, and David J. Lipman (1997), \"Gapped BLAST and "
    "PSI-BLAST: a new generation of protein database search programs\", Nucleic "
    "Acids Res. 25:3389-3402.";
static const char kRefMegablast[] =
    "Zheng Zhang, Scott Schwartz, Lukas Wagner, and Webb Miller (2000), \"A greedy "
    "algorithm for aligning DNA sequences\", J Comput Biol 2000; 7(1-2):203-14.";
static const char kRefCompBasedStats[] =
    "Alejandro A. Schaffer, L. Aravind, Thomas L. Madden, Sergei Shavirin, John L. "
    "Spouge, Yuri I. Wolf, Eugene V. Koonin, and Stephen F. Altschul (2001), "
    "\"Improving the accuracy of PSI-BLAST protein database searches with "
    "composition-based statistics and other refinements\", Nucleic Acids Res. "
    "29:2994-3005.";

static void spaces(FILE* out, int n)
{
    for (int i = 0; i < n; i++) fputc(' ', out);
}

/* ------------------------------------------------------------------ */
/* text helpers                                                        */
/* ------------------------------------------------------------------ */

/* NStr::Wrap with fWrap_FlatFile and no prefix (CAlignFormatUtil::
   x_WrapOutputLine): every line is followed by a newline */
static void wrap_lines(FILE* out, const char* str, size_t width)
{
    enum { eForced, ePunct, eComma, eSpace, eNewline };
    const size_t npos = (size_t)-1;
    size_t pos = 0, len = strlen(str), nl_pos = 0;
    while (pos < len) {
        size_t column = 0, best_pos = npos;
        int best_score = eForced;
        size_t pos0 = pos;
        if (nl_pos <= pos) {
            const char* nl = strchr(str + pos, '\n');
            nl_pos = nl ? (size_t)(nl - str) : len;
        }
        if (column + (nl_pos - pos) <= width) pos0 = nl_pos;
        for (size_t pos2 = pos0; pos2 < len && column <= width; ++pos2, ++column) {
            int score = eForced;
            size_t score_pos = pos2;
            char c = str[pos2];
            if (c == '\n') {
                best_pos = pos2;
                best_score = eNewline;
                break;
            } else if ((c >= 0x09 && c <= 0x0D) || c == ' ') {
                score = eSpace;
            } else if (c == ',' && column < width && score_pos < len - 1) {
                score = eComma;
                ++score_pos;
            } else if (c == '-') {
                if (score_pos < len - 1 && column < width) {
                    score = ePunct;
                    ++score_pos;
                }
            }
            if (score >= best_score && score_pos > pos0) {
                best_pos = score_pos;
                best_score = score;
            }
        }
        if (best_score != eNewline && column <= width) best_pos = len;
        if (best_pos == npos || best_pos > len) best_pos = len;
        fwrite(str + pos, 1, best_pos - pos, out);
        fputc('\n', out);
        pos = best_pos;
        if (best_score == eSpace) {
            while (pos < len && str[pos] == ' ') ++pos;
            if (pos < len && str[pos] == '\n') ++pos;
        }
        if (best_score == eNewline) ++pos;
    }
}

/* s_WrapOutputLine (showalign.cpp): past each 60th character, break after
   the next white space */
static void wrap60(FILE* out, const char* str)
{
    int length = (int)strlen(str), do_wrap = 0;
    if (length <= 60) {
        fputs(str, out);
        return;
    }
    for (int i = 0; i < length; i++) {
        if (i > 0 && i % 60 == 0) do_wrap = 1;
        fputc(str[i], out);
        if (do_wrap && isspace((unsigned char)str[i])) {
            fputc('\n', out);
            do_wrap = 0;
        }
    }
}

/* CAlignFormatUtil::GetScoreString */
static void score_strings(double evalue, double bits, char* ebuf, size_t en, char* bbuf,
                          size_t bn)
{
    if (evalue < 1.0e-180) snprintf(ebuf, en, "0.0");
    else if (evalue < 1.0e-99) snprintf(ebuf, en, "%2.0le", evalue);
    else if (evalue < 0.0009) snprintf(ebuf, en, "%3.0le", evalue);
    else if (evalue < 0.1) snprintf(ebuf, en, "%4.3lf", evalue);
    else if (evalue < 1.0) snprintf(ebuf, en, "%3.2lf", evalue);
    else if (evalue < 10.0) snprintf(ebuf, en, "%2.1lf", evalue);
    else snprintf(ebuf, en, "%2.0lf", evalue);
    if (bits > 99999) snprintf(bbuf, bn, "%5.3le", bits);
    else if (bits > 99.9) snprintf(bbuf, bn, "%3.0ld", (long)bits);
    else snprintf(bbuf, bn, "%4.1lf", bits);
}

/* the e-value of a Seq-align (s_BuildScoreList) */
static double hsp_evalue(const BlastHSP* h) { return h->evalue < 1.0e-180 ? 0.0 : h->evalue; }

/* CAlignFormatUtil::GetPercentMatch */
static int percent_match(int num, int den)
{
    if (num == den) return 100;
    int r = (int)(0.5 + 100.0 * (double)num / (double)den);
    return r < 99 ? r : 99;
}

static int ndigits(long v)
{
    int n = 1;
    while (v >= 10) {
        v /= 10;
        n++;
    }
    return n;
}

/* CAlignFormatUtil::GetBareId: gi, prf and pir ids as FASTA, others as
   their label with version */
static void bare_id(const SeqId* id, Buf* out)
{
    if (id->type == SID_GI || id->type == SID_PRF || id->type == SID_PIR)
        seqid_fasta_string(id, out);
    else
        seqid_label_content(id, 1, out);
}

/* the id the report shows for a defline ("" for gnl|BL_ORD_ID ids) */
static void display_id(const Defline* d, Buf* out)
{
    if (!d || d->bl2seq || fmt_is_ord_id_line(d)) return;
    int best = seqid_best_index(d->ids, d->nids);
    if (best >= 0) bare_id(&d->ids[best], out);
}

static const char* defline_title(const Defline* d)
{
    return d && d->title ? d->title : "";
}

/* CDeflineGenerator::GenerateDefline of a database sequence: the first
   defline's title, else "unnamed protein product" for proteins */
static const char* generated_title(const Formatter* t, const Subject* s)
{
    const char* title = defline_title(fmt_first_defline(s));
    if (*title) return title;
    Program p = t->info.program;
    return (p == P_BLASTP || p == P_BLASTX) ? "unnamed protein product" : "";
}

/* ------------------------------------------------------------------ */
/* header and footer                                                   */
/* ------------------------------------------------------------------ */

static void print_reference(FILE* out, const char* label, const char* text)
{
    size_t n = strlen(label) + strlen(text) + 3;
    char* s = xmalloc(n);
    snprintf(s, n, "%s: %s", label, text);
    wrap_lines(out, s, kFormatLineLength);
    free(s);
    fputc('\n', out);
}

static const char* db_title(const Formatter* t)
{
    const BlastDb* db = t->info.db;
    return db->title && *db->title ? db->title : t->info.db_name;
}

/* CBlastFormat::PrintProlog */
static void print_prolog(Formatter* t)
{
    FILE* out = t->out;
    fprintf(out, "%s 2.17.0+\n\n\n", fmt_program_upper(t->info.program_name));
    print_reference(out, "Reference", t->info.megablast ? kRefMegablast : kRefGapped);
    if (t->info.program == P_BLASTP) {
        fputc('\n', out);
        print_reference(out, "Reference for composition-based statistics", kRefCompBasedStats);
    }
    fputs("\n\n", out);
    /* CAlignFormatUtil::PrintDbReport, top */
    fputs("Database: ", out);
    wrap_lines(out, db_title(t), kFormatLineLength);
    char n1[32], n2[32];
    with_commas((uint64_t)t->info.db->num_seqs, n1);
    with_commas((uint64_t)t->info.db->seq_len, n2);
    spaces(out, 11);
    fprintf(out, "%s sequences; %s total letters\n\n", n1, n2);
    t->started = 1;
}

/* CAlignFormatUtil::PrintKAParameters */
static void print_ka(FILE* out, const Blast_KarlinBlk* k, int gapped, const Blast_GumbelBlk* g)
{
    if (gapped) fputs("Gapped\n", out);
    fputs("Lambda      K        H", out);
    if (g) fputs(gapped ? "        a         alpha    sigma" : "        a         alpha", out);
    fputc('\n', out);
    fprintf(out, "%#8.3g %#8.3g %#8.3g ", k->Lambda, k->K, k->H);
    if (g) {
        if (gapped) fprintf(out, "%#8.3g %#8.3g %#8.3g ", g->a, g->Alpha, g->Sigma);
        else fprintf(out, "%#8.3g %#8.3g ", g->a_un, g->Alpha_un);
    }
    fputc('\n', out);
}

/* CBlastFormat::x_PrintOneQueryFooter (CBlastAncillaryData) */
static void print_query_footer(Formatter* t, const QueryBatch* b, int qidx)
{
    FILE* out = t->out;
    int ctx = fmt_first_context(t, b, qidx);
    const BlastScoreBlk* sbp = b->sbp;
    const Blast_KarlinBlk *ku = NULL, *kg = NULL;
    const Blast_GumbelBlk* g = NULL;
    long long space = 0;
    if (ctx >= 0 && sbp) {
        space = (long long)b->qinfo->contexts[ctx].eff_searchsp;
        if (sbp->kbp_std && sbp->kbp_std[ctx] && sbp->kbp_std[ctx]->Lambda >= 0)
            ku = sbp->kbp_std[ctx];
        if (sbp->kbp_gap && sbp->kbp_gap[ctx] && sbp->kbp_gap[ctx]->Lambda >= 0)
            kg = sbp->kbp_gap[ctx];
        g = sbp->gbp;
    }
    fputc('\n', out);
    if (ku) print_ka(out, ku, 0, g);
    fputc('\n', out);
    if (kg) print_ka(out, kg, 1, g);
    fputc('\n', out);
    fprintf(out, "Effective search space used: %lld\n", space);
}

/* CBlastFormat::PrintEpilog */
void report_finish(Formatter* t)
{
    FILE* out = t->out;
    if (!t->started) print_prolog(t);
    fputs("\n\n", out);
    /* one block per database named (CBlastFormat::PrintEpilog over
       GetBlastDbInfo) */
    const BlastDb* db = t->info.db;
    int nparts = db->nparts ? db->nparts : 1;
    for (int i = 0; i < nparts; i++) {
        const struct DbPart* p = db->nparts ? &db->parts[i] : NULL;
        fputs("  Database: ", out);
        wrap_lines(out, p ? (*p->title ? p->title : p->name) : db_title(t), kFormatLineLength);
        char n1[32], n2[32];
        with_commas((uint64_t)(p ? p->seq_len : db->seq_len), n1);
        with_commas((uint64_t)(p ? p->num_seqs : db->num_seqs), n2);
        fprintf(out, "    Posted date:  %s\n", p ? p->date : blastdb_date(db));
        fprintf(out, "  Number of letters in database: %s\n", n1);
        fprintf(out, "  Number of sequences in database:  %s\n", n2);
        fputc('\n', out);
    }
    if (t->info.program == P_BLASTN)
        fprintf(out, "\n\nMatrix: blastn matrix %d %d\n", t->info.reward, t->info.penalty);
    else
        fprintf(out, "\n\nMatrix: %s\n", t->info.matrix ? t->info.matrix : "");
    if (t->info.gapped) {
        double ext = t->info.gap_extend;
        if (t->info.program == P_BLASTN && t->info.gap_extend == 0)
            ext = (-2.0 * t->info.penalty + t->info.reward) / 2.0;
        fprintf(out, "Gap Penalties: Existence: %d, Extension: %g\n", t->info.gap_open, ext);
    }
    if (t->info.word_threshold != 0)
        fprintf(out, "Neighboring words threshold: %g\n", t->info.word_threshold);
    if (t->info.window_size != 0)
        fprintf(out, "Window for multiple hits: %d\n", t->info.window_size);
}

/* ------------------------------------------------------------------ */
/* one-line descriptions (CShowBlastDefline)                           */
/* ------------------------------------------------------------------ */

static int show_sum_n(const Formatter* t) { return t->info.sum_stats && !t->info.gapped; }

/* CAlignFormatUtil::GetSeqAlignSetCalcParams: a subject's line shows the
   bit score and e-value of its highest-scoring HSP (the first of equals) and
   the sum N of its first HSP */
static const BlastHSP* best_hsp(const BlastHSPList* hsl, double* total_bits)
{
    const BlastHSP* best = hsl->hsp_array[0];
    double highest = 0, total = 0;
    for (int i = 0; i < hsl->hspcnt; i++) {
        const BlastHSP* h = hsl->hsp_array[i];
        total += h->bit_score;
        if (h->bit_score > highest) {
            highest = h->bit_score;
            best = h;
        }
    }
    if (total_bits) *total_bits = total;
    return best;
}

static void print_descriptions(Formatter* t, const BlastHitList* hl)
{
    FILE* out = t->out;
    const int line_len = kFormatLineLength;
    int n = hl->hsplist_count < t->info.num_descriptions ? hl->hsplist_count
                                                          : t->info.num_descriptions;
    int sumn = show_sum_n(t);
    /* column widths */
    int max_score = 6, max_evalue = 5, max_sumn = 1; /* "(Bits)", "Value" */
    char eb[64], bb[64];
    int max_total = 5; /* "Total" */
    for (int k = 0; k < n; k++) {
        const BlastHSPList* hsl = hl->hsplist_array[k];
        double total;
        const BlastHSP* h = best_hsp(hsl, &total);
        score_strings(hsp_evalue(h), h->bit_score, eb, sizeof eb, bb, sizeof bb);
        if ((int)strlen(bb) > max_score) max_score = (int)strlen(bb);
        if ((int)strlen(eb) > max_evalue) max_evalue = (int)strlen(eb);
        int sn = hsl->hsp_array[0]->num > 1 ? hsl->hsp_array[0]->num : 1;
        if (ndigits(sn) > max_sumn) max_sumn = ndigits(sn);
        /* the total bit score string (GetScoreString); for the last subject
           x_InitDeflineTable compares it with the total column width but
           widens the score column (when every subject is listed) */
        char tb[64];
        if (total > 99999) snprintf(tb, sizeof tb, "%5.3le", total);
        else if (total > 99.9) snprintf(tb, sizeof tb, "%3.0ld", (long)total);
        else snprintf(tb, sizeof tb, "%2.1lf", total);
        int tl = (int)strlen(tb);
        if (k == n - 1 && n == hl->hsplist_count) {
            if (tl > max_total && tl > max_score) max_score = tl;
        } else if (tl > max_total) {
            max_total = tl;
        }
    }
    if (t->info.num_descriptions > 0) {
        spaces(out, line_len + 2);
        fputs("Score", out);
        spaces(out, max_score - 5);
        spaces(out, 2);
        spaces(out, 2);
        fputs("E\n", out);
        fputs("Sequences producing significant alignments:", out);
        spaces(out, line_len - 43);
        spaces(out, 1);
        fputs("(Bits)", out);
        spaces(out, max_score - 6);
        spaces(out, 2);
        fputs("Value", out);
        if (sumn) {
            spaces(out, max_evalue - 5);
            spaces(out, 2);
            fputs("N", out);
        }
        fputs("\n\n", out);
    }
    Buf line = {0};
    for (int k = 0; k < n; k++) {
        const BlastHSPList* hsl = hl->hsplist_array[k];
        const BlastHSP* h = best_hsp(hsl, NULL);
        Subject s;
        fmt_subject_load(t, &s, hsl->oid);
        const Defline* d0 = fmt_first_defline(&s);
        line.len = 0;
        display_id(d0, &line);
        if (line.len) buf_putc(&line, ' ');
        int id_len = (int)line.len;
        fwrite(line.data, 1, line.len, out);
        const char* title = generated_title(t, &s);
        int tlen = (int)strlen(title), shown;
        if (tlen + id_len > line_len) {
            int keep = line_len - id_len - 3;
            if (keep < 0) keep = tlen; /* string::substr with a wrapped count */
            if (keep > tlen) keep = tlen;
            fwrite(title, 1, (size_t)keep, out);
            fputs("...", out);
            shown = keep + 3;
        } else {
            fputs(title, out);
            shown = tlen;
        }
        spaces(out, line_len - id_len - shown);
        score_strings(hsp_evalue(h), h->bit_score, eb, sizeof eb, bb, sizeof bb);
        fprintf(out, "  %s", bb);
        spaces(out, max_score - (int)strlen(bb));
        fprintf(out, "  %s", eb);
        spaces(out, max_evalue - (int)strlen(eb));
        if (sumn) {
            int sn = hsl->hsp_array[0]->num > 1 ? hsl->hsp_array[0]->num : 1;
            fprintf(out, "  %d", sn);
            spaces(out, max_sumn - ndigits(sn));
        }
        fputc('\n', out);
        fmt_subject_free(&s);
    }
    buf_free(&line);
    fputc('\n', out);
}

/* ------------------------------------------------------------------ */
/* alignments (CDisplaySeqalign)                                       */
/* ------------------------------------------------------------------ */

/* CDisplaySeqalign::x_PrintDefLine */
static void print_subject_header(Formatter* t, Subject* s)
{
    FILE* out = t->out;
    Buf b = {0};
    if (!s->ok || s->ds.n == 0) {
        fputs(">\n", out);
    }
    for (int i = 0; s->ok && i < s->ds.n; i++) {
        const Defline* d = &s->ds.lines[i];
        b.len = 0;
        buf_putc(&b, i == 0 ? '>' : ' ');
        display_id(d, &b);
        /* "if (out.tellp() > 1L) out << ' '": the stream holds all lines */
        if (i > 0 || b.len > 1 || d->bl2seq) buf_putc(&b, ' ');
        fwrite(b.data, 1, b.len, out);
        const char* title = defline_title(d);
        if (!*title) title = generated_title(t, s);
        if (*title) wrap60(out, title);
        fputc('\n', out);
    }
    fprintf(out, "Length=%d\n", s->len);
    buf_free(&b);
}

typedef struct {
    int lead, trail;
} Pos;

/* the coordinates of every residue of one row, in alignment order */
static Pos* row_positions(Formatter* t, const Aln* a, int row)
{
    const Buf* seq = row == 0 ? &a->q : &a->s;
    Pos* p = xmalloc((seq->len + 1) * sizeof *p);
    RowCursor c;
    fmt_row_cursor(t, a, row, &c);
    for (size_t i = 0; i < seq->len; i++) {
        if (seq->data[i] == '-') {
            p[i].lead = p[i].trail = 0;
            continue;
        }
        fmt_row_residue(&c, &p[i].lead, &p[i].trail);
    }
    p[seq->len].lead = c.pos; /* where the next residue would start */
    return p;
}

/* lower-case the query letters in masked regions (CDisplaySeqalign::
   x_FillLocList and x_OutputSeq with eLowerCase): a mask that overlaps
   the aligned query range covers the residues it overlaps */
static void mask_query(char* q, size_t n, const Pos* pos, const MaskRange* m, int nm, int frame)
{
    for (int k = 0; k < nm; k++) {
        if (m[k].frame != frame) continue;
        for (size_t i = 0; i < n; i++) {
            if (q[i] == '-') continue;
            int lo = pos[i].lead < pos[i].trail ? pos[i].lead : pos[i].trail;
            int hi = pos[i].lead < pos[i].trail ? pos[i].trail : pos[i].lead;
            if (hi - 1 >= m[k].from && lo - 1 <= m[k].to)
                q[i] = (char)tolower((unsigned char)q[i]);
        }
    }
}

static void print_alignment(Formatter* t, const QueryBatch* b, int qidx, const BlastHSP* h,
                            Subject* s, Aln* a, const MaskRange* masks, int nmasks,
                            const MaskRange* smasks, int nsmasks)
{
    FILE* out = t->out;
    Program prog = t->info.program;
    int prot = prog != P_BLASTN;
    fmt_build_alignment(t, b, qidx, h, s, a);
    int len = a->length;

    /* score line (x_DisplayAlignInfo) */
    char eb[64], bb[64];
    score_strings(hsp_evalue(h), h->bit_score, eb, sizeof eb, bb, sizeof bb);
    fprintf(out, " Score = %s bits (%d),  Expect", bb, h->score);
    if (h->num > 1) fprintf(out, "(%d)", h->num);
    fprintf(out, " = %s", eb);
    if (h->comp_adjustment_method == 1) fputs(", Method: Composition-based stats.", out);
    else if (h->comp_adjustment_method == 2) fputs(", Method: Compositional matrix adjust.", out);
    fputc('\n', out);

    /* s_DisplayIdentityInfo */
    fprintf(out, " Identities = %d/%d (%d%%)", a->ident, len, percent_match(a->ident, len));
    if (prot)
        fprintf(out, ", Positives = %d/%d (%d%%)", a->positives, len,
                percent_match(a->positives, len));
    fprintf(out, ", Gaps = %d/%d (%d%%)\n", a->gaps, len, percent_match(a->gaps, len));
    if (!prot) fprintf(out, " Strand=Plus/%s\n", h->query.frame < 0 ? "Minus" : "Plus");
    int qf = (prog == P_BLASTX || prog == P_TBLASTX) ? a->qframe : 0;
    int sf = (prog == P_TBLASTN || prog == P_TBLASTX) ? a->sframe : 0;
    if (qf && sf) fprintf(out, " Frame = %s%d/%s%d\n", qf > 0 ? "+" : "", qf, sf > 0 ? "+" : "", sf);
    else if (qf) fprintf(out, " Frame = %s%d\n", qf > 0 ? "+" : "", qf);
    else if (sf) fprintf(out, " Frame = %s%d\n", sf > 0 ? "+" : "", sf);
    fputc('\n', out);

    /* rows (x_PrepareRowData, x_DisplayRowData) */
    char* q = xmalloc((size_t)len + 1);
    memcpy(q, a->q.data, (size_t)len);
    q[len] = 0;
    char* sq = xmalloc((size_t)len + 1);
    memcpy(sq, a->s.data, (size_t)len);
    sq[len] = 0;
    char* mid = xmalloc((size_t)len + 1);
    for (int i = 0; i < len; i++) {
        char c1 = q[i], c2 = sq[i];
        if (c1 == c2) mid[i] = prot ? c1 : '|';
        else if (prot && t->have_matrix && (unsigned char)c1 < 128 && (unsigned char)c2 < 128 &&
                 t->matrix[(int)c1][(int)c2] > 0)
            mid[i] = '+';
        else mid[i] = ' ';
    }
    mid[len] = 0;
    Pos* pq = row_positions(t, a, 0);
    Pos* ps = row_positions(t, a, 1);
    mask_query(q, (size_t)len, pq, masks, nmasks, fmt_mask_frame(t, a));
    /* -subject masks have no frame: shown only on untranslated subjects */
    if (prog != P_TBLASTN && prog != P_TBLASTX) mask_query(sq, (size_t)len, ps, smasks, nsmasks, 0);

    /* the widest start coordinate: of max(GetSeqStart, GetSeqStop), 0-based */
    int maxc = a->qstart;
    if (a->qend > maxc) maxc = a->qend;
    if (a->sstart > maxc) maxc = a->sstart;
    if (a->send > maxc) maxc = a->send;
    int start_len = ndigits(maxc - 1 > 0 ? maxc - 1 : 0);
    const int id_len = 5; /* "Query", "Sbjct" */
    int line_len = t->info.line_length;
    int prev_stop[2] = {0, 0};
    for (int j = 0; j < len; j += line_len) {
        int n = len - j < line_len ? len - j : line_len;
        for (int row = 0; row < 2; row++) {
            const char* seq = row == 0 ? q : sq;
            const Pos* p = row == 0 ? pq : ps;
            /* the first and last residue of the line */
            int start = 0, end = 0, have = 0;
            for (int i = j; i < j + n; i++) {
                if (seq[i] == '-') continue;
                if (!have) start = p[i].lead;
                end = p[i].trail;
                have = 1;
            }
            if (!have) {
                /* no residue on this line: CAlnVec reports the previous end */
                int i = j + n;
                while (i < len && seq[i] == '-') i++;
                start = p[i].lead;
                end = prev_stop[row];
            }
            fputs(row == 0 ? "Query" : "Sbjct", out);
            spaces(out, id_len - 5 + 2);
            int numbers = !((j > 0 && end == prev_stop[row]) || (j == 0 && start == 1 && end == 1));
            int sl = 0;
            if (numbers) {
                fprintf(out, "%d", start);
                sl = ndigits(start);
            }
            spaces(out, start_len - sl + 2);
            fwrite(seq + j, 1, (size_t)n, out);
            spaces(out, 2);
            if (numbers) fprintf(out, "%d", end);
            fputc('\n', out);
            if (row == 0) {
                spaces(out, id_len + 2 + start_len + 2);
                fwrite(mid + j, 1, (size_t)n, out);
                fputc('\n', out);
            }
            prev_stop[row] = end;
        }
        fputc('\n', out);
    }
    fputc('\n', out);
    free(pq);
    free(ps);
    free(q);
    free(sq);
    free(mid);
}

/* ------------------------------------------------------------------ */
/* queries                                                             */
/* ------------------------------------------------------------------ */

/* CBlastFormat::PrintOneResultSet */
void report_write_batch(Formatter* t, const QueryBatch* b, const BlastHSPResults* results)
{
    FILE* out = t->out;
    if (!t->started) print_prolog(t);
    Aln a;
    memset(&a, 0, sizeof a);
    for (int qi = 0; qi < b->nqueries; qi++) {
        const Query* q = &b->queries[qi];
        const BlastHitList* hl =
            (results && qi < results->num_queries) ? results->hitlist_array[qi] : NULL;
        fmt_query_warnings(t, b, qi);
        t->queries_done++;

        /* CAlignFormatUtil::AcknowledgeBlastQuery: the query's title (the
           whole defline; FASTA ids are not parsed) */
        fputs("\n\nQuery= ", out);
        const char* title = q->defline;
        while (isspace((unsigned char)*title)) title++;
        size_t tl = strlen(title);
        while (tl && isspace((unsigned char)title[tl - 1])) tl--;
        char* tt = xstrndup(title, tl);
        wrap_lines(out, tt, kFormatLineLength);
        free(tt);
        fprintf(out, "\nLength=%d\n", q->len);

        if (!hl || hl->hsplist_count == 0) {
            fputs("\n\n***** No hits found *****\n\n\n", out);
            print_query_footer(t, b, qi);
            continue;
        }
        /* the C++ layer orders each subject's HSPs by e-value, then score */
        for (int k = 0; k < hl->hsplist_count; k++)
            if (!t->info.bl2seq) Blast_HSPListSortByEvalue(hl->hsplist_array[k]);
        print_descriptions(t, hl);
        fputc('\n', out);

        MaskRange* masks;
        int nmasks = fmt_query_masks(t, b, qi, &masks);
        int nsubj = hl->hsplist_count < t->info.num_alignments ? hl->hsplist_count
                                                                : t->info.num_alignments;
        for (int k = 0; k < nsubj; k++) {
            BlastHSPList* hsl = hl->hsplist_array[k];
            Subject s;
            fmt_subject_load(t, &s, hsl->oid);
            /* -subject -lcase_masking: the subject's lower-case runs */
            MaskRange* smasks = NULL;
            int nsmasks = 0;
            if (t->info.db->subj) {
                int (*runs)[2];
                nsmasks = subjects_display_masks(t->info.db->subj, hsl, &runs);
                if (nsmasks) smasks = xmalloc((size_t)nsmasks * sizeof *smasks);
                for (int i = 0; i < nsmasks; i++) {
                    smasks[i].from = runs[i][0];
                    smasks[i].to = runs[i][1];
                    smasks[i].frame = 0;
                }
                free(runs);
            }
            for (int h = 0; h < hsl->hspcnt; h++) {
                if (h == 0) {
                    print_subject_header(t, &s);
                    fputc('\n', out);
                }
                print_alignment(t, b, qi, hsl->hsp_array[h], &s, &a, masks, nmasks, smasks,
                                nsmasks);
            }
            free(smasks);
            fmt_subject_free(&s);
        }
        free(masks);
        print_query_footer(t, b, qi);
    }
    fmt_aln_free(&a);
}
