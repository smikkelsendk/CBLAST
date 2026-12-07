/* cblast: BLAST XML (-outfmt 5)
 *
 * Follows algo/blast/format/blastxml_format.cpp (BlastXML_FormatReport, the
 * classic NCBI_BlastOutput DTD) as CBlastFormat drives it: once per query,
 * with incremental output. The header (program, database, parameters and
 * the first query) is written with the first query, each Iteration as its
 * query is finished, and the closing tags by the epilog.
 */
#define _POSIX_C_SOURCE 200809L
#include "format_int.h"
#include "blastdb.h"

#include <algo/blast/core/blast_stat.h>

#include <stdlib.h>
#include <string.h>

static const char kRefGapped[] =
    "Stephen F. Altschul, Thomas L. Madden, Alejandro A. Sch&auml;ffer, Jinghui Zhang, "
    "Zheng Zhang, Webb Miller, and David J. Lipman (1997), \"Gapped BLAST and "
    "PSI-BLAST: a new generation of protein database search programs\", Nucleic "
    "Acids Res. 25:3389-3402.";
static const char kRefMegablast[] =
    "Zheng Zhang, Scott Schwartz, Lukas Wagner, and Webb Miller (2000), \"A greedy "
    "algorithm for aligning DNA sequences\", J Comput Biol 2000; 7(1-2):203-14.";

/* ------------------------------------------------------------------ */
/* writer (CObjectOStreamXml)                                          */
/* ------------------------------------------------------------------ */

/* the code point of the UTF-8 sequence at s[*i] (advancing *i past it);
   a byte that does not start a valid sequence is taken as Latin-1 */
static unsigned utf8_next(const unsigned char* s, size_t n, size_t* i)
{
    unsigned c = s[*i];
    int extra = c >= 0xF0 && c < 0xF8 ? 3 : c >= 0xE0 ? 2 : c >= 0xC2 && c < 0xE0 ? 1 : 0;
    if (!extra || *i + (size_t)extra >= n) { /* not a lead byte, or cut off */
        (*i)++;
        return c;
    }
    unsigned cp = c & (0x3F >> extra);
    for (int k = 1; k <= extra; k++) {
        if ((s[*i + (size_t)k] & 0xC0) != 0x80) {
            (*i)++;
            return c;
        }
        cp = (cp << 6) | (s[*i + (size_t)k] & 0x3F);
    }
    *i += (size_t)extra + 1;
    return cp;
}

/* CObjectOStreamXml::WriteEscapedChar. NCBI BLAST+ fails on non-ASCII text
   (it cannot convert it to the declared US-ASCII); cblast writes it as
   character references instead. */
static void x_text(FILE* out, const char* str, size_t n)
{
    const unsigned char* s = (const unsigned char*)str;
    for (size_t i = 0; i < n;) {
        unsigned char c = s[i];
        if (c >= 0x80) {
            fprintf(out, "&#x%X;", utf8_next(s, n, &i));
            continue;
        }
        i++;
        switch (c) {
        case '&': fputs("&amp;", out); break;
        case '<': fputs("&lt;", out); break;
        case '>': fputs("&gt;", out); break;
        case '\'': fputs("&apos;", out); break;
        case '"': fputs("&quot;", out); break;
        default:
            if (c < 0x20) fprintf(out, c >> 4 ? "&#x%x%x;" : "&#x%.0x%x;", c >> 4, c & 15);
            else fputc(c, out);
        }
    }
}

static void x_str(FILE* out, int indent, const char* tag, const char* v)
{
    fprintf(out, "%*s<%s>", indent, "", tag);
    x_text(out, v, strlen(v));
    fprintf(out, "</%s>\n", tag);
}

static void x_buf(FILE* out, int indent, const char* tag, const Buf* b)
{
    fprintf(out, "%*s<%s>", indent, "", tag);
    x_text(out, (const char*)b->data, b->len);
    fprintf(out, "</%s>\n", tag);
}

static void x_int(FILE* out, int indent, const char* tag, long long v)
{
    fprintf(out, "%*s<%s>%lld</%s>\n", indent, "", tag, v, tag);
}

/* CObjectOStreamXml::WriteDouble2 with DBL_DIG digits */
static void x_double(FILE* out, int indent, const char* tag, double v)
{
    fprintf(out, "%*s<%s>%.15g</%s>\n", indent, "", tag, v, tag);
}

/* the 6 significant digits s_SeqAlignSetToXMLHsps keeps */
static double six_digits(double v)
{
    char tmp[64];
    snprintf(tmp, sizeof tmp, "%.*g", 6, v);
    return atof(tmp);
}

/* ------------------------------------------------------------------ */
/* hits                                                                */
/* ------------------------------------------------------------------ */

/* s_SeqAlignSetToXMLHsps for one HSP */
static void write_hsp(Formatter* t, const QueryBatch* b, int qidx, const BlastHSP* h, int num,
                      Subject* s, Aln* a, const MaskRange* masks, int nmasks)
{
    FILE* out = t->out;
    Program prog = t->info.program;
    int blastn = prog == P_BLASTN;
    fmt_build_alignment(t, b, qidx, h, s, a);
    int len = a->length;
    fprintf(out, "    <Hsp>\n");
    x_int(out, 6, "Hsp_num", num);
    x_double(out, 6, "Hsp_bit-score", six_digits(h->bit_score));
    x_int(out, 6, "Hsp_score", h->score);
    x_double(out, 6, "Hsp_evalue", six_digits(h->evalue < 1.0e-180 ? 0.0 : h->evalue));
    /* Seq-align coordinates: from <= to, except a blastn minus strand
       subject (shown from its end) */
    int qlo = a->qstart < a->qend ? a->qstart : a->qend;
    int qhi = a->qstart < a->qend ? a->qend : a->qstart;
    int slo = a->sstart < a->send ? a->sstart : a->send;
    int shi = a->sstart < a->send ? a->send : a->sstart;
    x_int(out, 6, "Hsp_query-from", qlo);
    x_int(out, 6, "Hsp_query-to", qhi);
    int minus = blastn && h->query.frame < 0;
    x_int(out, 6, "Hsp_hit-from", minus ? shi : slo);
    x_int(out, 6, "Hsp_hit-to", minus ? slo : shi);
    /* frames: 1 and +-1 for blastn, the translation frames, else 0 */
    int qframe = blastn ? 1 : (prog == P_BLASTX || prog == P_TBLASTX) ? a->qframe : 0;
    int sframe = blastn ? (minus ? -1 : 1) : (prog == P_TBLASTN || prog == P_TBLASTX) ? a->sframe : 0;
    x_int(out, 6, "Hsp_query-frame", qframe);
    x_int(out, 6, "Hsp_hit-frame", sframe);

    /* identities, positives and the midline from the letters */
    Buf mid = {0};
    int ident = 0, positives = 0;
    for (int i = 0; i < len; i++) {
        char c1 = (char)a->q.data[i], c2 = (char)a->s.data[i];
        char m = ' ';
        if (c1 == c2) {
            m = blastn ? '|' : c1;
            ident++;
            positives++;
        } else if (!blastn && t->have_matrix && (unsigned char)c1 < 128 &&
                   (unsigned char)c2 < 128 && t->xml_matrix[(int)c1][(int)c2] > 0) {
            m = '+';
            positives++;
        }
        buf_putc(&mid, (unsigned char)m);
    }
    x_int(out, 6, "Hsp_identity", ident);
    x_int(out, 6, "Hsp_positive", positives);
    x_int(out, 6, "Hsp_gaps", a->gaps);
    x_int(out, 6, "Hsp_align-len", len);

    /* s_MaskQuerySeq: a mask counts if its start (in alignment order) lies
       in the aligned query range; it then covers the residues it overlaps,
       which are shown as X (N for blastn) */
    Buf q = {0};
    buf_put(&q, a->q.data, a->q.len);
    if (nmasks) {
        int frame = blastn ? 1 : fmt_mask_frame(t, a);
        RowCursor c;
        fmt_row_cursor(t, a, 0, &c);
        int* lo = xmalloc((size_t)len * sizeof *lo);
        int* hi = xmalloc((size_t)len * sizeof *hi);
        for (int i = 0; i < len; i++) {
            if (q.data[i] == '-') continue;
            int l, r;
            fmt_row_residue(&c, &l, &r);
            lo[i] = (l < r ? l : r) - 1;
            hi[i] = (l < r ? r : l) - 1;
        }
        for (int k = 0; k < nmasks; k++) {
            if (masks[k].frame != frame) continue;
            int edge = frame < 0 ? masks[k].to : masks[k].from;
            if (edge < qlo - 1 || edge > qhi - 1) continue;
            for (int i = 0; i < len; i++) {
                if (q.data[i] == '-') continue;
                if (hi[i] >= masks[k].from && lo[i] <= masks[k].to)
                    q.data[i] = blastn ? 'N' : 'X';
            }
        }
        free(lo);
        free(hi);
    }
    x_buf(out, 6, "Hsp_qseq", &q);
    x_buf(out, 6, "Hsp_hseq", &a->s);
    x_buf(out, 6, "Hsp_midline", &mid);
    buf_free(&q);
    buf_free(&mid);
    fprintf(out, "    </Hsp>\n");
}

/* s_SeqAlignToXMLHit: id and definition as
   CShowBlastDefline::GetBioseqHandleDeflineAndId gives them */
static void write_hit(Formatter* t, const QueryBatch* b, int qidx, BlastHSPList* hsl, int num,
                      Aln* a, const MaskRange* masks, int nmasks)
{
    FILE* out = t->out;
    Subject s;
    fmt_subject_load(t, &s, hsl->oid);
    Buf id = {0}, def = {0}, acc = {0};
    for (int i = 0; s.ok && i < s.ds.n; i++) {
        const Defline* d = &s.ds.lines[i];
        if (d->bl2seq) {
            /* no Blast-def-line-set: the ids of the Bioseq (lcl|Subject_n
               replaced by the title's first word) and CDeflineGenerator */
            fmt_bl2seq_id(d, t->info.db->is_prot, &id);
            if (*d->title) buf_put(&def, d->title, strlen(d->title));
            else if (t->info.db->is_prot)
                buf_put(&def, "unnamed protein product", 23);
            break;
        }
        if (i == 0) fmt_id_list_string(d, &id);
        if (!d->title) continue;
        if (def.len || i > 0) {
            /* " >" + [gi|N|] + the worst-rank id + " " + the title */
            buf_put(&def, " >", 2);
            int gi = seqid_gi_index(d->ids, d->nids);
            if (gi >= 0) {
                char tmp[48];
                snprintf(tmp, sizeof tmp, "gi|%lld|", (long long)d->ids[gi].num);
                buf_put(&def, tmp, strlen(tmp));
            }
            int w = seqid_best_index(d->ids, d->nids);
            if (w >= 0) seqid_fasta_string(&d->ids[w], &def);
            buf_putc(&def, ' ');
        }
        buf_put(&def, d->title, strlen(d->title));
    }
    if (!def.len) buf_put(&def, "No definition line", 18);
    /* the best Seq-id of the Bioseq, without version */
    if (s.ok && s.ds.n) {
        const Defline* d = &s.ds.lines[0];
        if (d->bl2seq) {
            char tmp[32];
            snprintf(tmp, sizeof tmp, "Subject_%d", hsl->oid + 1);
            buf_put(&acc, tmp, strlen(tmp));
        } else {
            int best = seqid_best_index(d->ids, d->nids);
            if (best >= 0) fmt_accession(&d->ids[best], &acc);
        }
    }
    fprintf(out, "<Hit>\n");
    x_int(out, 2, "Hit_num", num);
    x_buf(out, 2, "Hit_id", &id);
    x_buf(out, 2, "Hit_def", &def);
    x_buf(out, 2, "Hit_accession", &acc);
    x_int(out, 2, "Hit_len", s.len);
    fprintf(out, "  <Hit_hsps>\n");
    for (int h = 0; h < hsl->hspcnt; h++)
        write_hsp(t, b, qidx, hsl->hsp_array[h], h + 1, &s, a, masks, nmasks);
    fprintf(out, "  </Hit_hsps>\n</Hit>\n");
    buf_free(&id);
    buf_free(&def);
    buf_free(&acc);
    fmt_subject_free(&s);
}

/* ------------------------------------------------------------------ */
/* report                                                              */
/* ------------------------------------------------------------------ */

/* sequence::CDeflineGenerator for a query */
static const char* query_def(const Formatter* t, const Query* q)
{
    if (*q->defline) return q->defline;
    if (t->info.program == P_BLASTP || t->info.program == P_TBLASTN)
        return "unnamed protein product";
    return "No definition line";
}

static void write_header(Formatter* t, const Query* q)
{
    FILE* out = t->out;
    const SearchInfo* in = &t->info;
    char tmp[64];
    fputs("<?xml version=\"1.0\" encoding=\"US-ASCII\"?>\n"
          "<!DOCTYPE BlastOutput PUBLIC \"-//NCBI//NCBI BlastOutput/EN\" "
          "\"http://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd\">\n"
          "<BlastOutput>\n", out);
    x_str(out, 2, "BlastOutput_program", in->program_name);
    snprintf(tmp, sizeof tmp, "%s 2.17.0+", fmt_program_upper(in->program_name));
    x_str(out, 2, "BlastOutput_version", tmp);
    x_str(out, 2, "BlastOutput_reference", in->megablast ? kRefMegablast : kRefGapped);
    x_str(out, 2, "BlastOutput_db", in->bl2seq ? "" : in->db_name);
    int none = !q->seq; /* no queries (xml_finish) */
    x_str(out, 2, "BlastOutput_query-ID", none ? "" : "Query_1");
    x_str(out, 2, "BlastOutput_query-def", none ? "" : query_def(t, q));
    x_int(out, 2, "BlastOutput_query-len", q->len);
    fputs("  <BlastOutput_param>\n    <Parameters>\n", out);
    if (in->matrix && *in->matrix) x_str(out, 6, "Parameters_matrix", in->matrix);
    x_double(out, 6, "Parameters_expect", in->evalue);
    if (in->reward) x_int(out, 6, "Parameters_sc-match", in->reward);
    if (in->penalty) x_int(out, 6, "Parameters_sc-mismatch", in->penalty);
    x_int(out, 6, "Parameters_gap-open", in->gap_open);
    x_int(out, 6, "Parameters_gap-extend", in->gap_extend);
    if (in->filter_string && *in->filter_string)
        x_str(out, 6, "Parameters_filter", in->filter_string);
    fputs("    </Parameters>\n  </BlastOutput_param>\n<BlastOutput_iterations>\n", out);
}

static void write_stat(Formatter* t, const QueryBatch* b, int qidx)
{
    FILE* out = t->out;
    int ctx = fmt_first_context(t, b, qidx);
    const BlastScoreBlk* sbp = b->sbp;
    long long space = 0, adj = 0;
    double kappa = -1, lambda = -1, entropy = -1;
    if (ctx >= 0 && sbp) {
        space = (long long)b->qinfo->contexts[ctx].eff_searchsp;
        adj = b->qinfo->contexts[ctx].length_adjustment;
        const Blast_KarlinBlk* k = NULL;
        if (sbp->kbp_gap && sbp->kbp_gap[ctx] && sbp->kbp_gap[ctx]->Lambda >= 0)
            k = sbp->kbp_gap[ctx];
        else if (sbp->kbp_std && sbp->kbp_std[ctx] && sbp->kbp_std[ctx]->Lambda >= 0)
            k = sbp->kbp_std[ctx];
        if (k) {
            kappa = k->K;
            lambda = k->Lambda;
            entropy = k->H;
        }
    }
    fputs("  <Iteration_stat>\n    <Statistics>\n", out);
    x_int(out, 6, "Statistics_db-num", t->info.bl2seq ? 0 : t->info.db->num_seqs);
    x_int(out, 6, "Statistics_db-len", t->info.bl2seq ? 0 : (long long)t->info.db->seq_len);
    x_int(out, 6, "Statistics_hsp-len", adj);
    x_double(out, 6, "Statistics_eff-space", (double)space);
    x_double(out, 6, "Statistics_kappa", kappa);
    x_double(out, 6, "Statistics_lambda", lambda);
    x_double(out, 6, "Statistics_entropy", entropy);
    fputs("    </Statistics>\n  </Iteration_stat>\n", out);
}

static void write_iteration(Formatter* t, const QueryBatch* b, int qidx, const BlastHitList* hl)
{
    FILE* out = t->out;
    const Query* q = &b->queries[qidx];
    char tmp[64];
    fputs("<Iteration>\n", out);
    x_int(out, 2, "Iteration_iter-num", t->queries_done);
    snprintf(tmp, sizeof tmp, "Query_%ld", t->queries_done);
    x_str(out, 2, "Iteration_query-ID", tmp);
    x_str(out, 2, "Iteration_query-def", query_def(t, q));
    x_int(out, 2, "Iteration_query-len", q->len);
    fputs("<Iteration_hits>\n", out);
    MaskRange* masks;
    int nmasks = fmt_query_masks(t, b, qidx, &masks);
    int nhits = hl ? hl->hsplist_count : 0;
    Aln a;
    memset(&a, 0, sizeof a);
    for (int k = 0; k < nhits; k++) {
        /* the C++ layer orders each subject's HSPs by e-value, then score */
        if (!t->info.bl2seq) Blast_HSPListSortByEvalue(hl->hsplist_array[k]);
        write_hit(t, b, qidx, hl->hsplist_array[k], k + 1, &a, masks, nmasks);
    }
    fmt_aln_free(&a);
    free(masks);
    fputs("</Iteration_hits>\n", out);
    write_stat(t, b, qidx);
    {
        /* CCmdLineBlastXMLReportData: the query's errors, warnings and
           "No hits found" */
        Buf m = {0};
        const char* w = b->warnings ? b->warnings[qidx] : NULL;
        if (w) {
            buf_put(&m, w, (size_t)b->warning_idlen[qidx]);
            buf_putc(&m, ' ');
            buf_put(&m, w, strlen(w));
        }
        if (nhits == 0) {
            if (m.len) buf_putc(&m, ' ');
            buf_put(&m, "No hits found", 13);
        }
        if (m.len) x_buf(out, 2, "Iteration_message", &m);
        buf_free(&m);
    }
    fputs("</Iteration>\n", out);
}

void xml_write_batch(Formatter* t, const QueryBatch* b, const BlastHSPResults* results)
{
    for (int qi = 0; qi < b->nqueries; qi++) {
        const BlastHitList* hl =
            (results && qi < results->num_queries) ? results->hitlist_array[qi] : NULL;
        if (!t->started) {
            write_header(t, &b->queries[qi]);
            t->started = 1;
        }
        t->queries_done++;
        write_iteration(t, b, qi, hl);
    }
}

void xml_finish(Formatter* t)
{
    if (!t->started) {
        /* no queries: NCBI BLAST+ writes nothing at all, which is not XML;
           cblast writes the document with no iterations (README, "Known
           differences") */
        Query q;
        memset(&q, 0, sizeof q);
        q.defline = "";
        q.id = "";
        write_header(t, &q);
        t->started = 1;
    }
    fputs("</BlastOutput_iterations>\n</BlastOutput>\n", t->out);
    fputc('\n', t->out);
}
