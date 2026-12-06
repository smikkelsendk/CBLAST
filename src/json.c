/* cblast: single-file BLAST JSON (-outfmt 15)
 *
 * Follows algo/blast/format/blastxml2_format.cpp (the BlastOutput2 report
 * of one query, written by CObjectOStreamJson) and CBlastFormat's framing:
 * {"BlastOutput2": [ report, report, ... ]}.
 */
#define _POSIX_C_SOURCE 200809L
#include "format_int.h"
#include "taxdb.h"
#include "blastdb.h"

#include <algo/blast/core/blast_stat.h>

#include <ctype.h>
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
/* writer (the layout of CObjectOStreamJson under CBlastOStreamJson)   */
/* ------------------------------------------------------------------ */

typedef struct {
    FILE* out;
    int level;
    int first; /* no member written yet at this level */
} Json;

static void j_indent(Json* j, int level)
{
    for (int i = 0; i < 2 * level; i++) fputc(' ', j->out);
}

static void j_string(Json* j, const char* s)
{
    static const char kHex[] = "0123456789ABCDEF";
    fputc('"', j->out);
    for (; *s; s++) {
        unsigned char c = (unsigned char)*s;
        if (c == '"') fputs("\\\"", j->out);
        else if (c == '\\') fputs("\\\\", j->out);
        else if (c < 0x20 || c >= 0x80) {
            fputs("\\u00", j->out);
            fputc(kHex[c >> 4], j->out);
            fputc(kHex[c & 15], j->out);
        } else fputc(c, j->out);
    }
    fputc('"', j->out);
}

/* start a member (key may be NULL for array elements) */
static void j_member(Json* j, const char* key)
{
    fputs(j->first ? "\n" : ",\n", j->out);
    j->first = 0;
    j_indent(j, j->level);
    if (key) {
        j_string(j, key);
        fputs(": ", j->out);
    }
}

static void j_open(Json* j, const char* key, char bracket)
{
    j_member(j, key);
    fputc(bracket, j->out);
    j->level++;
    j->first = 1;
}

static void j_close(Json* j, char bracket)
{
    j->level--;
    fputc('\n', j->out);
    j_indent(j, j->level);
    fputc(bracket, j->out);
    j->first = 0;
}

static void j_str(Json* j, const char* key, const char* v)
{
    j_member(j, key);
    j_string(j, v);
}

static void j_int(Json* j, const char* key, long long v)
{
    j_member(j, key);
    fprintf(j->out, "%lld", v);
}

/* NStr::DoubleToStringPosix with DBL_DIG digits */
static void j_double(Json* j, const char* key, double v)
{
    j_member(j, key);
    char buf[64];
    snprintf(buf, sizeof buf, "%.15g", v);
    fputs(buf, j->out);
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

/* CShowBlastDefline::GetSeqIdListString(ids, show_gi = true) */
void fmt_id_list_string(const Defline* d, Buf* out)
{
    int gi = seqid_gi_index(d->ids, d->nids);
    int best = seqid_best_index(d->ids, d->nids);
    if (gi >= 0) seqid_fasta_string(&d->ids[gi], out);
    if (best >= 0 && d->ids[best].type != SID_GI) {
        if (gi >= 0) buf_putc(out, '|');
        if (d->ids[best].type == SID_LOCAL) seqid_label_content(&d->ids[best], 0, out);
        else seqid_fasta_string(&d->ids[best], out);
    }
}

/* CAlignFormatUtil::GetLabel(id): the tag of a general id, else the
   accession without version */
void fmt_accession(const SeqId* id, Buf* out)
{
    if (id->type == SID_GENERAL) {
        if (id->is_num) {
            char tmp[32];
            snprintf(tmp, sizeof tmp, "%lld", (long long)id->num);
            buf_put(out, tmp, strlen(tmp));
        } else if (id->str) {
            buf_put(out, id->str, strlen(id->str));
        }
        if (out->len) return;
    }
    seqid_label_content(id, 0, out);
}

static void put_cstr(Json* j, const char* key, Buf* b)
{
    buf_putc(b, 0);
    j_str(j, key, (const char*)b->data);
}

static void write_hsp(Formatter* t, Json* j, const QueryBatch* b, int qidx, const BlastHSP* h,
                      int num, Subject* s, Aln* a, const MaskRange* masks, int nmasks)
{
    Program prog = t->info.program;
    fmt_build_alignment(t, b, qidx, h, s, a);
    int len = a->length;
    j_open(j, NULL, '{');
    j_int(j, "num", num);
    j_double(j, "bit_score", six_digits(h->bit_score));
    j_int(j, "score", h->score);
    j_double(j, "evalue", six_digits(h->evalue < 1.0e-180 ? 0.0 : h->evalue));
    j_int(j, "identity", a->ident);
    /* s_SeqAlignToXMLHsp: midline and positives with the XML2 matrix */
    Buf q = {0}, mid = {0};
    int positives = 0;
    buf_put(&q, a->q.data, a->q.len);
    for (int i = 0; i < len; i++) {
        char c1 = (char)a->q.data[i], c2 = (char)a->s.data[i];
        char m = ' ';
        if (c1 == c2) {
            m = prog == P_BLASTN ? '|' : c1;
            positives++;
        } else if (prog != P_BLASTN && t->have_matrix && (unsigned char)c1 < 128 &&
                   (unsigned char)c2 < 128 && t->xml_matrix[(int)c1][(int)c2] > 0) {
            m = '+';
            positives++;
        }
        buf_putc(&mid, (unsigned char)m);
    }
    if (prog != P_BLASTN) j_int(j, "positive", positives);
    /* Seq-align coordinates: from <= to, except a blastn minus strand
       subject (shown from its end) */
    int qlo = a->qstart < a->qend ? a->qstart : a->qend;
    int qhi = a->qstart < a->qend ? a->qend : a->qstart;
    int slo = a->sstart < a->send ? a->sstart : a->send;
    int shi = a->sstart < a->send ? a->send : a->sstart;
    j_int(j, "query_from", qlo);
    j_int(j, "query_to", qhi);
    if (prog == P_BLASTN) j_str(j, "query_strand", "Plus");
    if (prog == P_BLASTX || prog == P_TBLASTX) j_int(j, "query_frame", a->qframe);
    if (prog == P_BLASTN && h->query.frame < 0) {
        j_int(j, "hit_from", shi);
        j_int(j, "hit_to", slo);
    } else {
        j_int(j, "hit_from", slo);
        j_int(j, "hit_to", shi);
    }
    if (prog == P_BLASTN) j_str(j, "hit_strand", h->query.frame < 0 ? "Minus" : "Plus");
    if (prog == P_TBLASTN || prog == P_TBLASTX) j_int(j, "hit_frame", a->sframe);
    j_int(j, "align_len", len);
    j_int(j, "gaps", a->gaps);

    /* s_MaskQuerySeq: a mask counts if its start (in alignment order) lies
       in the aligned query range; it then covers the residues it overlaps */
    if (nmasks) {
        int frame = fmt_mask_frame(t, a);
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
        int minus = frame < 0;
        for (int k = 0; k < nmasks; k++) {
            if (masks[k].frame != frame) continue;
            int edge = minus ? masks[k].to : masks[k].from;
            if (edge < qlo - 1 || edge > qhi - 1) continue;
            for (int i = 0; i < len; i++) {
                if (q.data[i] == '-') continue;
                if (hi[i] >= masks[k].from && lo[i] <= masks[k].to)
                    q.data[i] = (unsigned char)tolower(q.data[i]);
            }
        }
        free(lo);
        free(hi);
    }
    put_cstr(j, "qseq", &q);
    Buf sb = {0};
    buf_put(&sb, a->s.data, a->s.len);
    put_cstr(j, "hseq", &sb);
    put_cstr(j, "midline", &mid);
    buf_free(&q);
    buf_free(&sb);
    buf_free(&mid);
    j_close(j, '}');
}

static void write_hit(Formatter* t, Json* j, const QueryBatch* b, int qidx, BlastHSPList* hsl,
                      int num, Aln* a, const MaskRange* masks, int nmasks)
{
    Subject s;
    fmt_subject_load(t, &s, hsl->oid);
    j_open(j, NULL, '{');
    j_int(j, "num", num);
    j_open(j, "description", '[');
    Buf v = {0};
    int lost = 0; /* a taxid missing from the taxdb: NCBI's exception */
    for (int i = 0; s.ok && i < s.ds.n && !lost; i++) {
        const Defline* d = &s.ds.lines[i];
        TaxNames nm;
        if (d->has_taxid && d->taxid != 0 && taxdb_found() && !taxdb_lookup(d->taxid, &nm, NULL)) {
            lost = 1;
            break;
        }
        j_open(j, NULL, '{');
        v.len = 0;
        if (d->bl2seq) fmt_bl2seq_id(d, t->info.db->is_prot, &v);
        else fmt_id_list_string(d, &v);
        put_cstr(j, "id", &v);
        int best = d->bl2seq ? -1 : seqid_best_index(d->ids, d->nids);
        if (best >= 0) {
            v.len = 0;
            fmt_accession(&d->ids[best], &v);
            if (v.len) put_cstr(j, "accession", &v);
        }
        if (d->bl2seq && !*d->title && t->info.db->is_prot)
            j_str(j, "title", "unnamed protein product");
        else if (d->title) j_str(j, "title", d->title);
        if (d->has_taxid && d->taxid != 0) {
            j_int(j, "taxid", d->taxid);
            if (taxdb_found()) {
                char* sci = xstrndup(nm.sci.p, nm.sci.n);
                j_str(j, "sciname", sci);
                free(sci);
            }
        }
        j_close(j, '}');
    }
    if (lost) {
        /* s_SeqAlignToXMLHit's catch: the deflines written so far, then
           one with just the subject's Seq-id (GetSequenceLengthAndId: a gi
           if there is one, else the first id) */
        const SeqId* id = NULL;
        for (int i = 0; i < s.ds.n && !id; i++) {
            int g = seqid_gi_index(s.ds.lines[i].ids, s.ds.lines[i].nids);
            if (g >= 0) id = &s.ds.lines[i].ids[g];
        }
        if (!id && s.ds.lines[0].nids) id = &s.ds.lines[0].ids[0];
        j_open(j, NULL, '{');
        v.len = 0;
        if (id) seqid_fasta_string(id, &v);
        put_cstr(j, "id", &v);
        j_close(j, '}');
    }
    buf_free(&v);
    j_close(j, ']');
    j_int(j, "len", s.len);
    j_open(j, "hsps", '[');
    for (int h = 0; h < hsl->hspcnt; h++)
        write_hsp(t, j, b, qidx, hsl->hsp_array[h], h + 1, &s, a, masks, nmasks);
    j_close(j, ']');
    j_close(j, '}');
    fmt_subject_free(&s);
}

/* ------------------------------------------------------------------ */
/* report                                                              */
/* ------------------------------------------------------------------ */

static void write_params(Formatter* t, Json* j)
{
    const SearchInfo* in = &t->info;
    j_open(j, "params", '{');
    if (in->matrix && *in->matrix) j_str(j, "matrix", in->matrix);
    j_double(j, "expect", in->evalue);
    if (in->reward) j_int(j, "sc_match", in->reward);
    if (in->penalty) j_int(j, "sc_mismatch", in->penalty);
    if (in->gapped) {
        j_int(j, "gap_open", in->gap_open);
        j_int(j, "gap_extend", in->gap_extend);
    }
    if (in->filter_string && *in->filter_string) j_str(j, "filter", in->filter_string);
    if (in->cbs) j_int(j, "cbs", in->cbs);
    if (in->program == P_BLASTX || in->program == P_TBLASTX)
        j_int(j, "query_gencode", in->query_gencode);
    if (in->program == P_TBLASTN || in->program == P_TBLASTX)
        j_int(j, "db_gencode", in->db_gencode);
    j_close(j, '}');
}

static void write_stat(Formatter* t, Json* j, const QueryBatch* b, int qidx)
{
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
    j_open(j, "stat", '{');
    if (!t->info.bl2seq) {
        j_int(j, "db_num", t->info.db->num_seqs);
        j_int(j, "db_len", t->info.db->seq_len);
    }
    j_int(j, "hsp_len", adj);
    j_int(j, "eff_space", space);
    j_double(j, "kappa", kappa);
    j_double(j, "lambda", lambda);
    j_double(j, "entropy", entropy);
    j_close(j, '}');
}

static void write_report(Formatter* t, const QueryBatch* b, int qidx, const BlastHitList* hl)
{
    const Query* q = &b->queries[qidx];
    const SearchInfo* in = &t->info;
    Json jj = {t->out, 1, 1}, *j = &jj;
    char tmp[64];
    /* the report object: CBlastOStreamJson indents its members one level
       deeper than its braces */
    fputc('{', t->out);
    j->level = 2;
    j_open(j, "report", '{');
    j_str(j, "program", in->program_name);
    snprintf(tmp, sizeof tmp, "%s 2.17.0+", fmt_program_upper(in->program_name));
    j_str(j, "version", tmp);
    j_str(j, "reference", in->megablast ? kRefMegablast : kRefGapped);
    j_open(j, "search_target", '{');
    if (in->bl2seq) {
        /* the local ids of the -subject sequences */
        j_open(j, "subjects", '[');
        for (int i = 0; i < in->db->num_oids; i++) {
            snprintf(tmp, sizeof tmp, "Subject_%d", i + 1);
            j_str(j, NULL, tmp);
        }
        j_close(j, ']');
    } else {
        j_str(j, "db", in->db_name);
    }
    j_close(j, '}');
    write_params(t, j);
    j_open(j, "results", '{');
    /* -subject: a "bl2seq" list of one search */
    if (in->bl2seq) {
        j_open(j, "bl2seq", '[');
        j_open(j, NULL, '{');
    } else {
        j_open(j, "search", '{');
    }
    snprintf(tmp, sizeof tmp, "Query_%ld", t->queries_done);
    j_str(j, "query_id", tmp);
    /* the title CDeflineGenerator gives a query without one */
    if (*q->defline) j_str(j, "query_title", q->defline);
    else if (in->program == P_BLASTP || in->program == P_TBLASTN)
        j_str(j, "query_title", "unnamed protein product");
    j_int(j, "query_len", q->len);
    MaskRange* masks;
    int nmasks = fmt_query_masks(t, b, qidx, &masks);
    if (nmasks) {
        j_open(j, "query_masking", '[');
        for (int k = 0; k < nmasks; k++) {
            if (masks[k].frame < 0) continue; /* minus strand masks are skipped */
            j_open(j, NULL, '{');
            j_int(j, "from", masks[k].from);
            j_int(j, "to", masks[k].to);
            j_close(j, '}');
        }
        j_close(j, ']');
    }
    int nhits = hl ? hl->hsplist_count : 0;
    j_open(j, "hits", '[');
    Aln a;
    memset(&a, 0, sizeof a);
    for (int k = 0; k < nhits; k++) {
        /* the C++ layer orders each subject's HSPs by e-value, then score */
        if (!t->info.bl2seq) Blast_HSPListSortByEvalue(hl->hsplist_array[k]);
        write_hit(t, j, b, qidx, hl->hsplist_array[k], k + 1, &a, masks, nmasks);
    }
    fmt_aln_free(&a);
    free(masks);
    j_close(j, ']');
    write_stat(t, j, b, qidx);
    {
        /* CBlastFormattingData: the query's messages, then "No hits found";
           a query with messages starts with its id even without errors
           (GetErrorStrings, then " ", then GetWarningStrings) */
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
        if (m.len) {
            buf_putc(&m, 0);
            j_str(j, "message", (const char*)m.data);
        }
        buf_free(&m);
    }
    j_close(j, '}'); /* search */
    if (in->bl2seq) j_close(j, ']');
    j_close(j, '}'); /* results */
    j_close(j, '}'); /* report */
    j->level = 1;
    fputc('\n', t->out);
    j_indent(j, 1);
    fputs("}\n", t->out);
}

void json_write_batch(Formatter* t, const QueryBatch* b, const BlastHSPResults* results)
{
    if (!t->started) {
        fputs("{\n\"BlastOutput2\": [\n", t->out);
        t->started = 1;
    }
    for (int qi = 0; qi < b->nqueries; qi++) {
        const BlastHitList* hl =
            (results && qi < results->num_queries) ? results->hitlist_array[qi] : NULL;
        if (t->queries_done++ > 0) fputs(",\n", t->out);
        write_report(t, b, qi, hl);
    }
}

void json_finish(Formatter* t)
{
    if (!t->started) fputs("{\n\"BlastOutput2\": [\n", t->out);
    fputs("]\n}\n", t->out);
}
