/* cblast: -subject / -subject_loc (see subjects.h) */
#include "subjects.h"
#include <algo/blast/core/blast_encoding.h>
#include <algo/blast/core/blast_seqsrc_impl.h>
#include <algo/blast/core/blast_util.h>
#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "fasta.h"
#include "ncbi_random.h"
#include "search.h"
#include "util.h"

/* ------------------------------------------------------------------ */
/* -subject_loc                                                        */
/* ------------------------------------------------------------------ */

/* a CBlastException as blast_app_util reports it */
static void engine_error(const char* fmt, ...) CB_NORETURN CB_PRINTF(1, 2);
static void engine_error(const char* fmt, ...)
{
    va_list ap;
    fputs("BLAST engine error: ", stderr);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    exit(3);
}

/* NStr::StringToInt: an optional sign and decimal digits only */
static int parse_int(const char* s, size_t n, int* out)
{
    char tmp[32];
    if (n == 0 || n >= sizeof tmp) return 0;
    memcpy(tmp, s, n);
    tmp[n] = 0;
    const char* p = tmp;
    if (*p == '+' || *p == '-') p++;
    if (!*p) return 0;
    for (const char* q = p; *q; q++)
        if (!isdigit((unsigned char)*q)) return 0;
    errno = 0;
    long v = strtol(tmp, NULL, 10);
    if (errno || v < INT_MIN || v > INT_MAX) return 0;
    *out = (int)v;
    return 1;
}

/* ParseSequenceRange: "start-stop", 1-based; returns the 0-based range */
static void parse_range(const char* s, int* from, int* to)
{
    static const char kPrefix[] = "Invalid specification of subject location";
    const char* dash = strchr(s, '-');
    /* NStr::Split on '-' must give exactly two non-empty tokens */
    if (!dash || dash == s || !dash[1] || strchr(dash + 1, '-'))
        engine_error("%s (Format: start-stop)", kPrefix);
    int a, b;
    if (!parse_int(s, (size_t)(dash - s), &a) || !parse_int(dash + 1, strlen(dash + 1), &b))
        engine_error("%s: cannot convert '%s' to an integer", kPrefix, s);
    if (a <= 0 || b <= 0)
        engine_error("%s (range elements cannot be less than or equal to 0)", kPrefix);
    if (a == b) engine_error("%s (range cannot be empty)", kPrefix);
    if (a > b) engine_error("%s (start cannot be larger than stop)", kPrefix);
    *from = a - 1;
    *to = b - 1;
}

/* ------------------------------------------------------------------ */
/* the engine's view of a subject (SetupSubjects_OMF)                  */
/* ------------------------------------------------------------------ */

/* CBlastSeqVectorOM::GetCompressedPlusStrand (s_Ncbi4naToNcbi2na, which
   resolves ambiguities with a CRandom seeded with the length) followed by
   CompressNcbi2na */
static Uint1* compress_ncbi2na(const unsigned char* na4, int len)
{
    static const unsigned char ctable[16] = {0xFF, 0, 1, 0xFF, 2, 0xFF, 0xFF, 0xFF,
                                             3, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF};
    unsigned char* two = xmalloc((size_t)len + 1);
    NcbiRandom rnd;
    ncbi_random_seed(&rnd, (uint32_t)len);
    for (int i = 0; i < len; i++) {
        unsigned char b = na4[i] & 0xF, c = ctable[b];
        if (c != 0xFF) {
            two[i] = c;
        } else if (b == 0 || b == 0xF) {
            two[i] = (unsigned char)(ncbi_random_get(&rnd) & 3);
        } else {
            int bits = (b & 1) + ((b >> 1) & 1) + ((b >> 2) & 1) + ((b >> 3) & 1);
            int pick = (int)(ncbi_random_get(&rnd) % (uint32_t)bits);
            for (int j = 0; j < 4; j++) {
                if (!(b & (1 << j))) continue;
                if (!pick) {
                    two[i] = (unsigned char)j;
                    break;
                }
                pick--;
            }
        }
    }
    int n = len / 4 + 1, i = 0, ci;
    Uint1* out = xmalloc((size_t)n);
    for (ci = 0; ci < n - 1; ci++, i += 4)
        out[ci] = (Uint1)((two[i] & 3) << 6 | (two[i + 1] & 3) << 4 |
                          (two[i + 2] & 3) << 2 | (two[i + 3] & 3));
    out[ci] = 0;
    for (; i < len; i++) out[ci] |= (Uint1)((two[i] & 3) << (6 - 2 * (i % 4)));
    out[ci] |= (Uint1)(len % 4);
    free(two);
    return out;
}

/* s_SeqLoc2MaskedSubjRanges + BlastSeqBlkSetSeqRanges: the lower-case runs
   (inclusive) relative to the searched part. As in NCBI, the pairs are
   read one Int4 shifted, so the ranges searched are [prev_to, next_from):
   the last letter of each masked run is not masked. */
static void set_lcase_ranges(BLAST_SequenceBlk* blk, const int (*runs)[2], int nruns,
                             int from, int len)
{
    Int4* pairs = xmalloc(sizeof(Int4) * (2 * (size_t)nruns + 2));
    int n = 0;
    for (int i = 0; i < nruns; i++) {
        int lo = runs[i][0] > from ? runs[i][0] - from : 0;
        int hi = runs[i][1] - from < len - 1 ? runs[i][1] - from : len - 1;
        if (runs[i][1] >= from && lo < len) {
            pairs[1 + 2 * n] = lo;
            pairs[2 + 2 * n] = hi;
            n++;
        }
    }
    if (n) {
        blk->length = len;
        pairs[0] = 0;
        pairs[1 + 2 * n] = len;
        BlastSeqBlkSetSeqRanges(blk, (SSeqRange*)pairs, (Uint4)n + 1, TRUE, eSoftSubjMasking);
    }
    free(pairs);
}

static BLAST_SequenceBlk* make_blk(const SubjectSeq* s, const Query* q, EBlastProgramType ptype,
                                   int lcase)
{
    BLAST_SequenceBlk* blk = NULL;
    BlastSeqBlkNew(&blk);
    int len = s->to - s->from + 1;
    const unsigned char* part = s->seq + s->from;
    if (Blast_SubjectIsProtein(ptype)) {
        Uint1* buf = xmalloc((size_t)len + 2);
        /* s->seq has a leading sentinel; GetSequenceProtein makes O an X */
        for (int i = 0; i < len; i++)
            buf[1 + i] = part[1 + i] == AMINOACID_TO_NCBISTDAA['O'] ? AMINOACID_TO_NCBISTDAA['X']
                                                                   : part[1 + i];
        buf[0] = buf[len + 1] = kProtSentinel;
        if (lcase && q->nlcase) set_lcase_ranges(blk, (const int(*)[2])q->lcase, q->nlcase, s->from, len);
        BlastSeqBlkSetSequence(blk, buf, len);
        return blk;
    }
    int translated = Blast_SubjectIsTranslated(ptype);
    Uint1* buf;
    if (translated) {
        /* ncbi4na without sentinels */
        buf = xmalloc((size_t)len + 1);
        memcpy(buf, part, (size_t)len);
        blk->subject_strand = 3; /* eNa_strand_both */
    } else {
        buf = xmalloc((size_t)len + 2);
        buf[0] = buf[len + 1] = kNuclSentinel;
        for (int i = 0; i < len; i++) buf[1 + i] = NCBI4NA_TO_BLASTNA[part[i]];
    }
    if (lcase && q->nlcase) set_lcase_ranges(blk, (const int(*)[2])q->lcase, q->nlcase, s->from, len);
    BlastSeqBlkSetSequence(blk, buf, len);
    BlastSeqBlkSetCompressedSequence(blk, compress_ncbi2na(part, len));
    return blk;
}

/* ------------------------------------------------------------------ */
/* reading                                                             */
/* ------------------------------------------------------------------ */

void subjects_read(SubjectSet* set, BlastDb* db, const char* path, EBlastProgramType ptype,
                   const char* loc, int lcase, const char* program, const Uint1* gen_code)
{
    memset(set, 0, sizeof *set);
    memset(db, 0, sizeof *db);
    set->is_prot = Blast_SubjectIsProtein(ptype) ? 1 : 0;
    int lfrom = 0, lto = 0;
    if (loc) parse_range(loc, &lfrom, &lto);

    FastaReader fr;
    FastaRecord rec = {0};
    fasta_open(&fr, path);
    fr.keep_case = lcase;
    fr.alphabet = set->is_prot ? FASTA_PROT : FASTA_NUCL;
    int cap = 0;
    Query q;
    while (fasta_next(&fr, &rec)) {
        sequence_from_fasta(!set->is_prot, &rec, &q, set->n, "Subject");
        if (set->n == cap) {
            cap = cap ? 2 * cap : 16;
            set->s = xrealloc(set->s, (size_t)cap * sizeof *set->s);
        }
        SubjectSeq* s = &set->s[set->n];
        memset(s, 0, sizeof *s);
        s->title = q.defline;
        q.defline = NULL;
        s->len = q.len;
        if (set->is_prot) {
            s->seq = xmalloc((size_t)q.len + 2);
            s->seq[0] = s->seq[q.len + 1] = kProtSentinel;
            for (int i = 0; i < q.len; i++) {
                unsigned char c = (unsigned char)q.seq[i];
                s->seq[1 + i] = AMINOACID_TO_NCBISTDAA[c]; /* O is kept for display */
            }
        } else {
            s->seq = xmalloc((size_t)q.len + 1);
            for (int i = 0; i < q.len; i++)
                s->seq[i] = IUPACNA_TO_NCBI4NA[(unsigned char)q.seq[i]];
        }
        /* CBlastFastaInputSource::x_FastaToSeqLoc */
        if ((unsigned)lfrom > (unsigned)q.len)
        {
            fputs("BLAST query/options error: Invalid from coordinate (greater than sequence "
                  "length)\nPlease refer to the BLAST+ user manual.\n", stderr);
            exit(1);
        }
        s->from = lfrom;
        s->to = (lto > 0 && lto < q.len) ? lto : q.len - 1;
        if (q.len == 0) {
            /* SetupSubjects_OMF skips it, with a warning, but it still
               counts as a sequence (of length 0) */
            fprintf(stderr, "Warning: [%s] Subject_%d %s: Subject sequence contains no data\n",
                    program, set->n + 1, s->title);
            BlastSeqBlkNew(&s->blk);
        } else {
            s->blk = make_blk(s, &q, ptype, lcase);
            if (Blast_SubjectIsTranslated(ptype)) s->blk->gen_code_string = (Uint1*)gen_code;
        }
        if (lcase) {
            s->lcase = q.lcase;
            s->nlcase = q.nlcase;
            q.lcase = NULL;
        }
        free(q.id);
        free(q.seq);
        free(q.lcase);
        set->n++;
    }
    fasta_close(&fr);
    fasta_record_free(&rec);
    if (set->n == 0) die("No sequences in the subject file '%s'", path);

    /* CMultiSeqInfo: dbscan mode totals over the searched parts */
    int64_t total = 0;
    for (int i = 0; i < set->n; i++) {
        int l = set->s[i].blk->length;
        total += l;
        if (l > set->max_len) set->max_len = l;
    }
    set->avg_len = (int)(Uint4)(total / set->n);

    db->is_prot = set->is_prot;
    db->subj = set;
    db->num_oids = set->n;
    db->num_seqs = set->n;
    db->seq_len = total;
    db->total_len = (uint64_t)total;
    db->max_len = set->max_len;
    db->search_nseq = db->num_seqs;
    db->search_len = db->seq_len;
    db->search_max_len = db->max_len;
    size_t n = strlen(path) + 64;
    db->name = xmalloc(n);
    snprintf(db->name, n, "User specified sequence set (Input: %s)", path);
    db->title = xmalloc(n);
    snprintf(db->title, n, "User specified sequence set (Input: %s).", path);
}

void subjects_free(SubjectSet* set, BlastDb* db)
{
    for (int i = 0; i < set->n; i++) {
        free(set->s[i].title);
        free(set->s[i].seq);
        free(set->s[i].lcase);
        BlastSequenceBlkFree(set->s[i].blk);
    }
    free(set->s);
    free(db->name);
    free(db->title);
    memset(set, 0, sizeof *set);
    memset(db, 0, sizeof *db);
}

/* ------------------------------------------------------------------ */
/* BlastSeqSrc (seqsrc_multiseq.cpp)                                   */
/* ------------------------------------------------------------------ */

static SubjectSet* S(void* h) { return (SubjectSet*)h; }

static Int4 s_num_seqs(void* h, void* x) { (void)x; return S(h)->n; }
static Int4 s_zero(void* h, void* x) { (void)h; (void)x; return 0; }
static Int8 s_zero8(void* h, void* x) { (void)h; (void)x; return 0; }
static Int4 s_max_len(void* h, void* x) { (void)x; return S(h)->max_len; }
static Int4 s_avg_len(void* h, void* x) { (void)x; return S(h)->avg_len; }
static Int4 s_min_len(void* h, void* x)
{
    (void)x;
    Int4 m = INT4_MAX;
    for (int i = 0; i < S(h)->n; i++)
        if (S(h)->s[i].blk->length < m) m = S(h)->s[i].blk->length;
    return m < BLAST_SEQSRC_MINLENGTH ? BLAST_SEQSRC_MINLENGTH : m;
}
static Int8 s_tot_len(void* h, void* x)
{
    (void)x;
    Int8 t = 0;
    for (int i = 0; i < S(h)->n; i++) t += S(h)->s[i].blk->length;
    return t;
}
static const char* s_name(void* h, void* x) { (void)h; (void)x; return ""; }
static Boolean s_is_prot(void* h, void* x) { (void)x; return S(h)->is_prot ? TRUE : FALSE; }
static Int4 s_seq_len(void* h, void* x)
{
    Int4 i = *(Int4*)x;
    if (i < 0 || i >= S(h)->n) return BLAST_SEQSRC_ERROR;
    return S(h)->s[i].blk->length;
}

static Int2 s_get_sequence(void* h, BlastSeqSrcGetSeqArg* args)
{
    if (!args || S(h)->n == 0) return BLAST_SEQSRC_ERROR;
    Int4 i = args->oid;
    if (i >= S(h)->n) return BLAST_SEQSRC_EOF;
    BlastSequenceBlkCopy(&args->seq, S(h)->s[i].blk);
    /* the uncompressed buffer for the traceback: with a sentinel for
       blastn, without for the translated programs */
    if (args->encoding == eBlastEncodingNucleotide)
        args->seq->sequence = args->seq->sequence_start + 1;
    else if (args->encoding == eBlastEncodingNcbi4na)
        args->seq->sequence = args->seq->sequence_start;
    args->seq->oid = i;
    return BLAST_SEQSRC_SUCCESS;
}

static void s_release_sequence(void* h, BlastSeqSrcGetSeqArg* args)
{
    (void)h;
    if (args->seq->sequence_start_allocated) sfree(args->seq->sequence_start);
}

static Int4 s_iter_next(void* h, BlastSeqSrcIterator* itr)
{
    if (itr->current_pos == UINT4_MAX) itr->current_pos = 0;
    if (itr->current_pos >= (Uint4)S(h)->n) return BLAST_SEQSRC_EOF;
    return (Int4)itr->current_pos++;
}

static void s_reset_chunks(void* h) { (void)h; }

static BlastSeqSrc* s_ctor(BlastSeqSrc* s, void* arg)
{
    _BlastSeqSrcImpl_SetDataStructure(s, arg);
    _BlastSeqSrcImpl_SetGetNumSeqs(s, &s_num_seqs);
    _BlastSeqSrcImpl_SetGetNumSeqsStats(s, &s_zero);
    _BlastSeqSrcImpl_SetGetMaxSeqLen(s, &s_max_len);
    _BlastSeqSrcImpl_SetGetMinSeqLen(s, &s_min_len);
    _BlastSeqSrcImpl_SetGetAvgSeqLen(s, &s_avg_len);
    _BlastSeqSrcImpl_SetGetTotLen(s, &s_tot_len);
    _BlastSeqSrcImpl_SetGetTotLenStats(s, &s_zero8);
    _BlastSeqSrcImpl_SetGetName(s, &s_name);
    _BlastSeqSrcImpl_SetGetIsProt(s, &s_is_prot);
    _BlastSeqSrcImpl_SetGetSequence(s, &s_get_sequence);
    _BlastSeqSrcImpl_SetGetSeqLen(s, &s_seq_len);
    _BlastSeqSrcImpl_SetIterNext(s, &s_iter_next);
    _BlastSeqSrcImpl_SetResetChunkIterator(s, &s_reset_chunks);
    _BlastSeqSrcImpl_SetReleaseSequence(s, &s_release_sequence);
    return s;
}

BlastSeqSrc* subjects_seqsrc_new(SubjectSet* set)
{
    BlastSeqSrcNewInfo info;
    info.constructor = &s_ctor;
    info.ctor_argument = set;
    return BlastSeqSrcNew(&info);
}

/* ------------------------------------------------------------------ */
/* coordinates                                                         */
/* ------------------------------------------------------------------ */

int subjects_display_masks(const SubjectSet* set, const BlastHSPList* hsl, int (**out)[2])
{
    *out = NULL;
    if (hsl->oid < 0 || hsl->oid >= set->n) return 0;
    const SubjectSeq* s = &set->s[hsl->oid];
    int n = 0;
    for (int i = 0; i < s->nlcase; i++) {
        for (int k = 0; k < hsl->hspcnt; k++) {
            const BlastSeg* g = &hsl->hsp_array[k]->subject;
            /* TSeqRange(offset, end) of the engine's coordinates */
            int lo = g->offset - s->from, hi = g->end - s->from;
            if (s->lcase[i][0] <= hi && lo <= s->lcase[i][1]) {
                if (!*out) *out = xmalloc((size_t)s->nlcase * sizeof **out);
                (*out)[n][0] = s->lcase[i][0];
                (*out)[n][1] = s->lcase[i][1];
                n++;
                break;
            }
        }
    }
    return n;
}

void subjects_remap(const SubjectSet* set, BlastHSPResults* results, EBlastProgramType ptype)
{
    if (!results) return;
    int translated = Blast_SubjectIsTranslated(ptype);
    for (int q = 0; q < results->num_queries; q++) {
        BlastHitList* hl = results->hitlist_array[q];
        if (!hl) continue;
        for (int i = 0; i < hl->hsplist_count; i++) {
            BlastHSPList* l = hl->hsplist_array[i];
            if (!l || l->oid < 0 || l->oid >= set->n) continue;
            const SubjectSeq* s = &set->s[l->oid];
            /* BlastHitList2SeqAlign_OMF sorts before RemapAlignToLoc; the
               formatters do not sort again (the frames change below) */
            Blast_HSPListSortByEvalue(l);
            for (int k = 0; k < l->hspcnt; k++) {
                BlastSeg* g = &l->hsp_array[k]->subject;
                int shift;
                if (!translated) {
                    shift = s->from;
                } else {
                    /* the same codons as a frame of the whole sequence */
                    int f = g->frame, x;
                    if (f > 0) {
                        x = s->from + f - 1;
                        g->frame = (Int2)(x % 3 + 1);
                    } else {
                        x = (s->len - 1 - s->to) + (-f - 1);
                        g->frame = (Int2)(-(x % 3 + 1));
                    }
                    shift = x / 3;
                }
                g->offset += shift;
                g->end += shift;
                g->gapped_start += shift;
            }
        }
    }
}
