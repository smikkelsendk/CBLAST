/* cblast: BlastSeqSrc implementation over a BlastDb */
#include "seqsrc_db.h"

#include <algo/blast/core/blast_seqsrc_impl.h>
#include <algo/blast/core/blast_util.h>
#include "blastdb.h"
#include "dbfilter.h"
#include "util.h"

#include <stdint.h>
#include <stdlib.h>

static DbSeqSrcData* D(void* p) { return (DbSeqSrcData*)p; }

/* the search totals: with id lists, those of the included sequences */
static Int4 s_num_seqs(void* h, void* x) { (void)x; return (Int4)D(h)->db->search_nseq; }

static Int4 s_num_seqs_stats(void* h, void* x)
{
    (void)x;
    const BlastDb* db = D(h)->db;
    return (Int4)db->stats_nseq;
}

static Int4 s_max_len(void* h, void* x) { (void)x; return D(h)->db->search_max_len; }
/* seqdb knows the minimum length only from a scan of the included
   sequences (id lists), else falls back to this constant */
static Int4 s_min_len(void* h, void* x)
{
    (void)x;
    int m = D(h)->db->search_min_len;
    return m > 0 ? m : BLAST_SEQSRC_MINLENGTH;
}
static Int4 s_avg_len(void* h, void* x) { (void)x; return D(h)->avg_len; }
static Int8 s_tot_len(void* h, void* x) { (void)x; return (Int8)D(h)->db->search_len; }

static Int8 s_tot_len_stats(void* h, void* x)
{
    (void)x;
    const BlastDb* db = D(h)->db;
    return (Int8)db->stats_len;
}

static const char* s_name(void* h, void* x) { (void)x; return D(h)->db->name; }
static Boolean s_is_prot(void* h, void* x) { (void)x; return D(h)->db->is_prot ? TRUE : FALSE; }
/* Partial fetching (traceback decodes only the ranges around the HSPs), with
   the conditions of seqsrc_seqdb: nucleotide databases whose longest sequence
   is at least 5000 bases and whose average length is at least 2048. */
static Boolean s_partial(void* h, void* x)
{
    (void)x;
    const BlastDb* db = D(h)->db;
    if (db->is_prot || db->search_max_len < 5000) return FALSE;
    return D(h)->avg_len >= 2048 ? TRUE : FALSE;
}
static void s_set_range(void* h, BlastSeqSrcSetRangesArg* a) { (void)h; (void)a; }
static void s_set_threads(void* h, int n) { (void)h; (void)n; }

static Int4 s_seq_len(void* h, void* x)
{
    Int4 oid = *(Int4*)x;
    return blastdb_seq_length(D(h)->db, oid);
}

static Int2 s_get_sequence(void* h, BlastSeqSrcGetSeqArg* args)
{
    if (!h || !args) return BLAST_SEQSRC_ERROR;
    const BlastDb* db = D(h)->db;
    Int4 oid = args->oid;
    if (oid < 0 || oid >= db->num_oids) return BLAST_SEQSRC_ERROR;
    /* a sequence whose deflines the id lists all removed */
    if (args->check_oid_exclusion && dbfilter_excluded(db, oid)) return BLAST_SEQSRC_EXCLUDED;

    int copied = (args->encoding == eBlastEncodingNucleotide ||
                  args->encoding == eBlastEncodingNcbi4na);
    int has_sentinel = (args->encoding == eBlastEncodingNucleotide);

    if (args->seq) BlastSequenceBlkClean(args->seq);

    /* the ranges were too small for the traceback: fetch everything */
    if (args->reset_ranges && !db->is_prot)
        args->ranges = BlastSeqSrcSetRangesArgFree(args->ranges);

    Uint1* buf;
    int len;
    if (copied && args->ranges && args->ranges->num_ranges > 0) {
        /* as CSeqDBVol::GetAmbigPartialSeq: a whole-length buffer holding
           only the ranges, each fenced with FENCE_SENTRY bytes that the
           engine detects (and then refetches the whole sequence) */
        len = blastdb_seq_length(db, oid);
        const BlastSeqSrcSetRangesArg* r = args->ranges;
        if (len <= 0 || r->ranges[2 * r->num_ranges - 1] > len) return BLAST_SEQSRC_ERROR;
        buf = xmalloc((size_t)len + 5);
        Uint1* seq = buf + (has_sentinel ? 1 : 0);
        for (int i = 0; i < r->num_ranges; i++) {
            int b = r->ranges[2 * i], e = r->ranges[2 * i + 1];
            if (b) seq[b - 1] = FENCE_SENTRY;
            if (e < len) seq[e] = FENCE_SENTRY;
        }
        for (int i = 0; i < r->num_ranges; i++) {
            int b = r->ranges[2 * i], e = r->ranges[2 * i + 1];
            if (b < 0) b = 0;
            if (e > len) e = len;
            if (b < e) blastdb_nucl_range(db, oid, b, e, has_sentinel, seq + b);
        }
        if (has_sentinel) buf[0] = buf[len + 1] = 15;
    } else if (copied) {
        /* only nucleotide databases are fetched in these encodings */
        buf = blastdb_nucl_sequence(db, oid, has_sentinel, &len);
    } else {
        const unsigned char* p;
        len = blastdb_raw_sequence(db, oid, &p);
        buf = (Uint1*)p;
    }
    if (len <= 0) {
        if (copied) free(buf);
        return BLAST_SEQSRC_ERROR;
    }

    BlastSetUp_SeqBlkNew(buf, len, &args->seq, copied ? TRUE : FALSE);
    /* NCBI4NA has no sentinel: sequence starts at the buffer start */
    if (copied && !has_sentinel) args->seq->sequence = args->seq->sequence_start;
    /* memory-mapped data: mark as allocated so the engine calls
       ReleaseSequence, which clears it again (as seqsrc_seqdb does) */
    if (!copied) args->seq->sequence_allocated = TRUE;
    args->seq->oid = oid;
    return BLAST_SEQSRC_SUCCESS;
}

static void s_release_sequence(void* h, BlastSeqSrcGetSeqArg* args)
{
    (void)h;
    if (!args) return;
    /* as seqsrc_seqdb: the ranges belong to the fetch and end with it */
    if (args->ranges) args->ranges = BlastSeqSrcSetRangesArgFree(args->ranges);
    if (!args->seq) return;
    if (args->seq->sequence_allocated) {
        /* points into the mapped file: nothing to free */
        args->seq->sequence_allocated = FALSE;
        args->seq->sequence = NULL;
    }
}

static Int2 s_next_chunk(void* h, BlastSeqSrcIterator* itr)
{
    DbSeqSrcData* d = D(h);
    int total = d->db->num_oids;
    int begin = __atomic_fetch_add(&d->next_chunk_oid, (int)itr->chunk_sz,
                                   __ATOMIC_SEQ_CST);
    if (begin >= total) {
        itr->oid_range[0] = itr->oid_range[1] = total;
        return BLAST_SEQSRC_EOF;
    }
    int end = begin + (int)itr->chunk_sz;
    if (end > total || end < begin) end = total;
    itr->oid_range[0] = begin;
    itr->oid_range[1] = end;
    itr->itr_type = eOidRange;
    itr->current_pos = (unsigned int)begin;
    return BLAST_SEQSRC_SUCCESS;
}

static Int4 s_iter_next(void* h, BlastSeqSrcIterator* itr)
{
    const BlastDb* db = D(h)->db;
    for (;;) {
        if (itr->current_pos == UINT32_MAX) {
            Int2 st = s_next_chunk(h, itr);
            if (st != BLAST_SEQSRC_SUCCESS) return st;
        }
        Int4 oid = (Int4)itr->current_pos;
        itr->current_pos++;
        if (itr->current_pos >= (unsigned int)itr->oid_range[1])
            itr->current_pos = UINT32_MAX; /* fetch a new chunk next time */
        if (dbfilter_included(db, oid)) return oid; /* skip OIDs the id lists exclude */
    }
}

static void s_reset_chunks(void* h)
{
    __atomic_store_n(&D(h)->next_chunk_oid, 0, __ATOMIC_SEQ_CST);
}

static BlastSeqSrc* s_delete(BlastSeqSrc* s)
{
    (void)s; /* data is owned by the caller */
    return NULL;
}

static BlastSeqSrc* s_ctor(BlastSeqSrc* s, void* arg)
{
    _BlastSeqSrcImpl_SetDeleteFnPtr(s, &s_delete);
    _BlastSeqSrcImpl_SetCopyFnPtr(s, NULL);
    _BlastSeqSrcImpl_SetDataStructure(s, arg);
    _BlastSeqSrcImpl_SetSetNumberOfThreads(s, &s_set_threads);
    _BlastSeqSrcImpl_SetGetNumSeqs(s, &s_num_seqs);
    _BlastSeqSrcImpl_SetGetNumSeqsStats(s, &s_num_seqs_stats);
    _BlastSeqSrcImpl_SetGetMaxSeqLen(s, &s_max_len);
    _BlastSeqSrcImpl_SetGetMinSeqLen(s, &s_min_len);
    _BlastSeqSrcImpl_SetGetAvgSeqLen(s, &s_avg_len);
    _BlastSeqSrcImpl_SetGetTotLen(s, &s_tot_len);
    _BlastSeqSrcImpl_SetGetTotLenStats(s, &s_tot_len_stats);
    _BlastSeqSrcImpl_SetGetName(s, &s_name);
    _BlastSeqSrcImpl_SetGetIsProt(s, &s_is_prot);
    _BlastSeqSrcImpl_SetGetSupportsPartialFetching(s, &s_partial);
    _BlastSeqSrcImpl_SetSetSeqRange(s, &s_set_range);
    _BlastSeqSrcImpl_SetGetSequence(s, &s_get_sequence);
    _BlastSeqSrcImpl_SetGetSeqLen(s, &s_seq_len);
    _BlastSeqSrcImpl_SetReleaseSequence(s, &s_release_sequence);
    _BlastSeqSrcImpl_SetIterNext(s, &s_iter_next);
    _BlastSeqSrcImpl_SetResetChunkIterator(s, &s_reset_chunks);
    return s;
}

BlastSeqSrc* db_seqsrc_new(DbSeqSrcData* data, const BlastDb* db)
{
    data->db = db;
    data->next_chunk_oid = 0;
    data->avg_len = (int)(db->search_len / (db->search_nseq > 1 ? db->search_nseq : 1));
    BlastSeqSrcNewInfo info;
    info.constructor = &s_ctor;
    info.ctor_argument = data;
    return BlastSeqSrcNew(&info);
}
