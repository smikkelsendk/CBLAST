/* cblast: internals shared by the output formats (tabular.c, report.c,
 * json.c): the formatter state, subject loading and the alignment strings
 * as NCBI's formatters build them. */
#ifndef CBLAST_FORMAT_INT_H
#define CBLAST_FORMAT_INT_H

#include "format.h"
#include "seqid.h"
#include "util.h"

typedef enum { FMT_TABULAR, FMT_REPORT, FMT_JSON, FMT_XML } FormatKind;

struct Formatter {
    FILE* out;
    FormatKind kind;
    int fmt; /* the -outfmt number */
    /* tabular */
    char sep;
    int* fields; /* Field values (tabular.c) */
    int nfields;
    int need_seq; /* alignment strings needed */
    SearchInfo info;
    long queries_done;
    int started; /* report header / JSON opening written */
    int matrix[128][128]; /* ASCII positives matrix, -1000 = none */
    /* the JSON report's: the plain unpacked matrix (CBlastFormattingMatrix
       of data4xml2format.cpp), where U is not scored like C */
    int xml_matrix[128][128];
    char qcodon[4096], scodon[4096]; /* ncbi4na triplet -> amino acid */
    int have_matrix;
    /* letters derived from one query, reused for all its HSPs: the reverse
       complement (blastn) and the six translated frames (blastx, tblastx);
       cleared at every batch */
    int cache_qidx;
    char* cache_frames[7]; /* [0..5] frame_index(), [6] reverse complement */
    /* -mt_mode 1: each batch is an NCBI node, whose warnings are tagged
       "[Query 1-19]" (CBlastNode::GetNodeIdStr) instead of "[blastp]" */
    int per_node;
    char warn_tag[64];
};

/* one subject sequence */
typedef struct {
    int oid;
    DeflineSet ds;
    int ok;
    int len;            /* letters (nucleotides for nucleotide databases) */
    /* Only the part of the subject one HSP covers is decoded (subject_span):
       whole chromosomes per (query, subject) pair would dominate the run time. */
    char* letters;      /* subject letters (plain, untranslated) */
    int nbase;          /* na[0] is plus-strand position nbase */
    unsigned char* na;  /* ncbi4na, plus strand, for translation */
    char* frames[6];    /* translated subject frames (letters) */
} Subject;

void fmt_subject_load(Formatter* f, Subject* s, int oid);
void fmt_subject_free(Subject* s);
const Defline* fmt_first_defline(const Subject* s);
/* a defline of a database built without -parse_seqids (gnl|BL_ORD_ID|n) */
int fmt_is_ord_id_line(const Defline* d);
void fmt_bl2seq_id(const Defline* d, int unnamed, Buf* out);

/* one HSP as the formatters show it */
typedef struct {
    Buf q, s;           /* aligned letters with '-' gaps (q unmasked) */
    int qstart, qend, sstart, send; /* 1-based; translated sides in nucleotides */
    int qframe, sframe;
    int length, ident, positives, gaps, gapopens;
    Buf btop;
} Aln;

/* Fill a (coordinates always; letters, counts and BTOP if f->need_seq).
   Minus-strand blastn alignments are shown with the query on the plus
   strand: q and s are reverse complemented and sstart > send. */
void fmt_build_alignment(Formatter* f, const QueryBatch* b, int qidx, const BlastHSP* h,
                         Subject* s, Aln* a);
void fmt_aln_free(Aln* a);
/* forget the cached query letters (query indices restart with every batch) */
void fmt_clear_query_cache(Formatter* f);

/* the first valid context of a query (CBlastAncillaryData), -1 if none */
int fmt_first_context(const Formatter* f, const QueryBatch* b, int qidx);

/* A masked query region as CSeqLocInfo has it: plus-strand query
   coordinates [from, to] (0-based) and the frame (0 if not translated). */
typedef struct {
    int from, to, frame;
} MaskRange;

/* masked regions of one query in Blast_GetSeqLocInfoVector order; returns
   the number (*out is malloc'ed, NULL if none) */
int fmt_query_masks(const Formatter* f, const QueryBatch* b, int qidx, MaskRange** out);

/* the strand/frame of a query position as the alignment shows it:
   Aln.qframe for translated queries, else 0 */
int fmt_mask_frame(const Formatter* f, const Aln* a);

/* Walks the residues of one alignment row (0 query, 1 subject) in
   alignment order, in the coordinates the formatters print (1-based,
   nucleotides for translated sides; a minus strand counts down). */
typedef struct {
    int pos, step, width;
} RowCursor;
void fmt_row_cursor(const Formatter* f, const Aln* a, int row, RowCursor* c);
/* the next residue: lead is the coordinate printed at a line start, trail
   the one printed at a line end (they differ for codons) */
void fmt_row_residue(RowCursor* c, int* lead, int* trail);

/* writers (report.c, json.c) */
void report_write_batch(Formatter* f, const QueryBatch* b, const BlastHSPResults* results);
void report_finish(Formatter* f);
void json_write_batch(Formatter* f, const QueryBatch* b, const BlastHSPResults* results);
void json_finish(Formatter* f);
void xml_write_batch(Formatter* f, const QueryBatch* b, const BlastHSPResults* results);
void xml_finish(Formatter* f);

/* CShowBlastDefline::GetSeqIdListString(ids, show_gi = true) of a defline */
void fmt_id_list_string(const Defline* d, Buf* out);
/* CAlignFormatUtil::GetLabel(id) */
void fmt_accession(const SeqId* id, Buf* out);

/* the program name in upper case ("BLASTP") */
const char* fmt_program_upper(const char* program);
/* the query's set-up warnings on stderr, as CBlastFormat prints them with
   its results (ERR_POST(Warning << GetWarningStrings())) */
void fmt_query_warnings(const Formatter* f, const QueryBatch* b, int qidx);
/* the tag of the formatter's warnings: the program name or the node */
const char* fmt_warn_tag(const Formatter* f);

#endif
