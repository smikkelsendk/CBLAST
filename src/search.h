/* cblast: search driver shared definitions */
#ifndef CBLAST_SEARCH_H
#define CBLAST_SEARCH_H

#include <algo/blast/core/blast_filter.h>
#include <algo/blast/core/blast_hits.h>
#include <algo/blast/core/blast_options.h>
#include <algo/blast/core/blast_program.h>
#include <stdio.h>

#include "blastdb.h"
#include "fasta.h"

typedef enum { P_BLASTN, P_BLASTP, P_BLASTX, P_TBLASTN, P_TBLASTX } Program;

/* one query as read from FASTA */
typedef struct {
    char* id;      /* first word of the defline */
    char* defline; /* whole defline */
    char* seq;     /* residues: uppercase letters ('-' removed) */
    int len;
    /* -lcase_masking: the runs of lower-case letters, [from, to] 0-based */
    int (*lcase)[2];
    int nlcase;
    long index;    /* 0-based position in the query file */
} Query;

/* a query or -subject sequence from a FASTA record; one without an id is
   called <prefix>_<index + 1> ("Query_1") */
void sequence_from_fasta(int is_nucl, FastaRecord* r, Query* q, long index, const char* prefix);

/* everything the formatter needs to know about a search */
typedef struct {
    Program program;
    const char* program_name; /* "blastn", ... */
    EBlastProgramType ptype;
    const char* matrix;       /* NULL for nucleotide searches */
    int query_gencode, db_gencode;
    const BlastDb* db;
    const char* db_name;
    int gapped;
    /* used by the pairwise and JSON reports */
    int megablast;            /* -task megablast */
    int reward, penalty;      /* blastn */
    int gap_open, gap_extend;
    double word_threshold;
    int window_size;
    double evalue;
    const char* filter_string; /* BlastFilteringOptionsToString */
    int cbs;                  /* composition-based statistics mode */
    int sum_stats;            /* sum statistics used */
    int num_descriptions, num_alignments, line_length;
    int bl2seq;               /* -subject: FASTA subjects, not a database */
} SearchInfo;

/* the encoded queries of a batch, as the engine saw them */
typedef struct {
    Query* queries;
    int nqueries;
    BLAST_SequenceBlk* seqblk;
    BlastQueryInfo* qinfo;
    BlastScoreBlk* sbp;  /* Karlin-Altschul parameters of the search */
    BlastMaskLoc* masks; /* filtered query regions (NULL if none) */
    /* per query: the search set-up warnings as NCBI's
       CSearchResults::GetWarningStrings() gives them ("Query_1 title: text "),
       or NULL */
    char** warnings;
    int* warning_idlen; /* length of the "Query_1 title: " that starts them */
} QueryBatch;

#endif
