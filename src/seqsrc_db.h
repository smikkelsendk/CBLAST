/* cblast: BlastSeqSrc implementation over a BlastDb
 * (mirrors NCBI's seqsrc_seqdb.cpp without masking / partial fetching) */
#ifndef CBLAST_SEQSRC_DB_H
#define CBLAST_SEQSRC_DB_H

#include <algo/blast/core/blast_seqsrc.h>
#include "blastdb.h"

typedef struct {
    const BlastDb* db;
    int next_chunk_oid; /* shared by all threads, updated atomically */
    int avg_len;
} DbSeqSrcData;

/* data must outlive the returned BlastSeqSrc and all of its copies */
BlastSeqSrc* db_seqsrc_new(DbSeqSrcData* data, const BlastDb* db);

#endif
