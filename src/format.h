/* cblast: search result output
 *
 *   -outfmt 0          pairwise report (report.c)
 *   -outfmt 5          BLAST XML (xml.c)
 *   -outfmt 6, 7, 10   tabular, optionally followed by field names (tabular.c)
 *   -outfmt 15         single-file BLAST JSON (json.c)
 */
#ifndef CBLAST_FORMAT_H
#define CBLAST_FORMAT_H

#include "search.h"

typedef struct Formatter Formatter;

/* spec: the -outfmt value, e.g. "0" or "7 qseqid sseqid evalue".
   Returns NULL and prints an error if the spec is invalid. */
Formatter* formatter_new(const char* spec, FILE* out, const SearchInfo* info);
void formatter_free(Formatter* f);

/* print the results for all queries of a batch (batches in input order) */
void formatter_write_batch(Formatter* f, const QueryBatch* batch,
                           const BlastHSPResults* results);
/* what follows the last query (outfmt 7 trailer, report epilog, JSON end) */
void formatter_finish(Formatter* f);
/* start a new report after formatter_finish (query numbers from 1 again) */
void formatter_reset(Formatter* f);
/* -mt_mode 1: tag warnings with the batch's query range, as NCBI's nodes do */
void formatter_set_per_node(Formatter* t);

#endif
