/* cblast: restricting a database search to part of the database
 *
 * The user's id lists (-gilist, -seqidlist, -taxids, -taxidlist and their
 * -negative_ forms), applied as NCBI SeqDB applies them:
 *   - an OID mask (CSeqDBOIDList): the sequences the search visits;
 *   - header filtering (CSeqDBVol::x_GetFilteredHeader): deflines of an
 *     included sequence that the lists do not select are dropped, so the
 *     report shows only the selected ids and titles;
 *   - exclusion (seqsrc_seqdb, CSeqDBImpl::x_InitIdSet): with a gi list or
 *     a negative gi or seqid list, a hit whose sequence keeps no defline
 *     is dropped in the traceback;
 *   - the search totals (CSeqDBImpl::x_ScanTotals): the number of included
 *     sequences and their (approximate) total length set the search space,
 *     while reports keep showing the database's own counts.
 */
#ifndef CBLAST_DBFILTER_H
#define CBLAST_DBFILTER_H

#include "blastdb.h"

typedef struct {
    const char *gilist, *seqidlist, *taxids, *taxidlist;
    const char *negative_gilist, *negative_seqidlist, *negative_taxids, *negative_taxidlist;
    int no_taxid_expansion;
} DbListOpts;

/* 1 if any list option is set */
int dblist_opts_any(const DbListOpts* o);

/* Apply the user's lists to an open database (after blastdb_open); prints
   NCBI's warnings and exits with its messages on errors. program is the
   application name for warnings ("blastp"). */
void dbfilter_apply(BlastDb* db, const DbListOpts* o, const char* program);

/* is the OID part of the search */
int dbfilter_included(const BlastDb* db, int oid);

/* With an iteration range from the alias files (see dbfilter.c), the OIDs
   a CheckOrFindOID loop from 0 visits (first: the loop's first call sets
   the OID list up) as a 0/1 array the caller frees; NULL when there is no
   such range (or a totals scan reset it) and dbfilter_included applies. */
unsigned char* dbfilter_walk(const BlastDb* db, int first);

/* drop the deflines the lists do not select (called by blastdb_deflines) */
void dbfilter_deflines(const BlastDb* db, int oid, DeflineSet* ds);

/* the traceback exclusion check: 1 if the sequence keeps no defline and
   the lists make SeqDB check it */
int dbfilter_excluded(const BlastDb* db, int oid);

/* BLASTHspListToSeqAlign: hits on sequences left without any defline
   are not reported */
struct BlastHSPResults;
void dbfilter_drop_unnamed(const BlastDb* db, struct BlastHSPResults* results);

/* CSeqDB::GetDBTaxIds with TaxIdsToOids (blastdbcmd -tax_info): the
   taxids of a version 5 database, ascending, and for each the number of
   included sequences that have it. Returns -1 for a version 4 database. */
int dbfilter_db_taxids(const BlastDb* db, int64_t** taxids, int** counts, int* n);

/* CSeqDB::TaxIdsToOids (blastdbcmd -taxids): the included OIDs with any
   of the taxids (sorted), ascending. Returns -1 for a version 4 database,
   -2 (with NCBI's message printed) when no sequence has them. */
int dbfilter_taxid_oids(const BlastDb* db, const int64_t* taxids, int ntaxids, int** oids,
                        int* noids);

void dbfilter_free(BlastDb* db);

#endif
