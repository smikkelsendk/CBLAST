/* cblast: sequence id lookup through the BLAST database id indices
 *
 * Version 4: the string ISAM index (.psi/.psd, .nsi/.nsd) and the gi ISAM
 * index (.pni/.pnd, .nni/.nnd) of every volume.  Version 5: the LMDB
 * accession table (.pdb/.ndb, one per database) and the gi ISAM index.
 * Results are database OIDs in the order NCBI SeqDB returns them.
 */
#ifndef CBLAST_DBINDEX_H
#define CBLAST_DBINDEX_H

#include "blastdb.h"

typedef struct DbIndex DbIndex;

/* NULL if the database has no id index at all */
DbIndex* dbindex_open(const BlastDb* db);
void dbindex_close(DbIndex* ix);

/* OIDs of a string key (version 4: lower case; version 5: tried as given,
   then upper case); appended to *oids.  Returns the number found. */
int dbindex_find_string(DbIndex* ix, const char* key, int** oids, int* n);

/* first OID with this gi, or -1 (CSeqDB::GiToOid) */
int dbindex_find_gi(DbIndex* ix, int64_t gi);

/* the LMDB file of a version 5 volume ("<db>.pdb" for "<db>" or
   "<db>.NN"), NULL if there is none (malloc'ed) */
char* dbindex_lmdb_path(const char* vol, char mol);

/* the id indices of volume vol (version 4 string index; gi index) */
int dbindex_vol_has_gi(const DbIndex* ix, int vol);
int dbindex_vol_has_si(const DbIndex* ix, int vol);
/* the OID within volume vol of a gi / of a (lower case) string key, -1 if
   absent */
int dbindex_find_gi_vol(const DbIndex* ix, int vol, int64_t gi);
int dbindex_find_string_vol(const DbIndex* ix, int vol, const char* key);
/* every (gi, OID within the volume) of a volume's gi index, in file order */
typedef void (*DbIndexGiFn)(int64_t gi, int oid, void* arg);
void dbindex_each_gi(const DbIndex* ix, int vol, DbIndexGiFn fn, void* arg);
/* every (key, OID within the volume) of a volume's string index, in file
   order; page_end is set for the last key of an index page */
typedef void (*DbIndexStrFn)(const char* key, size_t klen, int oid, int page_end, void* arg);
void dbindex_each_string(const DbIndex* ix, int vol, DbIndexStrFn fn, void* arg);

#endif
