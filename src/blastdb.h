/* cblast: reader for NCBI BLAST databases (format versions 4 and 5)
 *
 * Supports single- and multi-volume databases, alias files (.pal/.nal with
 * DBLIST/TITLE/NSEQ/LENGTH) and the BLASTDB search path. Id lists that
 * restrict a search are applied by dbfilter.c.
 */
#ifndef CBLAST_BLASTDB_H
#define CBLAST_BLASTDB_H

#include <stddef.h>
#include <stdint.h>
#include "platform.h"
#include "seqid.h"

typedef PfMap MappedFile;

typedef struct {
    char* base;          /* path without extension */
    int version;
    int num_oids;
    uint64_t total_len;
    int max_len;
    char* title;
    char* date;          /* creation date (NUL padding removed) */
    MappedFile idx, hdr, seq;
    const unsigned char* hdr_off; /* big-endian Int4 arrays, num_oids+1 */
    const unsigned char* seq_off;
    const unsigned char* amb_off; /* nucleotide only */
    int oid_base;        /* first global OID of this volume */
} DbVolume;

/* filtering keys of an alias file (CSeqDB_AliasMask) */
enum { AM_RANGE, AM_OIDLIST, AM_GILIST, AM_SILIST, AM_TAXIDLIST };
typedef struct {
    int type;
    char* path;          /* the list file */
    int64_t first, last; /* AM_RANGE: OIDs [first, last) */
} AliasMask;

/* the alias tree (CSeqDB_FilterTree): an alias file's filters apply to the
   volumes beneath it */
typedef struct AliasNode {
    AliasMask* masks;
    int nmasks;
    struct AliasNode** subs;
    int nsubs;
    char** vols;         /* volumes named directly (DbVolume.base) */
    int nvols;
    char* path;          /* the alias file (NULL for the root) */
} AliasNode;

typedef struct {
    int is_prot;
    char* name;          /* as given by the user */
    char* title;
    char* info_title;    /* CSeqDB::GetTitle: alias files, then volumes */
    DbVolume* vols;
    int nvols;
    int num_oids;
    uint64_t total_len;
    int max_len;
    /* As NCBI's alias walkers compute them: NSEQ/LENGTH alias keys override
       the volume counts per alias node (these define the search space);
       STATS_NSEQ/STATS_TOTLEN come only from alias files (0 if absent). */
    int64_t num_seqs;
    int64_t seq_len;
    int64_t stats_nseq;
    int64_t stats_len;
    /* the totals the search uses (CSeqDB::GetNumSeqs, GetTotalLength,
       GetMaxLength, GetMinLength): those above, or with id lists the counts
       over the included OIDs (dbfilter.c); min 0 = unknown */
    int64_t search_nseq;
    int64_t search_len;
    int search_max_len, search_min_len;
    struct DbFilter* filter; /* NULL: every OID, all deflines */
    /* the databases named (in the order given, repeats kept), for the
       report's per-database statistics */
    struct DbPart {
        char* name;
        char* title;
        char* date;
        int64_t num_seqs, seq_len;
        char** vols;     /* its volumes (DbVolume.base) */
        int nvols;
        int need_scan;   /* alias filters: the counts come from a scan */
        struct AliasNode* node; /* its alias file in the tree (NULL: a volume) */
    }* parts;
    int nparts;
    AliasNode* tree;     /* the databases named; root of the alias tree */
    int alias_filters;   /* some alias file filters */
    int alias_need_scan; /* ... with list keys but not NSEQ and LENGTH */
    /* -subject: FASTA sequences in memory instead of database files
       (subjects.c); the accessors below then read those */
    const struct SubjectSet* subj;
} BlastDb;

/* Open a database; dies with a message on failure. names may contain
   several space-separated database names. */
void blastdb_open(BlastDb* db, const char* names, int is_prot);
void blastdb_close(BlastDb* db);

/* SeqDB_ResolveDbPath: name as given (relative to the current directory),
   else in each $BLASTDB directory; NULL if not found (malloc'ed) */
char* blastdb_resolve_file(const char* name);

/* 1 if every name resolves to a database of this molecule type */
int blastdb_exists(const char* names, int is_prot);

/* Locate the volume holding a global OID and return the local OID. */
const DbVolume* blastdb_volume(const BlastDb* db, int oid, int* local_oid);

int blastdb_seq_length(const BlastDb* db, int oid);

/* Protein: pointer to ncbistdaa residues (a NUL byte precedes and follows).
   Nucleotide: pointer to packed ncbi2na bytes. Returns the length. */
int blastdb_raw_sequence(const BlastDb* db, int oid, const unsigned char** p);

/* Nucleotide sequence with ambiguities, one base per byte.
   blastna=1: BLASTNA codes with a sentinel byte at each end (buffer has
   len+2 bytes); blastna=0: NCBI4NA codes, no sentinels.
   Returns a malloc'ed buffer and sets *len. */
unsigned char* blastdb_nucl_sequence(const BlastDb* db, int oid, int blastna,
                                     int* len);

/* Bases [from, to) of a nucleotide sequence with ambiguities, one per
   byte, written to dst[0 .. to-from) (codes as for blastdb_nucl_sequence). */
void blastdb_nucl_range(const BlastDb* db, int oid, int from, int to, int blastna,
                        unsigned char* dst);

/* The database date as CSeqDB::GetDate gives it: the most recent of the
   volume dates ("" if none). */
const char* blastdb_date(const BlastDb* db);

/* Decode the header (Blast-def-line-set) of an OID; returns 0 on success */
int blastdb_deflines(const BlastDb* db, int oid, DeflineSet* out);

#endif
