/* cblast: minimal LMDB writer, for the LMDB files of version 5 BLAST
 * databases (.pdb/.ndb: acc2oid, volinfo, volname; .ptf/.ntf:
 * taxid2offset).
 *
 * Writes a new file in one pass, laid out as a fresh liblmdb environment
 * is after one write transaction: two meta pages, then the B+trees built
 * bottom-up from sorted input.  The files are read by liblmdb (NCBI
 * BLAST+) and by lmdb_read.c; they are not byte-identical to the ones
 * NCBI's makeblastdb writes, whose page layout depends on liblmdb's
 * insertion order.  64-bit LMDB layout, little-endian, 4096-byte pages.
 */
#ifndef CBLAST_LMDB_WRITE_H
#define CBLAST_LMDB_WRITE_H

#include <stddef.h>
#include <stdint.h>

/* database flags (lmdb.h) */
enum {
    LMDB_DUPSORT = 0x04,
    LMDB_INTEGERKEY = 0x08, /* 4-byte unsigned keys */
    LMDB_DUPFIXED = 0x10,
};

typedef struct {
    const void* key;
    uint32_t klen;
    const void* val;
    uint32_t vlen;
} LmdbPair;

/* A named database.  The pairs must be sorted as LMDB sorts them: by key
   (bytes, then length; integer value with LMDB_INTEGERKEY), and for
   LMDB_DUPSORT the values of one key by their bytes, without repeats.
   Without LMDB_DUPSORT keys do not repeat.  LMDB_DUPFIXED values all have
   the same size. */
typedef struct {
    const char* name;
    unsigned flags;
    const LmdbPair* pairs;
    size_t n;
} LmdbTable;

/* the longest key LMDB accepts (MDB_MAXKEYSIZE) */
#define LMDB_MAX_KEY 511

/* Write the tables to a new file at path (any existing file is replaced).
   mapsize is stored in the meta pages (raised to the file size if
   smaller).  Returns 0, or -1 with a message in err (size errsize). */
int lmdb_write(const char* path, uint64_t mapsize, const LmdbTable* tables, int ntables,
               char* err, size_t errsize);

#endif
