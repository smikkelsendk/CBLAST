/* cblast: minimal read-only reader for LMDB files (as written by NCBI
 * makeblastdb for version 5 databases).  Supports named databases,
 * lookups by exact key and DUPSORT/DUPFIXED values (inline sub-pages and
 * sub-databases).  64-bit LMDB layout, little-endian.
 */
#ifndef CBLAST_LMDB_READ_H
#define CBLAST_LMDB_READ_H

#include <stddef.h>
#include <stdint.h>

#include "platform.h"

typedef struct {
    const unsigned char* map;
    size_t size;
    PfMap pm;
    uint32_t psize;     /* page size */
    unsigned char main_db[48];
} LmdbFile;

typedef struct {
    unsigned char raw[48]; /* MDB_db */
} LmdbDb;

/* 0 on success */
int lmdb_open(LmdbFile* f, const char* path);
void lmdb_close(LmdbFile* f);
/* look up a named database in the main database; 0 on success */
int lmdb_named_db(const LmdbFile* f, const char* name, LmdbDb* db);

/* Values of a key, in stored order.  Calls fn(value, len, arg) for each
   (all duplicates of a DUPSORT database); returns the number of values,
   0 if the key is absent, -1 on a damaged file. */
typedef void (*LmdbValueFn)(const unsigned char* val, size_t len, void* arg);
int lmdb_get(const LmdbFile* f, const LmdbDb* db, const void* key, size_t klen,
             LmdbValueFn fn, void* arg);

/* every key/first value of a database in order (for debugging/tests) */
typedef void (*LmdbKeyFn)(const unsigned char* key, size_t klen, void* arg);
int lmdb_keys(const LmdbFile* f, const LmdbDb* db, LmdbKeyFn fn, void* arg);

#endif
