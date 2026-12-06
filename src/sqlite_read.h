/* cblast: a minimal read-only SQLite reader, enough to scan one table of
 * NCBI's taxonomy4blast.sqlite3 (the TaxidInfo table: taxid, parent) */
#ifndef CBLAST_SQLITE_READ_H
#define CBLAST_SQLITE_READ_H

#include <stdint.h>

typedef struct SqliteDb SqliteDb;

/* NULL if the file cannot be read or is not an SQLite 3 database */
SqliteDb* sqlite_open(const char* path);
void sqlite_close(SqliteDb* db);

/* 1 if sqlite_master has an object of this type ("table", "index") and name */
int sqlite_has(SqliteDb* db, const char* type, const char* name);

/* Call fn(a, b, arg) with the integer values of columns col_a and col_b of
   every row of a rowid table (an INTEGER PRIMARY KEY column is the rowid;
   NULL or non-integer values are passed as 0). Returns 0, or -1 if the
   table or a column is missing or the file is damaged. */
typedef void (*SqliteRowFn)(int64_t a, int64_t b, void* arg);
int sqlite_scan_pair(SqliteDb* db, const char* table, const char* col_a, const char* col_b,
                     SqliteRowFn fn, void* arg);

#endif
