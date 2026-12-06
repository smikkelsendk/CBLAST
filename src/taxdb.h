/* cblast: taxonomy names from NCBI's taxdb.bti / taxdb.btd */
#ifndef CBLAST_TAXDB_H
#define CBLAST_TAXDB_H

#include <stddef.h>
#include <stdint.h>

/* a name inside the mapped taxdb.btd (not NUL-terminated) */
typedef struct {
    const char* p;
    size_t n;
} TaxStr;

typedef struct {
    TaxStr sci, common, blast, kingdom;
} TaxNames;

/* 1 if taxdb.bti and taxdb.btd were found and are valid. The first call
   looks for them (current directory, then each $BLASTDB directory) and must
   be made before threads use taxdb_lookup. */
int taxdb_found(void);

/* CSeqDBTaxInfo::GetTaxNames: 1 and the four names if taxid has a complete
   record; 0 if not. *in_index (may be NULL) is set to 1 when the taxid is in
   the index, even if its record is incomplete. */
int taxdb_lookup(int64_t taxid, TaxNames* out, int* in_index);

/* blast name and kingdom are "not available" when "-" or "unclassified" */
int taxdb_valid_name(TaxStr s);

#endif
