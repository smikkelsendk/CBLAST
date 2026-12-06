/* cblast: the identifier lists that restrict a database search
 * (-gilist, -seqidlist, -taxids, -taxidlist, their -negative_ forms and
 * the GILIST/SEQIDLIST/TAXIDLIST alias-file keys), read as NCBI SeqDB reads
 * them (objtools/blast/seqdb_reader/seqdbcommon.cpp) */
#ifndef CBLAST_IDLIST_H
#define CBLAST_IDLIST_H

#include <stdint.h>

typedef struct {
    int64_t* gis;    /* in file order */
    int ngis;
    char** sis;      /* seqids as read */
    int nsis;
    int si_binary;   /* a version 5 binary seqidlist (blastdb_aliastool) */
    int64_t* taxids; /* sorted, unique */
    int ntaxids;
} IdList;

void idlist_free(IdList* l);

/* The readers return 0, or -1 with NCBI's message in *err (malloc'ed). */

/* SeqDB_ReadMemoryGiList: text (digits, blanks, newlines) or binary */
int idlist_read_gis(const char* path, IdList* l, char** err);
/* SeqDB_ReadSiList: the binary version 5 format or text (one id per line;
   '>' and blanks skipped, '#' starts a comment); text only if text_only */
int idlist_read_sis(const char* path, int text_only, IdList* l, char** err);
/* SeqDB_ReadMemoryTaxIdList (TAXIDLIST alias files): text or binary */
int idlist_read_taxid_file(const char* path, IdList* l, char** err);

/* -taxids "a,b,c" or -taxidlist FILE (s_GetTaxIDList of blast_args.cpp):
   with expand, each taxid and its descendants from taxonomy4blast.sqlite3.
   Returns 0; -1 with *err for an invalid list. Without the taxonomy
   database NCBI's warning is printed and the list stays empty. */
int idlist_user_taxids(const char* text, int is_file, int expand, IdList* l, char** err,
                       const char* program);

/* Add the descendants of l's taxids from taxonomy4blast.sqlite3 (sorted,
   unique); -1 without a usable taxonomy database (l unchanged). */
int idlist_expand_taxids(IdList* l);

#endif
