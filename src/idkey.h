/* cblast: the string keys NCBI SeqDB derives from user-given sequence ids
 * (implemented in blastdbcmd.c, which shares the id parsing) */
#ifndef CBLAST_IDKEY_H
#define CBLAST_IDKEY_H

/* SeqDB_SimplifyAccession, lower case: the key a version 4 string index
   lookup uses ("" for a gi) (malloc'ed) */
char* idkey_simplify(const char* text, int is_prot);

/* s_ProcessSeqIDsForV5: CSeq_id::GetSeqIdString(true) of the id, or the
   FASTA string of a pir/prf id; NULL for a gi ("gi|N"; a bare number is a
   local id) (malloc'ed) */
char* idkey_v5(const char* text, int is_prot);

#endif
