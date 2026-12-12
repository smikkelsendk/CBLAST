/* cblast: the string keys NCBI SeqDB derives from user-given sequence ids
 * (implemented in blastdbcmd.c, which shares the id parsing) */
#ifndef CBLAST_IDKEY_H
#define CBLAST_IDKEY_H

#include "seqid.h"

/* SeqDB_SimplifyAccession, lower case: the key a version 4 string index
   lookup uses ("" for a gi) (malloc'ed) */
char* idkey_simplify(const char* text, int is_prot);

/* s_ProcessSeqIDsForV5: CSeq_id::GetSeqIdString(true) of the id, or the
   FASTA string of a pir/prf id; NULL for a gi ("gi|N"; a bare number is a
   local id) (malloc'ed) */
char* idkey_v5(const char* text, int is_prot);

/* makeblastdb -taxid_map (CTaxIdSet, GetSeqIdKey): the key of an id of a
   defline: CSeq_id::GetLabel content without the version (a textseq
   accession in upper case, a general id's tag, "MOL_CHAIN", a gi as a
   number) (malloc'ed) */
char* idkey_taxmap_id(const SeqId* id);

/* AccessionToKey: the key of an id in a taxid map file: a number is a gi,
   a FASTA id ("ref|NP_1.1|") is parsed, a bare accession is upper-cased
   without its version, anything else is a local id.  NULL if the id cannot
   match (an unknown "db|..." form, gi 0); *bad set for a gi that does not
   fit in 64 bits (malloc'ed) */
char* idkey_taxmap(const char* text, int is_prot, int* bad);

#endif
