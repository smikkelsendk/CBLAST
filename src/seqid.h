/* cblast: NCBI Seq-id / Blast-def-line handling
 *
 * Parses FASTA-style identifiers (makeblastdb -parse_seqids), encodes and
 * decodes the BER "Blast-def-line-set" records stored in .phr/.nhr files,
 * and formats ids the way BLAST's tabular formatter prints them.
 */
#ifndef CBLAST_SEQID_H
#define CBLAST_SEQID_H

#include <stddef.h>
#include <stdint.h>
#include "util.h"

/* CHOICE indices of Seq-id (they are also the BER context tags) */
enum {
    SID_LOCAL = 0, SID_GIBBSQ, SID_GIBBMT, SID_GIIM, SID_GENBANK, SID_EMBL,
    SID_PIR, SID_SWISSPROT, SID_PATENT, SID_OTHER, SID_GENERAL, SID_GI,
    SID_DDBJ, SID_PRF, SID_PDB, SID_TPG, SID_TPE, SID_TPD, SID_GPIPE,
    SID_NAMED_ANNOT_TRACK, SID_COUNT
};

typedef struct {
    int type;
    /* local / general tag: Object-id; is_num selects num over str */
    int is_num;
    int64_t num;      /* gi, gibbsq, gibbmt, giim id, local/general numeric id,
                         patent seqid, pdb chain */
    char* str;        /* local str / general tag str */
    char* db;         /* general db, giim db */
    char* name;       /* textseq name */
    char* acc;        /* textseq accession, pdb mol, patent country */
    char* release;    /* textseq release, giim release */
    int has_version;
    int version;
    char* chain_id;   /* pdb chain-id */
    int has_chain;    /* pdb chain (deprecated integer form) */
    char* pat_number; /* patent number */
    int pat_is_app;   /* patent id is app-number */
    char* doc_type;   /* patent doc-type */
} SeqId;

typedef struct {
    char* title;
    SeqId* ids;
    int nids;
    int has_taxid;
    int64_t taxid;
    /* decoded for blastdbcmd; not written by defline_set_encode */
    int64_t membership_sum; /* sum of the memberships integers */
    int64_t* links;         /* links (NULL if absent) */
    int nlinks, has_links;
    int64_t pig;            /* first other-info value != -1, else -1 */
    int bl2seq;             /* a -subject sequence: ids[0] is Subject_<n> */
    /* the encoded fields after taxid (memberships, links, other-info,
       taxids) as decoded; defline_set_encode writes them back verbatim */
    unsigned char* tail;
    size_t tail_len;
} Defline;

typedef struct {
    Defline* lines;
    int n;
} DeflineSet;

void seqid_free(SeqId* id);
void defline_free(Defline* d);
void defline_set_free(DeflineSet* s);

/* Parse the identifier token (text up to the first blank) of a FASTA
 * defline into ids, the way makeblastdb -parse_seqids does.
 * Returns the number of ids (>= 1). */
int seqid_parse_fasta(const char* token, int is_prot, SeqId** ids);

/* BER encode a Blast-def-line-set (as NCBI writes it: indefinite lengths) */
void defline_set_encode(const DeflineSet* s, Buf* out);
/* Decode; returns 0 on success. */
int  defline_set_decode(const unsigned char* p, size_t len, DeflineSet* s);

/* "gb|ACC.1|NAME" style */
void seqid_fasta_string(const SeqId* id, Buf* out);
/* label content: accession (with_version adds .ver), local string, etc. */
void seqid_label_content(const SeqId* id, int with_version, Buf* out);
/* index of the best id by NCBI's TextScore ranking, or -1 */
int  seqid_best_index(const SeqId* ids, int n);
/* first gi in the list, or -1 */
int  seqid_gi_index(const SeqId* ids, int n);
int  seqid_is_bl_ord_id(const SeqId* id);
/* the string index keys of an id (lower case), appended to keys: those of a
   version 4 string index (.psd/.nsd), or with v5 the LMDB lookup keys */
void seqid_index_keys(const SeqId* id, int v5, StrList* keys);

#endif
