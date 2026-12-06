/* cblast: -subject / -subject_loc, FASTA subject sequences searched as a
 * database, as NCBI's CLocalDbAdapter does in "database scanning" mode
 * (MultiSeqBlastSeqSrcInit with dbscan_mode = true, SetupSubjects_OMF). */
#ifndef CBLAST_SUBJECTS_H
#define CBLAST_SUBJECTS_H

#include <algo/blast/core/blast_seqsrc.h>
#include <algo/blast/core/blast_hits.h>
#include <algo/blast/core/blast_program.h>
#include "blastdb.h"

typedef struct {
    char* title;        /* the defline ("" if none) */
    unsigned char* seq; /* the whole sequence: nucleotides in ncbi4na, one
                           per byte; proteins in ncbistdaa with a sentinel
                           byte at each end (seq + 1 is the first residue) */
    int len;            /* length of the whole sequence */
    int from, to;       /* the part searched (-subject_loc), 0-based, inclusive */
    int (*lcase)[2];    /* -lcase_masking: the lower-case runs, 0-based, inclusive */
    int nlcase;
    BLAST_SequenceBlk* blk; /* what the engine sees: only [from, to] */
} SubjectSeq;

typedef struct SubjectSet {
    SubjectSeq* s;
    int n;
    int is_prot;
    int max_len, avg_len; /* of the searched parts, as CMultiSeqInfo has them */
} SubjectSet;

/* Read the subjects of a search with program ptype from a FASTA file (dies
   on errors, with NCBI's messages). loc is the -subject_loc value or NULL;
   lcase: -lcase_masking (lower-case letters become soft subject masks).
   gen_code: for tblastn/tblastx, the genetic code 1 table (ncbistdaa) of
   the GenCodeSingleton: each subject has the default genetic code of an
   SSeqLoc, whatever -db_gencode says.
   Sets db up as the "database" the formatters read: its title, counts and
   the db->subj accessors of blastdb.h. */
void subjects_read(SubjectSet* set, BlastDb* db, const char* path, EBlastProgramType ptype,
                   const char* loc, int lcase, const char* program, const Uint1* gen_code);
void subjects_free(SubjectSet* set, BlastDb* db);

BlastSeqSrc* subjects_seqsrc_new(SubjectSet* set);

/* -lcase_masking, pairwise report: the lower-case runs of subject oid
   shown in its alignments (CSeqVecSeqInfoSrc::GetMasks: those overlapping
   the range of an HSP as the engine had it, relative to -subject_loc).
   Returns the number; *out (malloc'ed, [from, to] pairs) is NULL if none. */
int subjects_display_masks(const SubjectSet* set, const BlastHSPList* hsl, int (**out)[2]);

/* Move the HSPs found in the searched parts onto the whole subject
   sequences (as RemapAlignToLoc does with the Seq-aligns) */
void subjects_remap(const SubjectSet* set, BlastHSPResults* results, EBlastProgramType ptype);

#endif
