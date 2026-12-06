/* cblast: streaming FASTA reader */
#ifndef CBLAST_FASTA_H
#define CBLAST_FASTA_H

#include <stdio.h>
#include <stddef.h>

typedef struct {
    FILE* f;
    int owns;
    char* line;
    size_t line_cap;
    char* pending_defline; /* defline read ahead for the next record */
    int at_eof;
    long recno;
    int keep_case;         /* 1: residues keep their case (-lcase_masking) */
} FastaReader;

typedef struct {
    char* defline;  /* text after '>' (trailing whitespace removed), or "" */
    char* seq;      /* residue characters, NUL-terminated; upper-cased
                       unless the reader keeps case */
    size_t len;
    size_t cap;
} FastaRecord;

/* path "-" means stdin */
void fasta_open(FastaReader* r, const char* path);
void fasta_close(FastaReader* r);
/* Returns 1 when a record was read, 0 at end of input. */
int  fasta_next(FastaReader* r, FastaRecord* rec);
void fasta_record_free(FastaRecord* rec);

#endif
