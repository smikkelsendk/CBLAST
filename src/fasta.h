/* cblast: streaming FASTA reader */
#ifndef CBLAST_FASTA_H
#define CBLAST_FASTA_H

#include <stdio.h>
#include <stddef.h>

struct GzReader;

/* which residues a record keeps (CFastaReader): FASTA_ANY keeps every
   character except digits and white space */
enum { FASTA_ANY, FASTA_NUCL, FASTA_PROT };

typedef struct {
    FILE* f;
    int owns;
    const char* path;
    struct GzReader* gz;   /* gzip input, else NULL */
    unsigned char* buf;    /* input (decompressed) not yet split into lines */
    size_t pos, len;
    int src_eof;
    int skip_lf;           /* the last line ended with CR: skip a LF next */
    char* line;
    size_t line_cap;
    long lineno;
    char* pending_defline; /* defline read ahead for the next record */
    long pending_lineno;
    int at_eof;
    long recno;
    int keep_case;         /* 1: residues keep their case (-lcase_masking) */
    int alphabet;          /* FASTA_ANY, FASTA_NUCL or FASTA_PROT */
} FastaReader;

typedef struct {
    char* defline;  /* text after '>' (trailing whitespace removed), or "" */
    char* seq;      /* residue characters, NUL-terminated; upper-cased
                       unless the reader keeps case */
    size_t len;
    size_t cap;
    int no_defline; /* sequence data before any '>' line */
    long lineno;    /* line of the defline (or of the first data) */
    long dropped;   /* invalid residues left out (see FASTA_NUCL/PROT) */
} FastaRecord;

/* path "-" means stdin. Gzip input is decompressed (detected by its
   content); lines may end in LF, CRLF or CR; a UTF-8 byte order mark at the
   start is skipped. Dies on bzip2, xz and zstd input. */
void fasta_open(FastaReader* r, const char* path);
void fasta_close(FastaReader* r);
/* Returns 1 when a record was read, 0 at end of input. */
int  fasta_next(FastaReader* r, FastaRecord* rec);
void fasta_record_free(FastaRecord* rec);

#endif
