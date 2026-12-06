/* cblast: NCBI genetic codes */
#ifndef CBLAST_GENCODE_H
#define CBLAST_GENCODE_H

/* 64-letter ncbieaa translation table (codon order TCAG) or NULL */
const char* gencode_ncbieaa(int id);
const char* gencode_name(int id);

#endif
