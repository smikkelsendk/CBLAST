/* cblast: streaming gzip decompression (see gzip.c) */
#ifndef CBLAST_GZIP_H
#define CBLAST_GZIP_H

#include <stddef.h>
#include <stdio.h>

typedef struct GzReader GzReader;

/* Read gzip data from f; pre holds bytes already read from f (at most
   64 KiB). name is used in error messages. Dies on corrupt data. */
GzReader* gz_open(FILE* f, const char* name, const unsigned char* pre, size_t npre);
/* Up to cap decompressed bytes; 0 at the end. */
size_t gz_read(GzReader* g, unsigned char* out, size_t cap);
void gz_close(GzReader* g);

#endif
