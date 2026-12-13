/* cblast: small shared helpers */
#ifndef CBLAST_UTIL_H
#define CBLAST_UTIL_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "platform.h"
#include <cblast/cb_qsort.h> /* the same qsort on every platform */

#if defined(__GNUC__)
#define CB_NORETURN __attribute__((noreturn))
#define CB_PRINTF(a, b) __attribute__((format(printf, a, b)))
#else
#define CB_NORETURN
#define CB_PRINTF(a, b)
#endif

extern const char* g_progname;

void  die(const char* fmt, ...) CB_NORETURN CB_PRINTF(1, 2);
void  warn(const char* fmt, ...) CB_PRINTF(1, 2);
void* xmalloc(size_t n);
void* xcalloc(size_t n, size_t sz);
void* xrealloc(void* p, size_t n);
char* xstrdup(const char* s);
char* xstrndup(const char* s, size_t n);

/* growable byte buffer */
typedef struct {
    unsigned char* data;
    size_t len;
    size_t cap;
} Buf;

void buf_reserve(Buf* b, size_t extra);
void buf_put(Buf* b, const void* p, size_t n);
/* inline: called per letter by the formatters */
static inline void buf_putc(Buf* b, unsigned char c)
{
    if (b->len + 1 > b->cap) buf_reserve(b, 1);
    b->data[b->len++] = c;
}
void buf_put_be32(Buf* b, uint32_t v);
void buf_put_le64(Buf* b, uint64_t v);
void buf_free(Buf* b);

/* growable string list */
typedef struct {
    char** items;
    int n;
    int cap;
} StrList;

void strlist_add(StrList* l, char* s); /* takes ownership */
void strlist_free(StrList* l);

static inline uint32_t rd_be32(const unsigned char* p)
{
    return ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) |
           ((uint32_t)p[2] << 8) | (uint32_t)p[3];
}
static inline uint64_t rd_le64(const unsigned char* p)
{
    uint64_t v = 0;
    for (int i = 7; i >= 0; i--) v = (v << 8) | p[i];
    return v;
}

/* decimal with thousands separators ("1,234,567"); out needs 27 bytes */
void with_commas(uint64_t v, char* out);

/* Read a whole file; returns NULL if it cannot be opened. */
char* read_file(const char* path, size_t* len);
int   file_exists(const char* path);

#endif
