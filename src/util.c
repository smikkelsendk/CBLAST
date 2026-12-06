/* cblast: small shared helpers */
#include "util.h"

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

const char* g_progname = "cblast";

void die(const char* fmt, ...)
{
    va_list ap;
    fprintf(stderr, "%s: error: ", g_progname);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    exit(1);
}

void warn(const char* fmt, ...)
{
    va_list ap;
    fprintf(stderr, "%s: warning: ", g_progname);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
}

void* xmalloc(size_t n)
{
    void* p = malloc(n ? n : 1);
    if (!p) die("out of memory");
    return p;
}

void* xcalloc(size_t n, size_t sz)
{
    void* p = calloc(n ? n : 1, sz ? sz : 1);
    if (!p) die("out of memory");
    return p;
}

void* xrealloc(void* p, size_t n)
{
    p = realloc(p, n ? n : 1);
    if (!p) die("out of memory");
    return p;
}

char* xstrdup(const char* s)
{
    return xstrndup(s, strlen(s));
}

char* xstrndup(const char* s, size_t n)
{
    char* r = xmalloc(n + 1);
    memcpy(r, s, n);
    r[n] = 0;
    return r;
}

void buf_reserve(Buf* b, size_t extra)
{
    if (b->len + extra <= b->cap) return;
    size_t cap = b->cap ? b->cap : 256;
    while (cap < b->len + extra) cap *= 2;
    b->data = xrealloc(b->data, cap);
    b->cap = cap;
}

void buf_put(Buf* b, const void* p, size_t n)
{
    if (!n) return; /* p may be NULL for an empty field */
    buf_reserve(b, n);
    memcpy(b->data + b->len, p, n);
    b->len += n;
}

void buf_putc(Buf* b, unsigned char c)
{
    buf_reserve(b, 1);
    b->data[b->len++] = c;
}

void buf_put_be32(Buf* b, uint32_t v)
{
    unsigned char t[4] = {(unsigned char)(v >> 24), (unsigned char)(v >> 16),
                          (unsigned char)(v >> 8), (unsigned char)v};
    buf_put(b, t, 4);
}

void buf_put_le64(Buf* b, uint64_t v)
{
    unsigned char t[8];
    for (int i = 0; i < 8; i++) t[i] = (unsigned char)(v >> (8 * i));
    buf_put(b, t, 8);
}

void buf_free(Buf* b)
{
    free(b->data);
    b->data = NULL;
    b->len = b->cap = 0;
}

void strlist_add(StrList* l, char* s)
{
    if (l->n == l->cap) {
        l->cap = l->cap ? l->cap * 2 : 8;
        l->items = xrealloc(l->items, l->cap * sizeof(char*));
    }
    l->items[l->n++] = s;
}

void strlist_free(StrList* l)
{
    for (int i = 0; i < l->n; i++) free(l->items[i]);
    free(l->items);
    l->items = NULL;
    l->n = l->cap = 0;
}

char* read_file(const char* path, size_t* len)
{
    FILE* f = fopen(path, "rb");
    if (!f) return NULL;
    Buf b = {0};
    char tmp[65536];
    size_t n;
    while ((n = fread(tmp, 1, sizeof tmp, f)) > 0) buf_put(&b, tmp, n);
    fclose(f);
    buf_putc(&b, 0);
    if (len) *len = b.len - 1;
    return (char*)b.data;
}

int file_exists(const char* path)
{
    return pf_file_size(path) >= 0;
}

void with_commas(uint64_t v, char* out)
{
    char t[32];
    snprintf(t, sizeof t, "%llu", (unsigned long long)v);
    int n = (int)strlen(t), o = 0;
    for (int i = 0; i < n; i++) {
        if (i && (n - i) % 3 == 0) out[o++] = ',';
        out[o++] = t[i];
    }
    out[o] = 0;
}
