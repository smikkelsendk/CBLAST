/* cblast: what differs between POSIX systems and Windows (see platform.h) */
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
#include "platform.h"

#include <limits.h>
#include <stdlib.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <fcntl.h>
#include <io.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#ifdef _WIN32

int pf_map(const char* path, PfMap* m)
{
    m->data = NULL;
    m->len = 0;
    m->handle = NULL;
    HANDLE f = CreateFileA(path, GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_DELETE, NULL,
                           OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
    if (f == INVALID_HANDLE_VALUE) return -1;
    LARGE_INTEGER size;
    if (!GetFileSizeEx(f, &size)) {
        CloseHandle(f);
        return -1;
    }
    if (size.QuadPart == 0) { /* CreateFileMapping refuses empty files */
        CloseHandle(f);
        m->data = (const unsigned char*)"";
        return 0;
    }
    HANDLE map = CreateFileMappingA(f, NULL, PAGE_READONLY, 0, 0, NULL);
    CloseHandle(f);
    if (!map) return -1;
    void* p = MapViewOfFile(map, FILE_MAP_READ, 0, 0, 0);
    if (!p) {
        CloseHandle(map);
        return -1;
    }
    m->data = (const unsigned char*)p;
    m->len = (size_t)size.QuadPart;
    m->handle = map;
    return 0;
}

void pf_unmap(PfMap* m)
{
    if (m->handle) {
        UnmapViewOfFile((void*)m->data);
        CloseHandle((HANDLE)m->handle);
    }
    m->data = NULL;
    m->len = 0;
    m->handle = NULL;
}

int64_t pf_file_size(const char* path)
{
    WIN32_FILE_ATTRIBUTE_DATA a;
    if (!GetFileAttributesExA(path, GetFileExInfoStandard, &a)) return -1;
    return ((int64_t)a.nFileSizeHigh << 32) | a.nFileSizeLow;
}

void pf_localtime(time_t t, struct tm* out) { localtime_s(out, &t); }

void pf_binary_stdio(void)
{
    _setmode(_fileno(stdout), _O_BINARY);
    _setmode(_fileno(stdin), _O_BINARY);
}

#else /* POSIX */

int pf_map(const char* path, PfMap* m)
{
    m->data = NULL;
    m->len = 0;
    m->handle = NULL;
    int fd = open(path, O_RDONLY);
    if (fd < 0) return -1;
    struct stat st;
    if (fstat(fd, &st) != 0) {
        close(fd);
        return -1;
    }
    if (st.st_size == 0) {
        close(fd);
        m->data = (const unsigned char*)"";
        return 0;
    }
    void* p = mmap(NULL, (size_t)st.st_size, PROT_READ, MAP_SHARED, fd, 0);
    close(fd);
    if (p == MAP_FAILED) return -1;
    m->data = (const unsigned char*)p;
    m->len = (size_t)st.st_size;
    return 0;
}

void pf_unmap(PfMap* m)
{
    if (m->data && m->len) munmap((void*)m->data, m->len);
    m->data = NULL;
    m->len = 0;
    m->handle = NULL;
}

int64_t pf_file_size(const char* path)
{
    struct stat st;
    if (stat(path, &st) != 0) return -1;
    return (int64_t)st.st_size;
}

void pf_localtime(time_t t, struct tm* out) { localtime_r(&t, out); }

void pf_binary_stdio(void) {}

#endif

int pf_is_dir_sep(char c)
{
#ifdef _WIN32
    return c == '/' || c == '\\';
#else
    return c == '/';
#endif
}

const char* pf_last_dir_sep(const char* path)
{
    const char* r = NULL;
    for (const char* p = path; *p; p++)
        if (pf_is_dir_sep(*p)) r = p;
    return r;
}

int pf_is_absolute(const char* path)
{
#ifdef _WIN32
    if (((path[0] >= 'A' && path[0] <= 'Z') || (path[0] >= 'a' && path[0] <= 'z')) &&
        path[1] == ':')
        return 1;
#endif
    return pf_is_dir_sep(path[0]);
}

#ifdef _WIN32
char* pf_absolute_path(const char* path)
{
    DWORD n = GetFullPathNameA(path, 0, NULL, NULL);
    char* r = n ? (char*)malloc(n) : NULL;
    if (!r || !GetFullPathNameA(path, n, r, NULL)) {
        free(r);
        return _strdup(path);
    }
    return r;
}
#else
char* pf_absolute_path(const char* path)
{
    char* cwd = path[0] == '/' ? NULL : getcwd(NULL, 0);
    size_t cl = cwd ? strlen(cwd) : 0, pl = strlen(path);
    char* src = (char*)malloc(cl + pl + 2);
    char* r = (char*)malloc(cl + pl + 2);
    char** parts = (char**)malloc((cl + pl + 2) * sizeof *parts);
    if (!src || !r || !parts) abort();
    memcpy(src, cwd ? cwd : "", cl);
    src[cl] = '/';
    memcpy(src + cl + 1, path, pl + 1);
    free(cwd);
    /* split and rebuild without "." and ".." */
    int n = 0;
    char* save = NULL;
    for (char* t = strtok_r(src, "/", &save); t; t = strtok_r(NULL, "/", &save)) {
        if (!strcmp(t, ".")) continue;
        if (!strcmp(t, "..")) {
            if (n) n--;
            continue;
        }
        parts[n++] = t;
    }
    size_t len = 0;
    for (int i = 0; i < n; i++) {
        r[len++] = '/';
        size_t k = strlen(parts[i]);
        memcpy(r + len, parts[i], k);
        len += k;
    }
    if (!n) r[len++] = '/';
    r[len] = 0;
    free(parts);
    free(src);
    return r;
}
#endif

#ifdef _WIN32
long pf_getline(char** line, size_t* cap, FILE* f)
{
    size_t n = 0;
    if (!*line || *cap < 128) {
        char* p = (char*)realloc(*line, 128);
        if (!p) return -1;
        *line = p;
        *cap = 128;
    }
    for (;;) {
        if (!fgets(*line + n, (int)(*cap - n > INT_MAX ? INT_MAX : *cap - n), f)) break;
        n += strlen(*line + n);
        if (n && (*line)[n - 1] == '\n') break;
        if (n + 1 < *cap) continue; /* a NUL in the line: keep reading */
        char* p = (char*)realloc(*line, *cap * 2);
        if (!p) return -1;
        *line = p;
        *cap *= 2;
    }
    return n ? (long)n : -1;
}
#else
long pf_getline(char** line, size_t* cap, FILE* f)
{
    return (long)getline(line, cap, f);
}
#endif
