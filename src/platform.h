/* cblast: what differs between POSIX systems (Linux, macOS, BSD) and
 * Windows. Threads are in ncbi/include/cblast/cb_thread.h, shared with the
 * NCBI core. */
#ifndef CBLAST_PLATFORM_H
#define CBLAST_PLATFORM_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifdef _WIN32
#ifdef __MINGW32__
#include <strings.h>
#endif
#ifndef strcasecmp
#define strcasecmp _stricmp
#endif
#ifndef strncasecmp
#define strncasecmp _strnicmp
#endif
#ifndef strtok_r
#define strtok_r strtok_s
#endif
#else
#include <strings.h>
#endif

/* a whole file mapped read-only into memory */
typedef struct {
    const unsigned char* data; /* "" for an empty file */
    size_t len;
    void* handle; /* Windows: the file mapping */
} PfMap;

/* 0, or -1 if the file cannot be opened or mapped */
int pf_map(const char* path, PfMap* m);
void pf_unmap(PfMap* m);

/* the size of a file, -1 if it does not exist */
int64_t pf_file_size(const char* path);

/* getline(): the next line with its newline; -1 at end of file */
long pf_getline(char** line, size_t* cap, FILE* f);

/* paths: '/' everywhere, '\\' and drive letters too on Windows */
#ifdef _WIN32
#define PF_PATH_LIST_SEP ";" /* BLASTDB=dir1;dir2 */
#else
#define PF_PATH_LIST_SEP ":"
#endif
int pf_is_dir_sep(char c);
/* the last directory separator in path, or NULL */
const char* pf_last_dir_sep(const char* path);
int pf_is_absolute(const char* path);
/* absolute, normalized path (malloc'ed), symbolic links not resolved */
char* pf_absolute_path(const char* path);

/* localtime_r() */
void pf_localtime(time_t t, struct tm* out);

/* Windows: stdin and stdout in binary mode, so that output has "\n" line
   ends on every platform; elsewhere nothing */
void pf_binary_stdio(void);

#endif
