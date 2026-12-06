/* cblast: multi-call entry point
 *
 * One binary provides makeblastdb, blastn, blastp, blastx, tblastn and
 * tblastx.  It picks the tool from the name it was invoked as (symlinks),
 * or from the first argument:  cblast blastn -query ...
 */
#include "util.h"

#include <stdio.h>
#include <string.h>

int makeblastdb_main(int argc, char** argv);
int blast_main(const char* program, int argc, char** argv);
int blastdbcmd_main(int argc, char** argv);

static const char* kTools[] = {"makeblastdb", "blastdbcmd", "blastn", "blastp", "blastx",
                               "tblastn", "tblastx"};

static int run(const char* tool, int argc, char** argv)
{
    g_progname = tool;
    if (!strcmp(tool, "makeblastdb")) return makeblastdb_main(argc, argv);
    if (!strcmp(tool, "blastdbcmd")) return blastdbcmd_main(argc, argv);
    return blast_main(tool, argc, argv);
}

static void usage(void)
{
    fprintf(stderr,
            "cblast " CBLAST_VERSION " - BLAST+ 2.17.0 search engine in a small package\n"
            "usage: cblast TOOL [options]   (or call it via a symlink named TOOL)\n"
            "tools: makeblastdb blastdbcmd blastn blastp blastx tblastn tblastx\n"
            "Run 'cblast TOOL -help' for the options of a tool.\n");
}

/* the program name without directory and (Windows) ".exe" */
static void base_name(const char* path, char* out, size_t n)
{
    const char* s = path;
    for (const char* p = path; *p; p++)
        if (*p == '/' || *p == '\\') s = p + 1;
    snprintf(out, n, "%s", s);
    size_t len = strlen(out);
    if (len > 4 && !strcasecmp(out + len - 4, ".exe")) out[len - 4] = 0;
}

/* the program name selects the tool; Windows file names ignore case */
static int same_tool(const char* name, const char* tool)
{
#ifdef _WIN32
    return !strcasecmp(name, tool);
#else
    return !strcmp(name, tool);
#endif
}

int main(int argc, char** argv)
{
    pf_binary_stdio();
    char self[256];
    base_name(argv[0], self, sizeof self);
    for (size_t i = 0; i < sizeof kTools / sizeof kTools[0]; i++)
        if (same_tool(self, kTools[i])) return run(kTools[i], argc, argv);
    if (argc >= 2) {
        for (size_t i = 0; i < sizeof kTools / sizeof kTools[0]; i++)
            if (!strcmp(argv[1], kTools[i])) return run(kTools[i], argc - 1, argv + 1);
        if (!strcmp(argv[1], "-version") || !strcmp(argv[1], "--version")) {
            printf("cblast " CBLAST_VERSION " (NCBI BLAST+ 2.17.0 core)\n");
            return 0;
        }
    }
    usage();
    return 1;
}
