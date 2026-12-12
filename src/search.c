/* cblast: blastn / blastp / blastx / tblastn / tblastx
 *
 * Sets up the NCBI BLAST core exactly the way BLAST+ 2.17.0 does (the option
 * handles in algo/blast/api plus the application argument defaults in
 * algo/blast/blastinput), runs the preliminary and traceback stages, and
 * writes the results (tabular, pairwise, XML or JSON).
 */
#define _POSIX_C_SOURCE 200809L
#include "search.h"
#include "dbfilter.h"
#include "blastdb.h"
#include "dust.h"
#include "fasta.h"
#include "gencode.h"
#include "seqsrc_db.h"
#include "subjects.h"
#include "format.h"
#include "util.h"

#include <algo/blast/composition_adjustment/composition_constants.h>
#include <algo/blast/core/blast_diagnostics.h>
#include <algo/blast/core/blast_encoding.h>
#include <algo/blast/core/blast_engine.h>
#include <algo/blast/core/blast_filter.h>
#include <algo/blast/core/blast_hspstream.h>
#include <algo/blast/core/blast_message.h>
#include <algo/blast/core/blast_psi.h>
#include <algo/blast/core/blast_setup.h>
#include <algo/blast/core/blast_stat.h>
#include <algo/blast/core/blast_traceback.h>
#include <algo/blast/core/blast_util.h>
#include <algo/blast/core/gencode_singleton.h>
#include <algo/blast/core/hspfilter_besthit.h>
#include <algo/blast/core/hspfilter_collector.h>
#include <algo/blast/core/hspfilter_culling.h>
#include <algo/blast/core/lookup_wrap.h>
#include <connect/ncbi_core.h>

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include <cblast/cb_thread.h>

/* ------------------------------------------------------------------ */
/* command line                                                        */
/* ------------------------------------------------------------------ */

#define UNSET_INT INT_MIN
#define UNSET_DBL (-1e300)

typedef struct {
    Program prog;
    const char* name;
    const char *query, *db, *subject, *subject_loc, *out, *task, *outfmt;
    const char *matrix, *dust, *seg, *strand, *cbs;
    double evalue, perc_identity, qcov_hsp_perc, threshold;
    double xdrop_ungap, xdrop_gap, xdrop_gap_final;
    double best_hit_overhang, best_hit_score_edge;
    int culling_limit, subject_besthit;
    DbListOpts lists;
    int max_target_seqs, max_hsps, num_threads, mt_mode, word_size;
    int num_descriptions, num_alignments, line_length;
    int gapopen, gapextend, reward, penalty, window_size;
    int query_gencode, db_gencode;
    int soft_masking; /* -1 unset, 0/1 */
    int ungapped, no_greedy, sum_stats, lcase_masking;
} Args;

typedef struct {
    const char* name;
    int kind; /* 0 flag, 1 string, 2 int, 3 double, 4 bool */
    size_t off;
    unsigned progs; /* bit mask of Program values, 0 = all */
    const char* help;
} OptSpec;

#define BN (1u << P_BLASTN)
#define BP (1u << P_BLASTP)
#define BX (1u << P_BLASTX)
#define TN (1u << P_TBLASTN)
#define TX (1u << P_TBLASTX)
#define O(f) offsetof(Args, f)

static const OptSpec kOpts[] = {
    {"query", 1, O(query), 0, "FASTA file with the query sequence(s) ('-' = stdin)"},
    {"db", 1, O(db), 0, "BLAST database name"},
    {"subject", 1, O(subject), 0, "FASTA file with subject sequence(s), searched instead of -db"},
    {"subject_loc", 1, O(subject_loc), 0, "search only this part of each -subject sequence: start-stop"},
    {"out", 1, O(out), 0, "output file (default: stdout)"},
    {"task", 1, O(task), BN | BP | BX | TN,
     "blastn: megablast (default), dc-megablast, blastn, blastn-short;\n"
     "             blastp: blastp, blastp-fast, blastp-short; blastx: blastx, blastx-fast;\n"
     "             tblastn: tblastn, tblastn-fast"},
    {"outfmt", 1, O(outfmt), 0,
     "0 pairwise, 5 XML, 15 JSON, or 6, 7, 10 tabular, optionally followed by\n"
     "             field names (default 0, as NCBI BLAST+)"},
    {"num_descriptions", 2, O(num_descriptions), 0,
     "-outfmt 0: number of one-line descriptions (default 500)"},
    {"num_alignments", 2, O(num_alignments), 0,
     "-outfmt 0: number of subjects to show alignments for (default 250)"},
    {"line_length", 2, O(line_length), 0, "-outfmt 0: alignment line length (default 60)"},
    {"evalue", 3, O(evalue), 0, "expectation value threshold (default 10)"},
    {"max_target_seqs", 2, O(max_target_seqs), 0, "maximum number of subject sequences (default 500)"},
    {"max_hsps", 2, O(max_hsps), 0, "maximum number of HSPs per subject per query"},
    {"culling_limit", 2, O(culling_limit), 0,
     "delete a hit whose query range is enveloped by that of at least\n"
     "             this many higher-scoring hits"},
    {"best_hit_overhang", 3, O(best_hit_overhang), 0,
     "Best-Hit algorithm overhang value (recommended: 0.1)"},
    {"best_hit_score_edge", 3, O(best_hit_score_edge), 0,
     "Best-Hit algorithm score edge value (recommended: 0.1)"},
    {"subject_besthit", 0, O(subject_besthit), 0,
     "return only the best HSP for each non-overlapping query region"},
    {"gilist", 1, O(lists.gilist), 0, "search only the database sequences with these gis (file)"},
    {"seqidlist", 1, O(lists.seqidlist), 0, "search only the database sequences with these ids (file)"},
    {"taxids", 1, O(lists.taxids), 0,
     "search only sequences of these taxids and their descendants\n"
     "             (comma-separated; needs taxonomy4blast.sqlite3, as NCBI's)"},
    {"taxidlist", 1, O(lists.taxidlist), 0, "as -taxids, the taxids read from a file"},
    {"negative_gilist", 1, O(lists.negative_gilist), 0, "exclude the sequences with these gis (file)"},
    {"negative_seqidlist", 1, O(lists.negative_seqidlist), 0,
     "exclude the sequences with these ids (file)"},
    {"negative_taxids", 1, O(lists.negative_taxids), 0, "exclude sequences of these taxids"},
    {"negative_taxidlist", 1, O(lists.negative_taxidlist), 0,
     "exclude sequences of the taxids in a file"},
    {"no_taxid_expansion", 0, O(lists.no_taxid_expansion), 0,
     "with the taxid options: the taxids given only, not their descendants"},
    {"num_threads", 2, O(num_threads), 0, "number of threads (default 1)"},
    {"mt_mode", 2, O(mt_mode), BN | BP | BX | TN,
     "with -num_threads: 0 auto (default), 1 split by queries, 2 split by database"},
    {"word_size", 2, O(word_size), 0, "word size for the initial seeds"},
    {"gapopen", 2, O(gapopen), BN | BP | BX | TN, "cost to open a gap"},
    {"gapextend", 2, O(gapextend), BN | BP | BX | TN, "cost to extend a gap"},
    {"reward", 2, O(reward), BN, "reward for a nucleotide match"},
    {"penalty", 2, O(penalty), BN, "penalty for a nucleotide mismatch"},
    {"matrix", 1, O(matrix), BP | BX | TN | TX, "scoring matrix (default BLOSUM62)"},
    {"threshold", 3, O(threshold), BP | BX | TN | TX, "minimum word score for the lookup table"},
    {"window_size", 2, O(window_size), 0, "multiple hits window size (0 = single hit)"},
    {"xdrop_ungap", 3, O(xdrop_ungap), 0, "X-dropoff for ungapped extensions (bits)"},
    {"xdrop_gap", 3, O(xdrop_gap), BN | BP | BX | TN, "X-dropoff for preliminary gapped extensions (bits)"},
    {"xdrop_gap_final", 3, O(xdrop_gap_final), BN | BP | BX | TN, "X-dropoff for final gapped alignment (bits)"},
    {"dust", 1, O(dust), BN, "DUST filtering: 'yes', 'no' or 'level window linker'"},
    {"seg", 1, O(seg), BP | BX | TN | TX, "SEG filtering: 'yes', 'no' or 'window locut hicut'"},
    {"soft_masking", 4, O(soft_masking), 0, "mask only for the lookup table (true/false)"},
    {"lcase_masking", 0, O(lcase_masking), 0, "mask lower-case letters (query, and -subject sequences)"},
    {"comp_based_stats", 1, O(cbs), BP | BX | TN, "composition-based statistics: 0, 1, 2 or 3"},
    {"strand", 1, O(strand), BN | BX | TX, "query strand(s): both, plus or minus"},
    {"query_gencode", 2, O(query_gencode), BX | TX, "genetic code for the query (default 1)"},
    {"db_gencode", 2, O(db_gencode), TN | TX, "genetic code for the database (default 1)"},
    {"perc_identity", 3, O(perc_identity), BN, "minimum percent identity"},
    {"qcov_hsp_perc", 3, O(qcov_hsp_perc), 0, "minimum percent query coverage per HSP"},
    {"ungapped", 0, O(ungapped), BN | BP | BX | TN, "ungapped alignments only"},
    {"no_greedy", 0, O(no_greedy), BN, "use dynamic programming extension with megablast"},
    {"sum_stats", 4, O(sum_stats), BX | TN | TX, "use sum statistics (true/false)"},
};

static void usage(const Args* a)
{
    fprintf(stderr, "usage: %s -query FILE (-db NAME | -subject FILE) [options]\n\noptions:\n",
            a->name);
    for (size_t i = 0; i < sizeof kOpts / sizeof kOpts[0]; i++) {
        if (kOpts[i].progs && !(kOpts[i].progs & (1u << a->prog))) continue;
        fprintf(stderr, "  -%-16s %s\n", kOpts[i].name, kOpts[i].help);
    }
    fprintf(stderr,
            "\nOutput fields for -outfmt 6/7/10 (default: std):\n"
            "  qseqid qgi qacc qaccver qlen sseqid sallseqid sgi sallgi sacc saccver\n"
            "  sallacc slen qstart qend sstart send qseq sseq evalue bitscore score\n"
            "  length pident nident mismatch positive gapopen gaps ppos frames qframe\n"
            "  sframe btop staxid ssciname scomname sblastname sskingdom staxids\n"
            "  sscinames scomnames sblastnames sskingdoms stitle salltitles sstrand\n"
            "  qcovs qcovhsp qcovus std\n");
    exit(1);
}

static int parse_bool(const char* v, const char* name)
{
    if (!strcasecmp(v, "true") || !strcasecmp(v, "t") || !strcmp(v, "1") ||
        !strcasecmp(v, "yes"))
        return 1;
    if (!strcasecmp(v, "false") || !strcasecmp(v, "f") || !strcmp(v, "0") ||
        !strcasecmp(v, "no"))
        return 0;
    die("argument -%s: expected true or false, got '%s'", name, v);
    return 0;
}

static void parse_args(Args* a, int argc, char** argv)
{
    for (int i = 1; i < argc; i++) {
        const char* s = argv[i];
        if (!strcmp(s, "-h") || !strcmp(s, "-help") || !strcmp(s, "--help")) usage(a);
        if (!strcmp(s, "-version")) {
            printf("%s: cblast " CBLAST_VERSION " (NCBI BLAST+ 2.17.0 core)\n", a->name);
            exit(0);
        }
        if (s[0] != '-') die("unexpected argument '%s' (see -help)", s);
        const OptSpec* o = NULL;
        for (size_t k = 0; k < sizeof kOpts / sizeof kOpts[0]; k++)
            if (!strcmp(s + 1, kOpts[k].name)) o = &kOpts[k];
        if (!o || (o->progs && !(o->progs & (1u << a->prog))))
            die("unknown argument '%s' for %s (see -help)", s, a->name);
        char* field = (char*)a + o->off;
        if (o->kind == 0) {
            *(int*)field = 1;
            continue;
        }
        if (i + 1 >= argc) die("argument %s needs a value", s);
        const char* v = argv[++i];
        char* end;
        switch (o->kind) {
        case 1:
            *(const char**)field = v;
            break;
        case 2: {
            errno = 0;
            long x = strtol(v, &end, 10);
            if (*end || errno || x < INT_MIN || x > INT_MAX)
                die("argument %s: '%s' is not an integer", s, v);
            *(int*)field = (int)x;
            break;
        }
        case 3:
            *(double*)field = strtod(v, &end);
            if (*end || end == v) die("argument %s: '%s' is not a number", s, v);
            break;
        case 4:
            *(int*)field = parse_bool(v, o->name);
            break;
        }
    }
    /* the restricting options exclude each other and -subject, as NCBI's
       argument constraints (reported for the later option of a pair) */
    const char* names[] = {"gilist", "seqidlist", "negative_gilist", "negative_seqidlist",
                           "taxids", "taxidlist", "negative_taxids", "negative_taxidlist"};
    const char* vals[] = {a->lists.gilist, a->lists.seqidlist, a->lists.negative_gilist,
                          a->lists.negative_seqidlist, a->lists.taxids, a->lists.taxidlist,
                          a->lists.negative_taxids, a->lists.negative_taxidlist};
    const char* first = NULL;
    for (int k = 0; k < 8; k++) {
        if (!vals[k]) continue;
        if (first || a->subject) {
            fprintf(stderr, "Error: Argument \"%s\". Incompatible with argument:  `%s'\n",
                    first ? names[k] : "subject", first ? first : names[k]);
            exit(1);
        }
        first = names[k];
    }
}

/* ------------------------------------------------------------------ */
/* options (mirrors the BLAST+ option handles and app defaults)        */
/* ------------------------------------------------------------------ */

typedef struct {
    EBlastProgramType ptype;
    LookupTableOptions* lut;
    QuerySetUpOptions* qopt;
    BlastInitialWordOptions* word;
    BlastExtensionOptions* ext;
    BlastHitSavingOptions* hit;
    BlastScoringOptions* score;
    BlastEffectiveLengthsOptions* eff;
    BlastDatabaseOptions* dbopt;
    PSIBlastOptions* psi;
    int strand; /* 1 plus, 2 minus, 3 both; 0 for protein queries */
    int batch_size;
} Opts;

static void set_dust(Opts* o, int on)
{
    SBlastFilterOptions* f = o->qopt->filtering_options;
    if (f->dustOptions) f->dustOptions = SDustOptionsFree(f->dustOptions);
    if (on) SDustOptionsNew(&f->dustOptions);
}

static void set_seg(Opts* o, int on)
{
    SBlastFilterOptions* f = o->qopt->filtering_options;
    if (f->segOptions) f->segOptions = SSegOptionsFree(f->segOptions);
    if (on) SSegOptionsNew(&f->segOptions);
}

static void set_matrix(Opts* o, const char* m)
{
    free(o->score->matrix);
    o->score->matrix = m ? xstrdup(m) : NULL;
}

/* CBlastOptionsLocal::SetWordSize */
static void set_word_size(Opts* o, int ws)
{
    o->lut->word_size = ws;
    if (o->lut->lut_type == eCompressedAaLookupTable && ws <= 4)
        o->lut->lut_type = eAaLookupTable;
    else if (o->lut->lut_type == eAaLookupTable && ws > 4)
        o->lut->lut_type = eCompressedAaLookupTable;
}

/* CBlastProteinOptionsHandle::SetWordSize */
static void prot_set_word_size(Opts* o, int ws)
{
    set_word_size(o, ws);
    switch (ws) {
    case 5: o->lut->threshold = BLAST_WORD_THRESHOLD_BLASTP_FAST; break;
    case 6: o->lut->threshold = BLAST_WORD_THRESHOLD_BLASTP_WD_SZ_6; break;
    case 7: o->lut->threshold = BLAST_WORD_THRESHOLD_BLASTP_WD_SZ_7; break;
    default: o->lut->threshold = BLAST_WORD_THRESHOLD_BLASTP; break;
    }
    o->lut->lut_type = ws > 4 ? eCompressedAaLookupTable : eAaLookupTable;
}

static void common_hit_defaults(Opts* o, int min_diag)
{
    o->hit->hitlist_size = 500;
    o->hit->expect_value = BLAST_EXPECT_VALUE;
    o->hit->percent_identity = 0;
    o->hit->hsp_num_max = 0;
    o->hit->max_hsps_per_subject = 0;
    o->hit->min_diag_separation = min_diag;
    o->hit->cutoff_score = 0;
    o->hit->query_cov_hsp_perc = 0;
}

/* nucleotide handle: SetTraditionalMegablastDefaults / SetTraditionalBlastnDefaults */
static void nucl_defaults(Opts* o, const char* task)
{
    int mb = !strcmp(task, "megablast");
    int dc = !strcmp(task, "dc-megablast");
    /* query */
    set_dust(o, 1);
    o->qopt->filtering_options->mask_at_hash = TRUE;
    o->strand = 3;
    /* lookup */
    if (mb || dc) {
        o->lut->lut_type = eMBLookupTable;
        o->lut->word_size = BLAST_WORDSIZE_MEGABLAST;
        o->lut->threshold = BLAST_WORD_THRESHOLD_MEGABLAST;
        if (dc) {
            o->lut->mb_template_type = 0;
            o->lut->mb_template_length = 18;
            o->lut->word_size = BLAST_WORDSIZE_NUCL;
        }
    } else {
        o->lut->lut_type = eNaLookupTable;
        o->lut->word_size = BLAST_WORDSIZE_NUCL;
        o->lut->threshold = BLAST_WORD_THRESHOLD_BLASTN;
    }
    o->lut->stride = 0;
    /* initial word */
    if (mb) {
        o->word->window_size = BLAST_WINDOW_SIZE_NUCL;
    } else if (dc) {
        o->word->x_dropoff = BLAST_UNGAPPED_X_DROPOFF_NUCL;
        o->word->window_size = BLAST_WINDOW_SIZE_DISC;
    } else {
        o->word->x_dropoff = BLAST_UNGAPPED_X_DROPOFF_NUCL;
        o->word->window_size = BLAST_WINDOW_SIZE_NUCL;
        o->word->scan_range = BLAST_SCAN_RANGE_NUCL;
    }
    /* gapped extension */
    o->word->gap_trigger = BLAST_GAP_TRIGGER_NUCL;
    o->ext->gap_x_dropoff_final = BLAST_GAP_X_DROPOFF_FINAL_NUCL;
    if (mb) {
        o->ext->gap_x_dropoff = BLAST_GAP_X_DROPOFF_GREEDY;
        o->ext->ePrelimGapExt = eGreedyScoreOnly;
        o->ext->eTbackExt = eGreedyTbck;
    } else {
        o->ext->gap_x_dropoff = BLAST_GAP_X_DROPOFF_NUCL;
        o->ext->ePrelimGapExt = eDynProgScoreOnly;
        o->ext->eTbackExt = eDynProgTbck;
    }
    /* scoring */
    set_matrix(o, NULL);
    if (mb) {
        o->score->gap_open = BLAST_GAP_OPEN_MEGABLAST;
        o->score->gap_extend = BLAST_GAP_EXTN_MEGABLAST;
        o->score->reward = 1;
        o->score->penalty = -2;
    } else {
        o->score->gap_open = BLAST_GAP_OPEN_NUCL;
        o->score->gap_extend = BLAST_GAP_EXTN_NUCL;
        o->score->reward = 2;
        o->score->penalty = -3;
    }
    o->score->gapped_calculation = TRUE;
    o->score->complexity_adjusted_scoring = FALSE;
    o->score->is_ooframe = FALSE;
    o->score->shift_pen = INT2_MAX;
    /* hit saving */
    common_hit_defaults(o, (mb || dc) ? 6 : 50);
    o->hit->mask_level = 101;
    o->hit->low_score_perc = 0;

    if (!strcmp(task, "blastn-short")) {
        o->score->reward = 1;
        o->score->penalty = -3;
        o->hit->expect_value = 1000;
        set_word_size(o, 7);
        set_dust(o, 0);
    }
}

/* protein handles (CBlastProteinOptionsHandle and derived) */
static void prot_defaults(Opts* o, Program p)
{
    /* lookup */
    o->lut->lut_type = eAaLookupTable;
    prot_set_word_size(o, BLAST_WORDSIZE_PROT);
    o->lut->threshold = p == P_BLASTX ? BLAST_WORD_THRESHOLD_BLASTX
                       : (p == P_TBLASTN) ? BLAST_WORD_THRESHOLD_TBLASTN
                       : (p == P_TBLASTX) ? BLAST_WORD_THRESHOLD_TBLASTX
                       : BLAST_WORD_THRESHOLD_BLASTP;
    /* query: SEG is enabled by the base handle; blastp (advanced handle),
       tblastn (advanced) and blastx switch it off again */
    set_seg(o, p == P_TBLASTX);
    o->strand = (p == P_BLASTX || p == P_TBLASTX) ? 3 : 0;
    /* initial word */
    o->word->x_dropoff = BLAST_UNGAPPED_X_DROPOFF_PROT;
    o->word->window_size = BLAST_WINDOW_SIZE_PROT;
    /* gapped extension */
    o->ext->gap_x_dropoff = BLAST_GAP_X_DROPOFF_PROT;
    o->ext->gap_x_dropoff_final = BLAST_GAP_X_DROPOFF_FINAL_PROT;
    o->word->gap_trigger = BLAST_GAP_TRIGGER_PROT;
    o->ext->ePrelimGapExt = eDynProgScoreOnly;
    o->ext->eTbackExt = eDynProgTbck;
    if (p != P_TBLASTX) o->ext->compositionBasedStats = eCompositionMatrixAdjust;
    if (p == P_TBLASTX) {
        o->ext->gap_x_dropoff = BLAST_GAP_X_DROPOFF_TBLASTX;
        o->ext->gap_x_dropoff_final = BLAST_GAP_X_DROPOFF_FINAL_TBLASTX;
    }
    /* scoring */
    set_matrix(o, BLAST_DEFAULT_MATRIX);
    o->score->gap_open = BLAST_GAP_OPEN_PROT;
    o->score->gap_extend = BLAST_GAP_EXTN_PROT;
    o->score->gapped_calculation = p == P_TBLASTX ? FALSE : TRUE;
    o->score->is_ooframe = FALSE;
    o->score->shift_pen = INT2_MAX;
    /* hit saving */
    common_hit_defaults(o, 0);
    if (p != P_BLASTP) o->hit->do_sum_stats = TRUE;
    /* subject */
    if (p == P_TBLASTN || p == P_TBLASTX) o->dbopt->genetic_code = BLAST_GENETIC_CODE;
}

static int parse_triple(const char* s, double v[3])
{
    char* end;
    for (int i = 0; i < 3; i++) {
        v[i] = strtod(s, &end);
        if (end == s) return 0;
        s = end;
    }
    while (isspace((unsigned char)*s)) s++;
    return *s == 0;
}

static void apply_args(Opts* o, const Args* a, const char* task)
{
    Program p = a->prog;
    int prot_query = (p == P_BLASTP || p == P_TBLASTN);

    /* filtering defaults of the applications (CFilteringArgs) */
    if (p == P_BLASTN) {
        o->qopt->filtering_options->mask_at_hash = TRUE;
    } else {
        o->qopt->filtering_options->mask_at_hash = FALSE;
        if (p != P_BLASTP) {
            /* blastx/tblastn/tblastx: SEG '12 2.2 2.5' by default */
            set_seg(o, 1);
            o->qopt->filtering_options->segOptions->window = 12;
            o->qopt->filtering_options->segOptions->locut = 2.2;
            o->qopt->filtering_options->segOptions->hicut = 2.5;
        }
    }
    if (a->soft_masking >= 0) o->qopt->filtering_options->mask_at_hash = a->soft_masking ? TRUE : FALSE;
    if (a->seg) {
        double v[3];
        if (!strcasecmp(a->seg, "no")) set_seg(o, 0);
        else if (!strcasecmp(a->seg, "yes")) set_seg(o, 1);
        else if (parse_triple(a->seg, v)) {
            if (!o->qopt->filtering_options->segOptions) set_seg(o, 1);
            o->qopt->filtering_options->segOptions->window = (int)v[0];
            o->qopt->filtering_options->segOptions->locut = v[1];
            o->qopt->filtering_options->segOptions->hicut = v[2];
        } else die("-seg must be 'yes', 'no' or 'window locut hicut'");
    }
    if (a->dust) {
        double v[3];
        if (!strcasecmp(a->dust, "no")) set_dust(o, 0);
        else if (!strcasecmp(a->dust, "yes")) set_dust(o, 1);
        else if (parse_triple(a->dust, v)) {
            if (!o->qopt->filtering_options->dustOptions) set_dust(o, 1);
            o->qopt->filtering_options->dustOptions->level = (int)v[0];
            o->qopt->filtering_options->dustOptions->window = (int)v[1];
            o->qopt->filtering_options->dustOptions->linker = (int)v[2];
        } else die("-dust must be 'yes', 'no' or 'level window linker'");
    }

    /* CGenericSearchArgs */
    if (a->evalue != UNSET_DBL) o->hit->expect_value = a->evalue;
    int go = 0, ge = 0;
    if (a->matrix) {
        BLAST_GetProteinGapExistenceExtendParams(a->matrix, &go, &ge);
        set_matrix(o, a->matrix);
    }
    if (a->gapopen != UNSET_INT) o->score->gap_open = a->gapopen;
    else if (a->matrix) o->score->gap_open = go;
    if (a->gapextend != UNSET_INT) o->score->gap_extend = a->gapextend;
    else if (a->matrix) o->score->gap_extend = ge;
    if (a->xdrop_ungap != UNSET_DBL) o->word->x_dropoff = a->xdrop_ungap;
    if (a->xdrop_gap != UNSET_DBL) o->ext->gap_x_dropoff = a->xdrop_gap;
    if (a->xdrop_gap_final != UNSET_DBL) o->ext->gap_x_dropoff_final = a->xdrop_gap_final;
    if (a->word_size != UNSET_INT) {
        if (prot_query || p == P_BLASTX || p == P_TBLASTX) {
            if (a->word_size > 4) {
                o->lut->lut_type = eCompressedAaLookupTable;
                o->lut->threshold = 19.3;
                if (a->word_size > 5) o->lut->threshold = 21.0;
                if (a->word_size > 6) o->lut->threshold = 20.25;
            }
        }
        set_word_size(o, a->word_size);
    }
    if (a->perc_identity != UNSET_DBL) o->hit->percent_identity = a->perc_identity;
    if (a->qcov_hsp_perc != UNSET_DBL) o->hit->query_cov_hsp_perc = a->qcov_hsp_perc;
    if (a->max_hsps != UNSET_INT) o->hit->max_hsps_per_subject = a->max_hsps;
    if (a->sum_stats >= 0) o->hit->do_sum_stats = a->sum_stats ? TRUE : FALSE;

    /* CHspFilteringArgs (CBlastOptionsLocal::SetCullingLimit,
       SetBestHitOverhang, SetBestHitScoreEdge, SetSubjectBestHit) */
    BlastHSPFilteringOptions** filt = &o->hit->hsp_filt_opt;
    if (a->culling_limit != UNSET_INT && a->culling_limit > 0) {
        if (!*filt) *filt = BlastHSPFilteringOptionsNew();
        BlastHSPCullingOptions* c = BlastHSPCullingOptionsNew(a->culling_limit);
        BlastHSPFilteringOptions_AddCulling(*filt, &c, eBoth);
        o->hit->culling_limit = a->culling_limit;
    }
    if (a->best_hit_overhang != UNSET_DBL || a->best_hit_score_edge != UNSET_DBL) {
        if (!*filt) *filt = BlastHSPFilteringOptionsNew();
        BlastHSPBestHitOptions* bh = BlastHSPBestHitOptionsNew(
            a->best_hit_overhang != UNSET_DBL ? a->best_hit_overhang : kBestHit_OverhangDflt,
            a->best_hit_score_edge != UNSET_DBL ? a->best_hit_score_edge : kBestHit_ScoreEdgeDflt);
        BlastHSPFilteringOptions_AddBestHit(*filt, &bh, eBoth);
    }
    if (a->subject_besthit) {
        if (!*filt) *filt = BlastHSPFilteringOptionsNew();
        BlastHSPSubjectBestHitOptions* sb =
            BlastHSPSubjectBestHitOptionsNew(!Blast_ProgramIsNucleotide(o->ptype));
        BlastHSPFilteringOptions_AddSubjectBestHit(*filt, &sb);
    }

    /* CNuclArgs */
    if (a->penalty != UNSET_INT) o->score->penalty = a->penalty;
    if (a->reward != UNSET_INT) o->score->reward = a->reward;
    if (a->no_greedy) {
        o->ext->ePrelimGapExt = eDynProgScoreOnly;
        o->ext->eTbackExt = eDynProgTbck;
    }

    /* CGappedArgs (not used by tblastx, which is always ungapped) */
    if (p != P_TBLASTX) o->score->gapped_calculation = a->ungapped ? FALSE : TRUE;

    /* CCompositionBasedStatsArgs: default "2" */
    if (p == P_BLASTP || p == P_BLASTX || p == P_TBLASTN) {
        const char* c = a->cbs ? a->cbs : "2";
        int mode = eNoCompositionBasedStats;
        switch (c[0]) {
        case '0': case 'F': case 'f': mode = eNoCompositionBasedStats; break;
        case '1': mode = eCompositionBasedStats; break;
        case 'D': case 'd': case '2': case 'T': case 't': mode = eCompositionMatrixAdjust; break;
        case '3': mode = eCompoForceFullMatrixAdjust; break;
        default: die("-comp_based_stats must be 0, 1, 2 or 3");
        }
        if (a->ungapped && mode != eNoCompositionBasedStats)
            die("Composition-adjusted searched are not supported with an ungapped "
                "search, please add -comp_based_stats F or do a gapped search");
        o->ext->compositionBasedStats = mode;
        if (p == P_BLASTP && mode != eNoCompositionBasedStats && tolower((unsigned char)c[1]) == 'u')
            o->ext->unifiedP = 1;
    }

    /* CWordThresholdArgs / CWindowSizeArg */
    if (p != P_BLASTN) {
        if (a->threshold != UNSET_DBL) {
            o->lut->threshold = a->threshold;
        } else {
            double def = p == P_BLASTX ? BLAST_WORD_THRESHOLD_BLASTX
                         : (p == P_TBLASTN) ? BLAST_WORD_THRESHOLD_TBLASTN
                         : (p == P_TBLASTX) ? BLAST_WORD_THRESHOLD_TBLASTX
                         : BLAST_WORD_THRESHOLD_BLASTP;
            if (o->lut->threshold == def) {
                double t = -1;
                BLAST_GetSuggestedThreshold(o->ptype, o->score->matrix, &t);
                if (t != -1) o->lut->threshold = t;
            }
        }
    }
    if (a->window_size != UNSET_INT) {
        o->word->window_size = a->window_size;
    } else if (p != P_BLASTN) {
        int w = -1;
        BLAST_GetSuggestedWindowSize(o->ptype, o->score->matrix, &w);
        if (w != -1) o->word->window_size = w;
    }

    /* CQueryOptionsArgs */
    if (a->strand && o->strand) {
        if (!strcmp(a->strand, "both")) o->strand = 3;
        else if (!strcmp(a->strand, "plus")) o->strand = 1;
        else if (!strcmp(a->strand, "minus")) o->strand = 2;
        else die("-strand must be both, plus or minus");
    }
    /* CGeneticCodeArgs */
    if (a->query_gencode != UNSET_INT) o->qopt->genetic_code = a->query_gencode;
    if (a->db_gencode != UNSET_INT) o->dbopt->genetic_code = a->db_gencode;
    /* hitlist */
    if (a->max_target_seqs != UNSET_INT) {
        if (a->max_target_seqs < 1) die("-max_target_seqs must be at least 1");
        o->hit->hitlist_size = a->max_target_seqs;
    }
    (void)task;
}

static void opts_init(Opts* o, const Args* a, const char* task)
{
    memset(o, 0, sizeof *o);
    Program p = a->prog;
    static const EBlastProgramType types[] = {eBlastTypeBlastn, eBlastTypeBlastp,
                                              eBlastTypeBlastx, eBlastTypeTblastn,
                                              eBlastTypeTblastx};
    o->ptype = types[p];
    BlastQuerySetUpOptionsNew(&o->qopt);
    o->word = xcalloc(1, sizeof *o->word);
    o->lut = xcalloc(1, sizeof *o->lut);
    o->ext = xcalloc(1, sizeof *o->ext);
    o->hit = xcalloc(1, sizeof *o->hit);
    o->score = xcalloc(1, sizeof *o->score);
    BlastEffectiveLengthsOptionsNew(&o->eff);
    BlastDatabaseOptionsNew(&o->dbopt);
    PSIBlastOptionsNew(&o->psi);

    if (p == P_BLASTN) nucl_defaults(o, task);
    else prot_defaults(o, p);

    /* task variants for protein programs */
    if (p == P_BLASTP && !strcmp(task, "blastp-short")) {
        set_matrix(o, "PAM30");
        o->score->gap_open = 9;
        o->score->gap_extend = 1;
        o->hit->expect_value = 20000;
        prot_set_word_size(o, 2);
        set_seg(o, 0);
    } else if (!strcmp(task, "blastp-fast") || !strcmp(task, "blastx-fast") ||
               !strcmp(task, "tblastn-fast")) {
        prot_set_word_size(o, 5);
        o->lut->lut_type = eCompressedAaLookupTable;
        o->lut->threshold = BLAST_WORD_THRESHOLD_BLASTP_FAST;
        if (p == P_BLASTP) o->ext->chaining = TRUE;
    }

    /* CBlastOptionsLocal::SetProgram */
    o->score->program_number = o->lut->program_number = o->word->program_number =
        o->ext->program_number = o->hit->program_number = o->ptype;
    if (!Blast_SubjectIsTranslated(o->ptype)) o->dbopt->genetic_code = 0;

    apply_args(o, a, task);

    switch (p) {
    case P_BLASTN:
        o->batch_size = !strcmp(task, "megablast") ? 5000000
                        : !strcmp(task, "dc-megablast") ? 500000 : 100000;
        break;
    case P_BLASTP: o->batch_size = 10000; break;
    case P_TBLASTN: o->batch_size = 20000; break;
    default: o->batch_size = 10002; break;
    }
}

static void opts_free(Opts* o)
{
    BlastQuerySetUpOptionsFree(o->qopt);
    BlastInitialWordOptionsFree(o->word);
    LookupTableOptionsFree(o->lut);
    BlastExtensionOptionsFree(o->ext);
    BlastHitSavingOptionsFree(o->hit);
    BlastScoringOptionsFree(o->score);
    BlastEffectiveLengthsOptionsFree(o->eff);
    BlastDatabaseOptionsFree(o->dbopt);
    PSIBlastOptionsFree(o->psi);
}

/* ------------------------------------------------------------------ */
/* queries                                                             */
/* ------------------------------------------------------------------ */

static unsigned char complement4na(unsigned char c)
{
    return (unsigned char)(((c & 1) << 3) | ((c & 2) << 1) | ((c & 4) >> 1) | ((c & 8) >> 3));
}

static Uint1* gencode_ncbistdaa(int id)
{
    Uint1* gc = GenCodeSingletonFind((Uint4)id);
    if (gc) return gc;
    const char* aa = gencode_ncbieaa(id);
    if (!aa) die("unknown genetic code %d", id);
    Uint1 buf[64];
    for (int i = 0; i < 64; i++) buf[i] = AMINOACID_TO_NCBISTDAA[(unsigned char)aa[i]];
    GenCodeSingletonAdd((Uint4)id, buf);
    return GenCodeSingletonFind((Uint4)id);
}

static int query_is_nucl(Program p) { return p == P_BLASTN || p == P_BLASTX || p == P_TBLASTX; }

/* the complement of an IUPAC nucleotide letter (upper case) */
static char complement_iupac(char c)
{
    static const char from[] = "ACGTRYSWKMBDHVN", to[] = "TGCAYRSWMKVHDBN";
    const char* p = strchr(from, c);
    return p ? to[p - from] : 'N';
}

/* clean a FASTA record into a Query (BLAST drops '-' from queries) */
/* a query or -subject sequence from a FASTA record; sequences without an id
   are called <prefix>_<index + 1> ("Query_1", "Subject_1") */
void sequence_from_fasta(int is_nucl, FastaRecord* r, Query* q, long index, const char* prefix)
{
    memset(q, 0, sizeof *q);
    q->index = index;
    /* the title is the first defline: NCBI's FASTA reader stops at a
       Ctrl-A (the separator of the deflines of identical sequences), and
       the title at any other control character too, tab included */
    const char* d = r->defline;
    while (*d == ' ' || *d == '\t') d++; /* white space after '>' is skipped */
    size_t tl = 0;
    while (d[tl] && (unsigned char)d[tl] >= 0x20) tl++;
    while (tl && isspace((unsigned char)d[tl - 1])) tl--;
    q->defline = xstrndup(d, tl);
    size_t n = 0;
    /* the id ends at white space or at a Ctrl-A (defline separator) */
    while (d[n] && d[n] != '\x01' && !isspace((unsigned char)d[n])) n++;
    if (n) q->id = xstrndup(d, n);
    else {
        char tmp[32];
        snprintf(tmp, sizeof tmp, "%s_%ld", prefix, index + 1);
        q->id = xstrdup(tmp);
    }
    q->seq = xmalloc(r->len + 1);
    int len = 0, bad = 0, cap = 0;
    for (size_t i = 0; i < r->len; i++) {
        unsigned char raw = (unsigned char)r->seq[i];
        unsigned char c = (unsigned char)toupper(raw);
        if (c == '-') continue;
        /* lower-case letters (the reader keeps case only with -lcase_masking)
           become mask intervals, as CFastaReader's fLowercase makes them */
        if (islower(raw)) {
            if (q->nlcase && q->lcase[q->nlcase - 1][1] == len - 1) {
                q->lcase[q->nlcase - 1][1] = len;
            } else {
                if (q->nlcase == cap) {
                    cap = cap ? cap * 2 : 8;
                    q->lcase = xrealloc(q->lcase, (size_t)cap * sizeof *q->lcase);
                }
                q->lcase[q->nlcase][0] = q->lcase[q->nlcase][1] = len;
                q->nlcase++;
            }
        }
        if (is_nucl) {
            if (c == 'U') c = 'T';
            if (!IUPACNA_TO_NCBI4NA[c] && c != 'N') {
                bad++;
                c = 'N';
            }
        } else {
            if (!AMINOACID_TO_NCBISTDAA[c] && c != '-') {
                bad++;
                c = 'X';
            }
        }
        q->seq[len++] = (char)c;
    }
    q->seq[len] = 0;
    q->len = len;
    if (r->dropped)
        warn("%s '%s': ignoring %ld invalid residue(s)",
             strcmp(prefix, "Query") ? "subject" : "query", q->id, r->dropped);
    if (bad) warn("%s '%s': %d invalid residue(s) replaced by %s",
                  strcmp(prefix, "Query") ? "subject" : "query", q->id, bad, is_nucl ? "N" : "X");
}

static void free_queries(Query* q, int n)
{
    for (int i = 0; i < n; i++) {
        free(q[i].id);
        free(q[i].defline);
        free(q[i].seq);
        free(q[i].lcase);
    }
    free(q);
}

/* Build BlastQueryInfo, the encoded query buffer and the DUST masks,
   as SetupQueryInfo_OMF / SetupQueries_OMF do. */
static void setup_queries(const Opts* o, Program p, QueryBatch* b)
{
    EBlastProgramType pt = o->ptype;
    int nctx = BLAST_GetNumberOfContexts(pt);
    int translate = Blast_QueryIsTranslated(pt);
    int is_na = (p == P_BLASTN);
    BlastQueryInfo* qi = BlastQueryInfoNew(pt, b->nqueries);
    if ((is_na || translate) && o->strand == 2) qi->first_context = translate ? 3 : 1;

    Uint4 max_len = 0, min_len = INT4_MAX;
    for (int j = 0; j < b->nqueries; j++) {
        Uint4 len = (Uint4)b->queries[j].len;
        int base = j * nctx;
        for (int i = 0; i < nctx; i++) {
            Uint4 ctx_len;
            if (translate) {
                Uint4 pl = (Uint4)BLAST_GetTranslatedProteinLength(len, (unsigned)i);
                if (pl > max_len) max_len = pl;
                if (pl < min_len) min_len = pl;
                ctx_len = pl;
                if (o->strand == 1) { ctx_len = i < 3 ? pl : 0; min_len = 0; }
                if (o->strand == 2) { ctx_len = i < 3 ? 0 : pl; min_len = 0; }
            } else if (is_na) {
                if (i == 0) {
                    if (len > max_len) max_len = len;
                    if (len < min_len) min_len = len;
                }
                ctx_len = len;
                if (o->strand == 1) { ctx_len = i == 0 ? len : 0; min_len = 0; }
                if (o->strand == 2) { ctx_len = i == 1 ? len : 0; min_len = 0; }
            } else {
                if (len > max_len) max_len = len;
                if (len < min_len) min_len = len;
                ctx_len = len;
            }
            /* s_QueryInfo_SetContext */
            BlastContextInfo* c = &qi->contexts[base + i];
            if (base + i) {
                BlastContextInfo* prev = &qi->contexts[base + i - 1];
                Uint4 shift = prev->query_length ? (Uint4)prev->query_length + 1 : 0;
                c->query_offset = prev->query_offset + (Int4)shift;
            } else {
                c->query_offset = 0;
            }
            c->query_length = (Int4)ctx_len;
            if (ctx_len == 0) c->is_valid = FALSE;
        }
    }
    qi->max_length = max_len;
    qi->min_length = min_len;

    int buflen = QueryInfo_GetSeqBufLen(qi);
    Uint1* buf = xcalloc((size_t)buflen + 1, 1);
    BlastMaskLoc* mask = BlastMaskLocNew(b->nqueries * nctx);
    Uint1* gc = translate ? gencode_ncbistdaa(o->qopt->genetic_code) : NULL;

    for (int j = 0; j < b->nqueries; j++) {
        const Query* q = &b->queries[j];
        int base = j * nctx;
        int len = q->len;
        if (len == 0) {
            warn("query '%s' is empty; skipping it", q->id);
            continue;
        }
        if (translate || is_na) {
            /* [S][plus][S][minus][S] */
            Uint1* s = xmalloc((size_t)2 * len + 3);
            Uint1 sentinel = kNuclSentinel;
            s[0] = s[len + 1] = s[2 * len + 2] = sentinel;
            for (int i = 0; i < len; i++) {
                unsigned char c4 = IUPACNA_TO_NCBI4NA[(unsigned char)q->seq[i]];
                if (!c4) c4 = 0xF;
                s[1 + i] = c4;
                s[len + 2 + (len - 1 - i)] = complement4na(c4);
            }
            if (is_na) {
                for (int i = 1; i <= 2 * len + 1; i++)
                    if (i != len + 1) s[i] = NCBI4NA_TO_BLASTNA[s[i]];
                Uint1* src = s;
                size_t n = (size_t)2 * len + 3;
                int idx = base;
                if (o->strand == 1) n = (size_t)len + 2;
                if (o->strand == 2) { src = s + len + 1; n = (size_t)len + 2; idx = base + 1; }
                memcpy(&buf[qi->contexts[idx].query_offset], src, n);
            } else {
                Uint1* rev = o->strand == 3 ? s + len + 1 : (o->strand == 2 ? s + len + 1 : NULL);
                for (int i = 0; i < nctx; i++) {
                    if (qi->contexts[base + i].query_length <= 0) continue;
                    BLAST_GetTranslation(s + 1, rev, len, qi->contexts[base + i].frame,
                                         &buf[qi->contexts[base + i].query_offset], gc);
                }
            }
            free(s);
        } else {
            Uint1* dst = &buf[qi->contexts[base].query_offset];
            dst[0] = kProtSentinel;
            for (int i = 0; i < len; i++) {
                unsigned char c = (unsigned char)q->seq[i];
                if (c == 'O') c = 'X';
                dst[1 + i] = AMINOACID_TO_NCBISTDAA[c];
            }
            dst[1 + len] = kProtSentinel;
        }

        /* DUST (blastn): same plus-strand intervals for both strand contexts */
        if (is_na && o->qopt->filtering_options->dustOptions) {
            const SDustOptions* d = o->qopt->filtering_options->dustOptions;
            DustMasks m;
            if (o->strand == 2) {
                /* NCBI dusts the query as searched (CSeqVector of the minus
                   strand Seq-loc), so the reverse complement, and maps the
                   intervals back to plus-strand coordinates */
                char* rc = xmalloc((size_t)len + 1);
                for (int i = 0; i < len; i++) rc[i] = complement_iupac(q->seq[len - 1 - i]);
                rc[len] = 0;
                dust_sequence(rc, (uint32_t)len, d->level, d->window, d->linker, &m);
                free(rc);
                for (int k = 0; k < m.n; k++) {
                    uint32_t from = m.r[k].from;
                    m.r[k].from = (uint32_t)len - 1 - m.r[k].to;
                    m.r[k].to = (uint32_t)len - 1 - from;
                }
                for (int k = 0; k < m.n / 2; k++) {
                    DustRange x = m.r[k];
                    m.r[k] = m.r[m.n - 1 - k];
                    m.r[m.n - 1 - k] = x;
                }
            } else {
                dust_sequence(q->seq, (uint32_t)len, d->level, d->window, d->linker, &m);
            }
            for (int s = 0; s < 2; s++) {
                if (o->strand == 1 && s == 1) continue;
                if (o->strand == 2 && s == 0) continue;
                BlastSeqLoc* head = NULL;
                for (int k = 0; k < m.n; k++)
                    BlastSeqLocNew(&head, (Int4)m.r[k].from, (Int4)m.r[k].to);
                mask->seqloc_array[base + s] = head;
            }
            dust_free(&m);
        }

        /* -lcase_masking: the lower-case runs join the masks of every
           context searched (s_AddMask, CBlastQueryFilteredFrames): plus-strand
           coordinates on both strands of a nucleotide query, protein
           coordinates in each frame of a translated one; the core merges
           them with its own filtering */
        for (int k = 0; k < q->nlcase; k++) {
            for (int i = 0; i < nctx; i++) {
                if (qi->contexts[base + i].query_length <= 0) continue;
                int from = q->lcase[k][0], to = q->lcase[k][1];
                if (translate) {
                    /* CBlastQueryFilteredFrames::UseProteinCoords */
                    int frame = BLAST_ContextToFrame(eBlastTypeBlastx, (Uint4)i);
                    int lo = from, hi = to;
                    if (frame < 0) {
                        from = (len + frame - hi) / CODON_LENGTH;
                        to = (len + frame - lo) / CODON_LENGTH;
                    } else {
                        from = (lo - frame + 1) / CODON_LENGTH;
                        to = (hi - frame + 1) / CODON_LENGTH;
                    }
                    int flen = (len - (abs(frame) - 1)) / CODON_LENGTH;
                    if (from < 0) from = 0;
                    if (to < 0) to = 0;
                    if (from >= flen) from = flen - 1;
                    if (to >= flen) to = flen - 1;
                }
                BlastSeqLocNew(&mask->seqloc_array[base + i], from, to);
            }
        }
    }

    BLAST_SequenceBlk* blk = NULL;
    BlastSeqBlkNew(&blk);
    BlastSeqBlkSetSequence(blk, buf, buflen - 2);
    blk->lcase_mask = mask;
    blk->lcase_mask_allocated = TRUE;
    b->seqblk = blk;
    b->qinfo = qi;
}

/* ------------------------------------------------------------------ */
/* search                                                              */
/* ------------------------------------------------------------------ */

typedef struct {
    const Opts* o;
    BLAST_SequenceBlk* query;
    BlastQueryInfo* qinfo;
    BlastSeqSrc* seqsrc;
    BlastScoreBlk* sbp;
    LookupTableWrap* lut;
    BlastHSPStream* stream;
    BlastDiagnostics* diag;
    int status;
} PrelimJob;

static void* prelim_thread(void* arg)
{
    PrelimJob* j = arg;
    j->status = Blast_RunPreliminarySearchWithInterrupt(
        j->o->ptype, j->query, j->qinfo, j->seqsrc, j->o->score, j->sbp, j->lut,
        j->o->word, j->o->ext, j->o->hit, j->o->eff, j->o->psi, j->o->dbopt,
        j->stream, j->diag, NULL, NULL);
    return NULL;
}

static char* matrix_path(const char* name, Boolean is_prot)
{
    (void)name;
    (void)is_prot;
    return NULL; /* only the built-in matrices are available */
}

static void report_message(Blast_Message* msg, const char* what)
{
    for (; msg; msg = msg->next)
        if (msg->message) {
            if (msg->severity >= eBlastSevError)
                warn("%s: %s", what, msg->message);
            else
                warn("%s", msg->message);
        }
}

/* The set-up messages of a search that could run are warnings about single
   queries (Blast_Message2TSearchMessages): the formatters print them with the
   query's results, prefixed by its id as CBlastPrepareSequences sets it. */
static void buf_put_str(Buf* b, const char* s) { buf_put(b, s, strlen(s)); }

static void add_query_warning(QueryBatch* b, int qi, const char* text)
{
    if (!b->warnings) {
        b->warnings = xcalloc((size_t)b->nqueries, sizeof *b->warnings);
        b->warning_idlen = xcalloc((size_t)b->nqueries, sizeof *b->warning_idlen);
    }
    Buf w = {0};
    const Query* q = &b->queries[qi];
    if (!b->warnings[qi]) {
        /* "Query_<n> <defline>", cut to 25 letters and ".. " if longer than 35 */
        char id[64];
        snprintf(id, sizeof id, "Query_%ld", q->index + 1);
        Buf full = {0};
        buf_put_str(&full, id);
        if (q->defline && *q->defline) {
            buf_putc(&full, ' ');
            buf_put_str(&full, q->defline);
        }
        if (full.len > 35) {
            full.len = 25;
            buf_put_str(&full, ".. ");
        }
        buf_put(&w, full.data, full.len);
        buf_put_str(&w, ": ");
        b->warning_idlen[qi] = (int)w.len;
        buf_free(&full);
    } else {
        /* a message already given for this query is given once */
        if (strstr(b->warnings[qi], text)) return;
        buf_put_str(&w, b->warnings[qi]);
        free(b->warnings[qi]);
    }
    buf_put_str(&w, text);
    buf_putc(&w, ' ');
    buf_putc(&w, 0);
    b->warnings[qi] = (char*)w.data;
}

/* GetSequenceProtein: O is searched as X, with a warning (positions are
   0-based, at most 20 listed); it comes before the engine's messages */
static void o_warnings(QueryBatch* b)
{
    for (int qi = 0; qi < b->nqueries; qi++) {
        const Query* q = &b->queries[qi];
        Buf w = {0};
        int n = 0;
        for (int i = 0; i < q->len; i++) {
            if (q->seq[i] != 'O') continue;
            char tmp[32];
            if (n == 0)
                buf_put_str(&w, "One or more O characters replaced by X for alignment score "
                                "calculations at positions ");
            if (n < 20) {
                snprintf(tmp, sizeof tmp, n ? ", %d" : "%d", i);
                buf_put_str(&w, tmp);
            }
            n++;
        }
        if (n > 20) buf_put_str(&w, ",... (only first 20 shown)");
        if (n) {
            buf_putc(&w, 0);
            add_query_warning(b, qi, (const char*)w.data);
        }
        buf_free(&w);
    }
}

static void query_warnings(const Blast_Message* msg, QueryBatch* b)
{
    for (; msg; msg = msg->next) {
        if (!msg->message) continue;
        if (msg->severity >= eBlastSevError) {
            warn("%s", msg->message);
            continue;
        }
        for (int qi = 0; qi < b->nqueries; qi++) {
            if (msg->context != kBlastMessageNoContext &&
                b->qinfo->contexts[msg->context].query_index != qi)
                continue;
            add_query_warning(b, qi, msg->message);
        }
    }
}

/* CSetupFactory::CreateHspWriter: the preliminary stage collects HSPs with
   the culling or best-hit filter when one is set, else the collector */
static BlastHSPWriter* create_writer(const Opts* o, QueryBatch* b)
{
    const BlastHSPFilteringOptions* f = o->hit->hsp_filt_opt;
    Boolean gapped = o->score->gapped_calculation;
    int cbs = o->ext->compositionBasedStats;
    /* score edge 0 means best-hit only in the preliminary stage: skipped */
    if (f && f->best_hit && f->best_hit->score_edge == 0) f = NULL;
    BlastHSPWriterInfo* wi;
    if (f && f->best_hit && (f->best_hit_stage & ePrelimSearch)) {
        BlastHSPBestHitParams* p = BlastHSPBestHitParamsNew(o->hit, f->best_hit, cbs, gapped);
        p->overhang = 0; /* no overhang in the preliminary stage */
        wi = BlastHSPBestHitInfoNew(p);
    } else if (f && f->culling_opts && (f->culling_stage & ePrelimSearch)) {
        BlastHSPCullingParams* p = BlastHSPCullingParamsNew(o->hit, f->culling_opts, cbs, gapped);
        if (p->culling_max > 1) p->culling_max += 3;
        wi = BlastHSPCullingInfoNew(p);
    } else {
        wi = BlastHSPCollectorInfoNew(BlastHSPCollectorParamsNew(o->hit, cbs, gapped));
    }
    return BlastHSPWriterNew(&wi, b->qinfo, b->seqblk);
}

/* CSetupFactory::CreateHspPipe: the same filter again after the traceback */
static BlastHSPPipe* create_pipe(const Opts* o, QueryBatch* b)
{
    const BlastHSPFilteringOptions* f = o->hit->hsp_filt_opt;
    Boolean gapped = o->score->gapped_calculation;
    int cbs = o->ext->compositionBasedStats;
    BlastHSPPipeInfo* pinfo = NULL;
    if (f && f->best_hit && (f->best_hit_stage & eTracebackSearch)) {
        BlastHSPPipeInfo_Add(&pinfo, BlastHSPBestHitPipeInfoNew(
                                         BlastHSPBestHitParamsNew(o->hit, f->best_hit, cbs, gapped)));
    } else if (f && f->culling_opts && (f->culling_stage & eTracebackSearch)) {
        BlastHSPPipeInfo_Add(&pinfo, BlastHSPCullingPipeInfoNew(
                                         BlastHSPCullingParamsNew(o->hit, f->culling_opts, cbs, gapped)));
    }
    return BlastHSPPipeNew(&pinfo, b->qinfo);
}

/* returns results (possibly NULL if nothing could be searched) */
static BlastHSPResults* run_batch(const Opts* o, QueryBatch* b, BlastSeqSrc* seqsrc,
                                  int nthreads)
{
    BlastSeqLoc* lookup_segments = NULL;
    BlastMaskLoc* core_masks = NULL;
    BlastScoreBlk* sbp = NULL;
    Blast_Message* msg = NULL;
    if (Blast_QueryIsProtein(o->ptype)) o_warnings(b);
    Int2 st = BLAST_MainSetUp(o->ptype, o->qopt, o->score, b->seqblk, b->qinfo, 1.0,
                              &lookup_segments, &core_masks, &sbp, &msg, matrix_path);
    /* query offset -> context table for BSearchContextInfo (cblast core
       change, see ncbi/MODIFICATIONS.md); the threads only read it */
    if (st == 0 && BlastQueryInfoBuildContextMap(b->qinfo) != 0) die("out of memory");
    if (st != 0) {
        int fatal = !msg || msg->severity >= eBlastSevError;
        report_message(msg, "search setup failed");
        Blast_MessageFree(msg);
        BlastSeqLocFree(lookup_segments);
        if (fatal) {
            BlastMaskLocFree(core_masks);
            BlastScoreBlkFree(sbp);
            return NULL;
        }
    } else {
        query_warnings(msg, b);
        Blast_MessageFree(msg);
    }
    /* the formatters show the masked query regions */
    b->masks = core_masks;
    msg = NULL;

    LookupTableWrap* lut = NULL;
    st = LookupTableWrapInit_MT(b->seqblk, o->lut, o->qopt, lookup_segments, sbp, &lut,
                                NULL, &msg, seqsrc, (Uint4)nthreads);
    BlastSeqLocFree(lookup_segments);
    if (st != 0) {
        report_message(msg, "lookup table");
        die("could not build the lookup table (error %d)", st);
    }
    Blast_MessageFree(msg);

    MT_LOCK diag_lock = NULL, stream_lock = NULL;
    BlastDiagnostics* diag;
    if (nthreads > 1) {
        diag_lock = MT_LOCK_Create();
        diag = Blast_DiagnosticsInitMT(diag_lock);
    } else {
        diag = Blast_DiagnosticsInit();
    }
    BlastHSPWriter* writer = create_writer(o, b);
    BlastHSPStream* stream = BlastHSPStreamNew(o->ptype, o->ext, TRUE, b->qinfo->num_queries,
                                               writer);
    if (nthreads > 1) {
        stream_lock = MT_LOCK_Create();
        BlastHSPStreamRegisterMTLock(stream, stream_lock);
    }
    BlastHSPStreamRegisterPipe(stream, create_pipe(o, b), eTracebackSearch);

    /* CBlastPrelimSearch::Run */
    if (!BlastSeqSrcGetNumSeqs(seqsrc))
        for (int qi = 0; qi < b->nqueries; qi++)
            add_query_warning(b, qi, "Filtering resulted in an empty database.");
    BlastSeqSrcResetChunkIterator(seqsrc);
    if (nthreads <= 1) {
        PrelimJob j = {o, b->seqblk, b->qinfo, seqsrc, sbp, lut, stream, diag, 0};
        prelim_thread(&j);
        st = (Int2)j.status;
    } else {
        PrelimJob* jobs = xcalloc((size_t)nthreads, sizeof *jobs);
        CbThread** th = xcalloc((size_t)nthreads, sizeof *th);
        for (int t = 0; t < nthreads; t++) {
            jobs[t] = (PrelimJob){o, b->seqblk, BlastQueryInfoDup(b->qinfo),
                                  BlastSeqSrcCopy(seqsrc), sbp, lut, stream, diag, 0};
            if (!(th[t] = cb_thread_start(prelim_thread, &jobs[t])))
                die("cannot create thread");
        }
        st = 0;
        for (int t = 0; t < nthreads; t++) {
            cb_thread_join(th[t]);
            if (jobs[t].status) st = (Int2)jobs[t].status;
            BlastQueryInfoFree(jobs[t].qinfo);
            BlastSeqSrcFree(jobs[t].seqsrc);
        }
        free(jobs);
        free(th);
    }
    LookupTableWrapFree(lut);
    if (st != 0) die("preliminary search failed (error %d)", st);

    BlastHSPResults* results = NULL;
    st = Blast_RunTracebackSearchWithInterrupt(
        o->ptype, b->seqblk, b->qinfo, seqsrc, o->score, o->ext, o->hit, o->eff, o->dbopt,
        o->psi, sbp, stream, NULL, NULL, &results, NULL, NULL, (size_t)nthreads);
    if (st != 0) die("traceback failed (error %d)", st);

    BlastHSPStreamFree(stream);
    Blast_DiagnosticsFree(diag);
    b->sbp = sbp; /* the formatters print its Karlin-Altschul parameters */
    return results;
}

/* reads queries until the batch holds at least batch_size letters, as
   CBlastNodeInputReader does; returns 0 at the end of the input */
static int read_batch(FastaReader* fr, FastaRecord* rec, Program p, long batch_size,
                      long* qindex, QueryBatch* b)
{
    memset(b, 0, sizeof *b);
    int cap = 0;
    long total = 0;
    while (total < batch_size) {
        if (!fasta_next(fr, rec)) break;
        if (b->nqueries == cap) {
            cap = cap ? cap * 2 : 64;
            b->queries = xrealloc(b->queries, (size_t)cap * sizeof *b->queries);
        }
        sequence_from_fasta(query_is_nucl(p), rec, &b->queries[b->nqueries], (*qindex)++, "Query");
        total += b->queries[b->nqueries].len;
        b->nqueries++;
    }
    return b->nqueries > 0;
}

static void batch_free(QueryBatch* b, BlastHSPResults* results)
{
    Blast_HSPResultsFree(results);
    BlastScoreBlkFree(b->sbp);
    BlastMaskLocFree(b->masks);
    BlastSequenceBlkFree(b->seqblk);
    BlastQueryInfoFree(b->qinfo);
    if (b->warnings)
        for (int i = 0; i < b->nqueries; i++) free(b->warnings[i]);
    free(b->warnings);
    free(b->warning_idlen);
    free_queries(b->queries, b->nqueries);
}

/* -mt_mode 0 (auto) as the NCBI applications decide it (s_GetMT1Cutoffs in
   blastn_app.cpp, blastp_app.cpp, blastx_app.cpp and tblastn_app.cpp):
   split by queries when the database is small and the query file large */
static int split_by_queries(const Args* a, const Opts* o, const BlastDb* db, int nthreads)
{
    if (nthreads <= 1 || a->prog == P_TBLASTX) return 0;
    int mode = a->mt_mode == UNSET_INT ? 0 : a->mt_mode;
    if (mode < 0 || mode > 2) die("-mt_mode must be 0, 1 or 2");
    if (mode == 2) return 0;
    int64_t max_db, min_q;
    int ws = o->lut->word_size;
    switch (a->prog) {
    case P_BLASTN:
        if (ws < 10) max_db = 150000000, min_q = 1500000;
        else max_db = 6000000000LL, min_q = 10000000;
        break;
    case P_BLASTP:
        max_db = ws > 4 ? 2500000000LL : 740000000;
        min_q = 200000;
        break;
    case P_BLASTX: max_db = 900000000, min_q = 1250000; break;
    default: /* tblastn */
        max_db = ws > 4 ? 350000000 : 280000000;
        min_q = 200000;
        break;
    }
    int64_t total = (int64_t)db->search_len; /* GetTotalLength: of the included sequences */
    if (mode == 1) {
        if (total > max_db)
            fprintf(stderr, "Warning: [%s] This database is probably too large to benefit "
                    "from -mt_mode=1. We suggest using -mt_mode=1 only if the database is "
                    "less than %lld %s or if the search is limited by an option such as "
                    "-taxids, -taxidlist or -gilist.\n", a->name, (long long)max_db,
                    db->is_prot ? "residues" : "bases");
        return 1;
    }
    int64_t qsize;
    if (total >= max_db || strcmp(a->query, "-") == 0 || (qsize = pf_file_size(a->query)) < 0)
        return 0;
    return qsize > min_q;
}

/* -mt_mode 1: each thread searches whole query batches on its own, with one
   thread per batch, as CBlastMasterNode does; results are written in input
   order */
typedef struct {
    QueryBatch b;
    BlastHSPResults* results;
    int done;
} MtqSlot;

typedef struct {
    CbMutex* mu;
    CbCond* cv;
    const Opts* o;
    Program prog;
    const BlastDb* db;
    FastaReader* fr;
    FastaRecord* rec;
    Formatter* tab;
    long batch_size, qindex, next_read, next_write;
    int more, nslots;
    MtqSlot* slots;
} MtqState;

static void* mtq_thread(void* arg)
{
    MtqState* m = arg;
    DbSeqSrcData ssd;
    BlastSeqSrc* seqsrc = db_seqsrc_new(&ssd, m->db); /* own chunk iterator */
    if (!seqsrc) die("cannot create sequence source");
    for (;;) {
        QueryBatch b;
        cb_mutex_lock(m->mu);
        while (m->more && m->next_read - m->next_write >= m->nslots)
            cb_cond_wait(m->cv, m->mu);
        if (!m->more || !read_batch(m->fr, m->rec, m->prog, m->batch_size, &m->qindex, &b)) {
            m->more = 0;
            cb_cond_broadcast(m->cv);
            cb_mutex_unlock(m->mu);
            break;
        }
        long idx = m->next_read++;
        cb_mutex_unlock(m->mu);

        setup_queries(m->o, m->prog, &b);
        BlastHSPResults* results = run_batch(m->o, &b, seqsrc, 1);
        dbfilter_drop_unnamed(m->db, results);

        cb_mutex_lock(m->mu);
        MtqSlot* s = &m->slots[idx % m->nslots];
        s->b = b;
        s->results = results;
        s->done = 1;
        for (s = &m->slots[m->next_write % m->nslots]; s->done;
             s = &m->slots[m->next_write % m->nslots]) {
            /* NCBI BLAST+ gives each batch a CBlastFormat of its own and so
               writes a complete report per batch: several XML or JSON
               documents in one file. cblast writes the batches into one
               report, as with -mt_mode 2 (README, "Known differences"). */
            formatter_write_batch(m->tab, &s->b, s->results);
            batch_free(&s->b, s->results);
            s->done = 0;
            m->next_write++;
        }
        cb_cond_broadcast(m->cv);
        cb_mutex_unlock(m->mu);
    }
    BlastSeqSrcFree(seqsrc);
    return NULL;
}

static void run_split_by_queries(const Opts* o, Program prog, const BlastDb* db,
                                 FastaReader* fr, FastaRecord* rec, Formatter* tab,
                                 long batch_size, int nthreads)
{
    MtqState m = {.o = o, .prog = prog, .db = db, .fr = fr, .rec = rec, .tab = tab,
                  .batch_size = batch_size, .more = 1, .nslots = 2 * nthreads};
    m.mu = cb_mutex_new();
    formatter_set_per_node(tab);
    m.cv = cb_cond_new();
    m.slots = xcalloc((size_t)m.nslots, sizeof *m.slots);
    CbThread** th = xcalloc((size_t)nthreads, sizeof *th);
    for (int t = 0; t < nthreads; t++)
        if (!(th[t] = cb_thread_start(mtq_thread, &m))) die("cannot create thread");
    for (int t = 0; t < nthreads; t++) cb_thread_join(th[t]);
    free(th);
    free(m.slots);
    cb_cond_free(m.cv);
    cb_mutex_free(m.mu);
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */

static const char* default_task(Program p)
{
    switch (p) {
    case P_BLASTN: return "megablast";
    case P_BLASTP: return "blastp";
    case P_BLASTX: return "blastx";
    case P_TBLASTN: return "tblastn";
    default: return "tblastx";
    }
}

static int task_valid(Program p, const char* t)
{
    static const char* kTasks[][5] = {
        {"megablast", "dc-megablast", "blastn", "blastn-short", NULL},
        {"blastp", "blastp-fast", "blastp-short", NULL},
        {"blastx", "blastx-fast", NULL},
        {"tblastn", "tblastn-fast", NULL},
        {"tblastx", NULL},
    };
    for (int i = 0; kTasks[p][i]; i++)
        if (!strcmp(kTasks[p][i], t)) return 1;
    return 0;
}

/* the number that starts an -outfmt value, -1 if there is none */
static int outfmt_number(const char* spec)
{
    spec += strspn(spec, " \t");
    size_t n = strspn(spec, "0123456789");
    if (n == 0 || n > 3 || (spec[n] && spec[n] != ' ' && spec[n] != '\t')) return -1;
    return atoi(spec);
}

int blast_main(const char* program, int argc, char** argv)
{
    Args a;
    memset(&a, 0, sizeof a);
    a.name = program;
    if (!strcmp(program, "blastn")) a.prog = P_BLASTN;
    else if (!strcmp(program, "blastp")) a.prog = P_BLASTP;
    else if (!strcmp(program, "blastx")) a.prog = P_BLASTX;
    else if (!strcmp(program, "tblastn")) a.prog = P_TBLASTN;
    else a.prog = P_TBLASTX;
    a.evalue = a.perc_identity = a.qcov_hsp_perc = a.threshold = UNSET_DBL;
    a.xdrop_ungap = a.xdrop_gap = a.xdrop_gap_final = UNSET_DBL;
    a.best_hit_overhang = a.best_hit_score_edge = UNSET_DBL;
    a.culling_limit = UNSET_INT;
    a.max_target_seqs = a.max_hsps = a.num_threads = a.mt_mode = a.word_size = UNSET_INT;
    a.num_descriptions = a.num_alignments = a.line_length = UNSET_INT;
    a.gapopen = a.gapextend = a.reward = a.penalty = a.window_size = UNSET_INT;
    a.query_gencode = a.db_gencode = UNSET_INT;
    a.soft_masking = a.sum_stats = -1;
    parse_args(&a, argc, argv);
    if (!a.query) {
        if (!a.db && !a.subject) usage(&a);
        a.query = "-"; /* NCBI's default: standard input */
    }
    /* CHspFilteringArgs constraints: ranges, then the exclusions (which hold
       even for -culling_limit 0) */
    if (a.culling_limit != UNSET_INT && a.culling_limit < 0)
        die("Argument \"culling_limit\". Illegal value, expected >=0:  `%d'", a.culling_limit);
    if (a.best_hit_overhang != UNSET_DBL &&
        !(a.best_hit_overhang > kBestHit_OverhangMin && a.best_hit_overhang < kBestHit_OverhangMax))
        die("Argument \"best_hit_overhang\". Illegal value, expected (>0 and <0.5):  `%g'",
            a.best_hit_overhang);
    if (a.best_hit_score_edge != UNSET_DBL &&
        !(a.best_hit_score_edge > kBestHit_ScoreEdgeMin && a.best_hit_score_edge < kBestHit_ScoreEdgeMax))
        die("Argument \"best_hit_score_edge\". Illegal value, expected (>0 and <0.5):  `%g'",
            a.best_hit_score_edge);
    if (a.culling_limit != UNSET_INT && a.best_hit_overhang != UNSET_DBL)
        die("Argument \"culling_limit\". Incompatible with argument:  `best_hit_overhang'");
    if (a.culling_limit != UNSET_INT && a.best_hit_score_edge != UNSET_DBL)
        die("Argument \"culling_limit\". Incompatible with argument:  `best_hit_score_edge'");
    if (a.subject && a.db) die("Argument \"subject\". Incompatible with argument:  `db'");
    if (a.subject_loc && a.db) die("Argument \"subject_loc\". Incompatible with argument:  `db'");
    if (a.mt_mode != UNSET_INT && a.num_threads == UNSET_INT)
        die("Argument \"num_threads\". Must be specified, as it is required by argument:  `mt_mode'");
    if (!a.db && !a.subject)
        die("Either a BLAST database or subject sequence(s) must be specified");

    const char* task = a.task ? a.task : default_task(a.prog);
    if (!task_valid(a.prog, task)) die("task '%s' is not supported by %s", task, program);
    int nthreads = a.num_threads == UNSET_INT ? 1 : a.num_threads;
    if (nthreads < 1) die("-num_threads must be at least 1");
    if (a.subject && a.num_threads != UNSET_INT) {
        fprintf(stderr, "Warning: [%s] 'num_threads' is currently ignored when 'subject' is "
                "specified.\n", program);
        nthreads = 1;
    }
    if (nthreads > 1) {
        long ncpu = cb_cpu_count();
        if (ncpu > 0 && nthreads > ncpu) {
            warn("Number of threads was reduced to %ld to match the number of "
                 "available CPUs", ncpu);
            nthreads = (int)ncpu;
        }
    }
    /* output counts and hit list size (CFormattingArgs::ExtractAlgorithmOptions) */
    const char* outfmt = a.outfmt ? a.outfmt : "0";
    int report = outfmt_number(outfmt) == 0;
    int set_nd = a.num_descriptions != UNSET_INT, set_na = a.num_alignments != UNSET_INT;
    if (a.max_target_seqs != UNSET_INT && (set_nd || set_na))
        die("argument -max_target_seqs cannot be used with -%s",
            set_nd ? "num_descriptions" : "num_alignments");
    if ((set_nd && a.num_descriptions < 0) || (set_na && a.num_alignments < 0))
        die("-num_descriptions and -num_alignments must be at least 0");
    if (a.line_length != UNSET_INT && a.line_length < 1) die("-line_length must be at least 1");
    int hitlist = a.max_target_seqs != UNSET_INT ? a.max_target_seqs : 500;
    int ndescr, naligns;
    if (report) {
        ndescr = set_nd ? a.num_descriptions : 500;
        naligns = set_na ? a.num_alignments : 250;
        if (a.max_target_seqs != UNSET_INT) ndescr = naligns = a.max_target_seqs;
        if (set_nd || set_na) hitlist = ndescr > naligns ? ndescr : naligns;
    } else {
        if (set_nd)
            fprintf(stderr, "Warning: [%s] The parameter -num_descriptions is ignored for "
                    "output formats > 4 . Use -max_target_seqs to control output\n", program);
        if (a.line_length != UNSET_INT)
            fprintf(stderr, "Warning: [%s] The parameter -line_length is not applicable for "
                    "output formats > 4 .\n", program);
        if (a.max_target_seqs == UNSET_INT && set_na) hitlist = a.num_alignments;
        ndescr = naligns = hitlist;
    }
    if (hitlist < 1) die("the number of subject sequences to report must be at least 1");
    if (hitlist < 5)
        fprintf(stderr, "Warning: [%s] Examining 5 or more matches is recommended\n", program);

    Opts o;
    opts_init(&o, &a, task);
    o.hit->hitlist_size = hitlist;
    if (o.lut->word_size < 2 && a.prog == P_BLASTN) die("-word_size must be at least 4");
    if (Blast_QueryIsTranslated(o.ptype) && !gencode_ncbieaa(o.qopt->genetic_code))
        die("unknown query genetic code %d", o.qopt->genetic_code);
    if (Blast_SubjectIsTranslated(o.ptype) && !gencode_ncbieaa(o.dbopt->genetic_code))
        die("unknown database genetic code %d", o.dbopt->genetic_code);
    {
        Blast_Message* vmsg = NULL;
        if (BLAST_ValidateOptions(o.ptype, o.ext, o.score, o.lut, o.word, o.hit, &vmsg) != 0) {
            /* the reason is the error, whatever severity the core gave it */
            const char* why = NULL;
            for (Blast_Message* m = vmsg; m && !why; m = m->next) why = m->message;
            die("%s", why ? why : "invalid search options");
        }
        Blast_MessageFree(vmsg);
    }

    int db_is_prot = (a.prog == P_BLASTP || a.prog == P_BLASTX);
    BlastDb db;
    DbSeqSrcData ssd;
    SubjectSet subjects;
    BlastSeqSrc* seqsrc;
    GenCodeSingletonInit();
    if (a.subject) {
        /* SetupSubjects_OMF: the subjects' genetic code is BLAST_GENETIC_CODE */
        subjects_read(&subjects, &db, a.subject, o.ptype, a.subject_loc, a.lcase_masking, program,
                      Blast_SubjectIsTranslated(o.ptype) ? gencode_ncbistdaa(BLAST_GENETIC_CODE)
                                                         : NULL);
        seqsrc = subjects_seqsrc_new(&subjects);
    } else {
        blastdb_open(&db, a.db, db_is_prot);
        dbfilter_apply(&db, &a.lists, a.name);
        seqsrc = db_seqsrc_new(&ssd, &db);
    }
    if (!seqsrc) die("cannot create sequence source");

    if (Blast_SubjectIsTranslated(o.ptype)) gencode_ncbistdaa(o.dbopt->genetic_code);
    /* add the query code now: the threads of -mt_mode 1 only look codes up */
    if (Blast_QueryIsTranslated(o.ptype)) gencode_ncbistdaa(o.qopt->genetic_code);

    FILE* out = stdout;
    if (a.out && strcmp(a.out, "-") != 0) {
        out = fopen(a.out, "wb");
        if (!out) die("cannot create output file '%s'", a.out);
    }
    char* filter_string = BlastFilteringOptionsToString(o.qopt->filtering_options);
    SearchInfo info = {a.prog, program, o.ptype, o.score->matrix, o.qopt->genetic_code,
                       o.dbopt->genetic_code, &db, a.subject ? db.name : a.db,
                       o.score->gapped_calculation};
    info.megablast = !strcmp(task, "megablast");
    info.bl2seq = a.subject != NULL;
    info.reward = o.score->reward;
    info.penalty = o.score->penalty;
    info.gap_open = o.score->gap_open;
    info.gap_extend = o.score->gap_extend;
    info.word_threshold = o.lut->threshold;
    info.window_size = o.word->window_size;
    info.evalue = o.hit->expect_value;
    info.filter_string = filter_string ? filter_string : "";
    info.cbs = o.ext->compositionBasedStats;
    info.sum_stats = o.hit->do_sum_stats;
    info.num_descriptions = ndescr;
    info.num_alignments = naligns;
    info.line_length = a.line_length != UNSET_INT ? a.line_length : 60;
    Formatter* tab = formatter_new(outfmt, out, &info);
    if (!tab) exit(1);

    FastaReader fr;
    FastaRecord rec = {0};
    fasta_open(&fr, a.query);
    fr.keep_case = a.lcase_masking;
    fr.alphabet = query_is_nucl(a.prog) ? FASTA_NUCL : FASTA_PROT;
    long qindex = 0;
    if (split_by_queries(&a, &o, &db, nthreads)) {
        /* CBlastNodeInputReader uses GetQueryBatchSize, doubled for blastx-fast */
        long bs = o.batch_size * (!strcmp(task, "blastx-fast") ? 2 : 1);
        run_split_by_queries(&o, a.prog, &db, &fr, &rec, tab, bs, nthreads);
    } else {
        QueryBatch b;
        while (read_batch(&fr, &rec, a.prog, o.batch_size, &qindex, &b)) {
            setup_queries(&o, a.prog, &b);
            BlastHSPResults* results = run_batch(&o, &b, seqsrc, nthreads);
            dbfilter_drop_unnamed(&db, results);
            if (a.subject) subjects_remap(&subjects, results, o.ptype);
            formatter_write_batch(tab, &b, results);
            batch_free(&b, results);
        }
    }
    if (fr.recno == 0) fprintf(stderr, "Warning: [%s] Query is Empty!\n", a.name);
    fasta_close(&fr);
    fasta_record_free(&rec);
    formatter_finish(tab);
    formatter_free(tab);
    free(filter_string);
    if (out != stdout && fclose(out) != 0) die("error writing '%s'", a.out);
    if (out == stdout && fflush(stdout) != 0) die("error writing output");

    GenCodeSingletonFini();
    BlastSeqSrcFree(seqsrc);
    if (a.subject) subjects_free(&subjects, &db);
    else blastdb_close(&db);
    opts_free(&o);
    return 0;
}
