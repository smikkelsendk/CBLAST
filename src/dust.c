/* cblast: symmetric DUST low-complexity masker
 *
 * A line-by-line port of NCBI's CSymDustMasker (algo/dustmask/symdust.cpp),
 * including its use of CRandom for 'N' bases, so that the masked regions
 * are identical to NCBI BLAST+.
 */
#include "dust.h"
#include "ncbi_random.h"
#include "util.h"

#include <stdlib.h>
#include <string.h>

#define TRIPLET_MASK 0x3F
#define MAX_WINDOW 64

typedef struct {
    uint32_t first, second;
    uint32_t score;
    uint32_t len;
} Perfect;

typedef struct {
    Perfect* v; /* v[0] is the front of NCBI's std::list */
    int n, cap;
} PerfectList;

static void pl_insert(PerfectList* p, int at, Perfect x)
{
    if (p->n == p->cap) {
        p->cap = p->cap ? p->cap * 2 : 16;
        p->v = xrealloc(p->v, (size_t)p->cap * sizeof *p->v);
    }
    memmove(p->v + at + 1, p->v + at, (size_t)(p->n - at) * sizeof *p->v);
    p->v[at] = x;
    p->n++;
}

static Perfect mk_perfect(uint32_t start, uint32_t stop, uint32_t score, uint32_t len)
{
    Perfect p = {start, stop, score, len};
    return p;
}

/* std::deque<Uint1> limited to MAX_WINDOW entries; index 0 = front */
/* MAX_WINDOW is a power of two: the ring index is masked, not divided */
typedef struct {
    uint8_t buf[MAX_WINDOW];
    uint32_t head;
    int size;
} Deque;

static uint8_t dq_at(const Deque* d, uint32_t i) { return d->buf[(d->head + i) & (MAX_WINDOW - 1)]; }
static uint8_t dq_back(const Deque* d) { return dq_at(d, (uint32_t)d->size - 1); }
static void dq_pop_back(Deque* d) { d->size--; }
static void dq_push_front(Deque* d, uint8_t t)
{
    d->head = (d->head + MAX_WINDOW - 1) & (MAX_WINDOW - 1);
    d->buf[d->head] = t;
    d->size++;
}

typedef struct {
    Deque list;
    uint32_t start, stop, max_size;
    uint8_t low_k;
    uint32_t L;
    PerfectList* P;
    const uint32_t* thresholds;
    uint8_t c_w[64], c_v[64];
    uint32_t r_w, r_v, num_diff;
} Triplets;

static void add_info(uint32_t* r, uint8_t* c, uint8_t t) { *r += c[t]; ++c[t]; }
static void rem_info(uint32_t* r, uint8_t* c, uint8_t t) { --c[t]; *r -= c[t]; }

static int shift_high(Triplets* w, uint8_t t)
{
    uint8_t s = dq_back(&w->list);
    dq_pop_back(&w->list);
    rem_info(&w->r_w, w->c_w, s);
    if (w->c_w[s] == 0) --w->num_diff;
    ++w->start;
    dq_push_front(&w->list, t);
    if (w->c_w[t] == 0) ++w->num_diff;
    add_info(&w->r_w, w->c_w, t);
    ++w->stop;
    if (w->num_diff <= 1) {
        pl_insert(w->P, 0, mk_perfect(w->start, w->stop + 1, 0, 0));
        return 0;
    }
    return 1;
}

static int shift_window(Triplets* w, uint8_t t)
{
    if ((uint32_t)w->list.size >= w->max_size) {
        if (w->num_diff <= 1) return shift_high(w, t);
        uint8_t s = dq_back(&w->list);
        dq_pop_back(&w->list);
        rem_info(&w->r_w, w->c_w, s);
        if (w->c_w[s] == 0) --w->num_diff;
        if (w->L == w->start) {
            ++w->L;
            rem_info(&w->r_v, w->c_v, s);
        }
        ++w->start;
    }
    dq_push_front(&w->list, t);
    if (w->c_w[t] == 0) ++w->num_diff;
    add_info(&w->r_w, w->c_w, t);
    add_info(&w->r_v, w->c_v, t);
    if (w->c_v[t] > w->low_k) {
        uint32_t off = (uint32_t)w->list.size - (w->L - w->start) - 1;
        uint8_t cur;
        do {
            rem_info(&w->r_v, w->c_v, dq_at(&w->list, off));
            ++w->L;
            cur = dq_at(&w->list, off);
            off--;
        } while (cur != t);
    }
    ++w->stop;
    if ((uint32_t)w->list.size >= w->max_size && w->num_diff <= 1) {
        w->P->n = 0;
        pl_insert(w->P, 0, mk_perfect(w->start, w->stop + 1, 0, 0));
        return 0;
    }
    return 1;
}

static int needs_processing(const Triplets* w)
{
    uint32_t count = w->stop - w->L;
    return count < (uint32_t)w->list.size && 10 * w->r_w > w->thresholds[count];
}

static void find_perfect(Triplets* w)
{
    PerfectList* P = w->P;
    uint8_t counts[64];
    uint32_t count = w->stop - w->L;
    memcpy(counts, w->c_v, sizeof counts);
    uint32_t score = w->r_v;
    int pi = 0;
    uint32_t max_perfect_score = 0;
    uint32_t max_len = 0;
    uint32_t pos = w->L - 1;
    for (uint32_t k = count; k < (uint32_t)w->list.size; ++k, ++count, --pos) {
        uint8_t tr = dq_at(&w->list, k);
        uint8_t cnt = counts[tr];
        add_info(&score, counts, tr);
        if (cnt > 0 && score * 10 > w->thresholds[count]) {
            while (pi < P->n && pos <= P->v[pi].first) {
                if (max_perfect_score == 0 ||
                    max_len * P->v[pi].score > max_perfect_score * P->v[pi].len) {
                    max_perfect_score = P->v[pi].score;
                    max_len = P->v[pi].len;
                }
                ++pi;
            }
            if (max_perfect_score == 0 || score * max_len >= max_perfect_score * count) {
                max_perfect_score = score;
                max_len = count;
                pl_insert(P, pi, mk_perfect(pos, w->stop + 1, max_perfect_score, count));
            }
        }
    }
}

static uint8_t convert(NcbiRandom* rnd, char r)
{
    switch (r) {
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    case 'N': return (uint8_t)(ncbi_random_get(rnd) & 3);
    default: return 0;
    }
}

static void save_masked_regions(DustMasks* res, PerfectList* P, uint32_t linker,
                                uint32_t wstart, uint32_t start)
{
    if (P->n == 0) return;
    Perfect b = P->v[P->n - 1];
    if (b.first < wstart) {
        uint32_t f = b.first + start, s2 = b.second + start;
        if (res->n) {
            uint32_t s = res->r[res->n - 1].to;
            if (s + linker >= f) {
                res->r[res->n - 1].to = s > s2 ? s : s2;
            } else {
                dust_add(res, f, s2);
            }
        } else {
            dust_add(res, f, s2);
        }
        while (P->n && P->v[P->n - 1].first < wstart) P->n--;
    }
}

void dust_add(DustMasks* m, uint32_t from, uint32_t to)
{
    if (m->n == m->cap) {
        m->cap = m->cap ? m->cap * 2 : 16;
        m->r = xrealloc(m->r, (size_t)m->cap * sizeof *m->r);
    }
    m->r[m->n].from = from;
    m->r[m->n].to = to;
    m->n++;
}

void dust_free(DustMasks* m)
{
    free(m->r);
    memset(m, 0, sizeof *m);
}

void dust_sequence(const char* seq, uint32_t len, int level, int window, int linker,
                   DustMasks* res)
{
    memset(res, 0, sizeof *res);
    if (len == 0) return;
    if (level < 2 || level > 64) level = 20;
    if (window < 8 || window > 64) window = 64;
    if (linker < 1 || linker > 32) linker = 1;
    uint8_t low_k = (uint8_t)(level / 5);
    uint32_t thresholds[MAX_WINDOW];
    thresholds[0] = 1;
    for (int i = 1; i < window - 2; ++i) thresholds[i] = (uint32_t)(i * level);

    NcbiRandom rnd;
    ncbi_random_reset(&rnd);
    PerfectList P = {0};

    uint32_t start = 0, stop = len - 1;
    while (stop > 2 + start) {
        P.n = 0;
        Triplets w;
        memset(&w, 0, sizeof w);
        w.max_size = (uint32_t)window - 2;
        w.low_k = low_k;
        w.P = &P;
        w.thresholds = thresholds;

        uint32_t it = start;
        char c1 = seq[it], c2 = seq[++it];
        uint8_t t1 = convert(&rnd, c1);
        uint8_t t = (uint8_t)((t1 << 2) + convert(&rnd, c2));
        it = start + w.stop + 2;
        int done = 0;
        while (!done && it <= stop) {
            save_masked_regions(res, &P, (uint32_t)linker, w.start, start);
            t = (uint8_t)(((t << 2) & TRIPLET_MASK) + (convert(&rnd, seq[it]) & 3));
            ++it;
            if (shift_window(&w, t)) {
                if (needs_processing(&w)) find_perfect(&w);
            } else {
                while (it <= stop) {
                    save_masked_regions(res, &P, (uint32_t)linker, w.start, start);
                    t = (uint8_t)(((t << 2) & TRIPLET_MASK) + (convert(&rnd, seq[it]) & 3));
                    if (shift_window(&w, t)) {
                        done = 1;
                        break;
                    }
                    ++it;
                }
            }
        }
        uint32_t wstart = w.start;
        while (P.n) {
            save_masked_regions(res, &P, (uint32_t)linker, wstart, start);
            ++wstart;
        }
        if (w.start > 0)
            start += w.start;
        else
            break;
    }
    free(P.v);
}
