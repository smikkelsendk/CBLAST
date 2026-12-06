/* cblast: portable threads (see cblast/cb_thread.h) */
#include <cblast/cb_thread.h>

#include <stdlib.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <process.h>
#else
#include <pthread.h>
#include <unistd.h>
#endif

enum { kStackSize = 8 << 20 };

#ifdef _WIN32

struct CbThread {
    HANDLE h;
    void* (*fn)(void*);
    void* arg;
    unsigned short x87_cw;
    unsigned int mxcsr;
};

/* Floating-point state is per thread, and a new Windows thread does not take
 * its creator's: it starts with x87 53-bit precision (control word 0x27f),
 * while the MinGW-w64 start-up code gives the main thread 64-bit precision
 * (0x37f). MinGW's exp, log and pow use the x87 unit, so their results, and
 * the e-values computed from them, would depend on which thread computes
 * them: threaded output would change from run to run. Each thread therefore
 * starts with the x87 control word and SSE control bits of its creator. */
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#  include <xmmintrin.h>
#  define CB_FP_STATE 1
static void s_FpGet(CbThread* t)
{
    __asm__ __volatile__("fnstcw %0" : "=m"(t->x87_cw));
    t->mxcsr = _mm_getcsr() & ~0x3fu;  /* control bits, not exception flags */
}
static void s_FpSet(const CbThread* t)
{
    __asm__ __volatile__("fldcw %0" : : "m"(t->x87_cw));
    _mm_setcsr(t->mxcsr);
}
#endif
struct CbMutex { SRWLOCK l; };
struct CbCond { CONDITION_VARIABLE c; };

static unsigned __stdcall s_ThreadMain(void* p)
{
    CbThread* t = (CbThread*)p;
#ifdef CB_FP_STATE
    s_FpSet(t);
#endif
    t->fn(t->arg);
    return 0;
}

CbThread* cb_thread_start(void* (*fn)(void*), void* arg)
{
    CbThread* t = (CbThread*)malloc(sizeof *t);
    if (!t) return NULL;
    t->fn = fn;
    t->arg = arg;
#ifdef CB_FP_STATE
    s_FpGet(t);
#endif
    t->h = (HANDLE)_beginthreadex(NULL, kStackSize, s_ThreadMain, t,
                                  STACK_SIZE_PARAM_IS_A_RESERVATION, NULL);
    if (!t->h) {
        free(t);
        return NULL;
    }
    return t;
}

void cb_thread_join(CbThread* t)
{
    if (!t) return;
    WaitForSingleObject(t->h, INFINITE);
    CloseHandle(t->h);
    free(t);
}

CbMutex* cb_mutex_new(void)
{
    CbMutex* m = (CbMutex*)malloc(sizeof *m);
    if (m) InitializeSRWLock(&m->l);
    return m;
}
void cb_mutex_free(CbMutex* m) { free(m); }
void cb_mutex_lock(CbMutex* m) { AcquireSRWLockExclusive(&m->l); }
int cb_mutex_trylock(CbMutex* m) { return TryAcquireSRWLockExclusive(&m->l) != 0; }
void cb_mutex_unlock(CbMutex* m) { ReleaseSRWLockExclusive(&m->l); }

CbCond* cb_cond_new(void)
{
    CbCond* c = (CbCond*)malloc(sizeof *c);
    if (c) InitializeConditionVariable(&c->c);
    return c;
}
void cb_cond_free(CbCond* c) { free(c); }
void cb_cond_wait(CbCond* c, CbMutex* m) { SleepConditionVariableSRW(&c->c, &m->l, INFINITE, 0); }
void cb_cond_broadcast(CbCond* c) { WakeAllConditionVariable(&c->c); }

static SRWLOCK s_Critical[CB_CRITICAL_COUNT] = {SRWLOCK_INIT, SRWLOCK_INIT, SRWLOCK_INIT};
void cb_critical_enter(int id) { AcquireSRWLockExclusive(&s_Critical[id]); }
void cb_critical_leave(int id) { ReleaseSRWLockExclusive(&s_Critical[id]); }

int cb_cpu_count(void)
{
    DWORD n = GetActiveProcessorCount(ALL_PROCESSOR_GROUPS);
    return n > 0 ? (int)n : 1;
}

#else /* POSIX */

struct CbThread { pthread_t t; };
struct CbMutex { pthread_mutex_t m; };
struct CbCond { pthread_cond_t c; };

CbThread* cb_thread_start(void* (*fn)(void*), void* arg)
{
    CbThread* t = (CbThread*)malloc(sizeof *t);
    if (!t) return NULL;
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    /* macOS gives secondary threads 512 KB by default */
    pthread_attr_setstacksize(&attr, kStackSize);
    int rc = pthread_create(&t->t, &attr, fn, arg);
    pthread_attr_destroy(&attr);
    if (rc != 0) {
        free(t);
        return NULL;
    }
    return t;
}

void cb_thread_join(CbThread* t)
{
    if (!t) return;
    pthread_join(t->t, NULL);
    free(t);
}

CbMutex* cb_mutex_new(void)
{
    CbMutex* m = (CbMutex*)malloc(sizeof *m);
    if (m) pthread_mutex_init(&m->m, NULL);
    return m;
}
void cb_mutex_free(CbMutex* m)
{
    if (!m) return;
    pthread_mutex_destroy(&m->m);
    free(m);
}
void cb_mutex_lock(CbMutex* m) { pthread_mutex_lock(&m->m); }
int cb_mutex_trylock(CbMutex* m) { return pthread_mutex_trylock(&m->m) == 0; }
void cb_mutex_unlock(CbMutex* m) { pthread_mutex_unlock(&m->m); }

CbCond* cb_cond_new(void)
{
    CbCond* c = (CbCond*)malloc(sizeof *c);
    if (c) pthread_cond_init(&c->c, NULL);
    return c;
}
void cb_cond_free(CbCond* c)
{
    if (!c) return;
    pthread_cond_destroy(&c->c);
    free(c);
}
void cb_cond_wait(CbCond* c, CbMutex* m) { pthread_cond_wait(&c->c, &m->m); }
void cb_cond_broadcast(CbCond* c) { pthread_cond_broadcast(&c->c); }

static pthread_mutex_t s_Critical[CB_CRITICAL_COUNT] = {
    PTHREAD_MUTEX_INITIALIZER, PTHREAD_MUTEX_INITIALIZER, PTHREAD_MUTEX_INITIALIZER};
void cb_critical_enter(int id) { pthread_mutex_lock(&s_Critical[id]); }
void cb_critical_leave(int id) { pthread_mutex_unlock(&s_Critical[id]); }

int cb_cpu_count(void)
{
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int)n : 1;
}

#endif

/* ------------------------------------------------------------------ */
/* parallel loop                                                       */
/* ------------------------------------------------------------------ */

typedef struct {
    int n, nthreads, schedule;
    void (*body)(void*, int, int);
    void* ctx;
    CbMutex* lock; /* dynamic schedule: next */
    int next;
} SLoop;

typedef struct {
    SLoop* loop;
    int tid;
} SWorker;

static void s_RunWorker(SLoop* l, int tid)
{
    if (l->schedule == CB_SCHEDULE_STATIC) {
        /* gomp_iter_static_next for schedule(static) without a chunk size */
        int q = l->n / l->nthreads, t = l->n % l->nthreads;
        if (tid < t) {
            t = 0;
            q++;
        }
        int s0 = q * tid + t;
        for (int i = s0; i < s0 + q; i++) l->body(l->ctx, i, tid);
        return;
    }
    for (;;) {
        cb_mutex_lock(l->lock);
        int i = l->next < l->n ? l->next++ : -1;
        cb_mutex_unlock(l->lock);
        if (i < 0) return;
        l->body(l->ctx, i, tid);
    }
}

static void* s_WorkerMain(void* p)
{
    SWorker* w = (SWorker*)p;
    s_RunWorker(w->loop, w->tid);
    return NULL;
}

void cb_parallel_for(int n, int nthreads, int schedule, void (*body)(void* ctx, int i, int tid),
                     void* ctx)
{
    if (nthreads <= 1) {
        for (int i = 0; i < n; i++) body(ctx, i, 0);
        return;
    }
    SLoop l = {n, nthreads, schedule, body, ctx, cb_mutex_new(), 0};
    SWorker* w = (SWorker*)calloc((size_t)nthreads, sizeof *w);
    CbThread** th = (CbThread**)calloc((size_t)nthreads, sizeof *th);
    for (int t = 0; t < nthreads; t++) {
        w[t].loop = &l;
        w[t].tid = t;
    }
    /* the calling thread is thread 0, as in OpenMP */
    for (int t = 1; t < nthreads; t++) th[t] = cb_thread_start(s_WorkerMain, &w[t]);
    s_RunWorker(&l, 0);
    for (int t = 1; t < nthreads; t++) {
        if (th[t]) cb_thread_join(th[t]);
        else s_RunWorker(&l, t); /* thread creation failed: run its share here */
    }
    free(th);
    free(w);
    cb_mutex_free(l.lock);
}
