/* cblast: portable threads (POSIX threads, or the Windows API)
 *
 * Used by the front end and, in place of OpenMP, by the two parallel loops
 * of the NCBI core (blast_traceback.c, blast_kappa.c), so that cblast
 * builds with any C compiler and needs no OpenMP runtime.
 */
#ifndef CBLAST_CB_THREAD_H
#define CBLAST_CB_THREAD_H

#ifdef __cplusplus
extern "C" {
#endif

typedef struct CbThread CbThread;
typedef struct CbMutex CbMutex;
typedef struct CbCond CbCond;

/* start a thread (8 MB stack); NULL if it cannot be created */
CbThread* cb_thread_start(void* (*fn)(void*), void* arg);
/* wait for the thread to end, and free it */
void cb_thread_join(CbThread* t);

CbMutex* cb_mutex_new(void);
void cb_mutex_free(CbMutex* m);
void cb_mutex_lock(CbMutex* m);
int cb_mutex_trylock(CbMutex* m); /* 1 if locked */
void cb_mutex_unlock(CbMutex* m);

CbCond* cb_cond_new(void);
void cb_cond_free(CbCond* c);
void cb_cond_wait(CbCond* c, CbMutex* m);
void cb_cond_broadcast(CbCond* c);

/* process-wide locks, for "#pragma omp critical(name)" */
enum { CB_CRITICAL_TRACEBACK_RETVAL, CB_CRITICAL_TRACEBACK_GENCODE, CB_CRITICAL_KAPPA_INTERRUPT,
       CB_CRITICAL_COUNT };
void cb_critical_enter(int id);
void cb_critical_leave(int id);

/* number of online processors (at least 1) */
int cb_cpu_count(void);

/* "#pragma omp parallel for num_threads(nthreads)": body(ctx, i, tid) for
   every i in [0, n), tid in [0, nthreads). With CB_SCHEDULE_STATIC each
   thread runs the contiguous block libgomp gives it for schedule(static);
   with CB_SCHEDULE_DYNAMIC the threads take the next i in turn. One thread
   (nthreads <= 1) runs the loop in the calling thread. */
enum { CB_SCHEDULE_DYNAMIC, CB_SCHEDULE_STATIC };
void cb_parallel_for(int n, int nthreads, int schedule, void (*body)(void* ctx, int i, int tid),
                     void* ctx);

#ifdef __cplusplus
}
#endif

#endif
