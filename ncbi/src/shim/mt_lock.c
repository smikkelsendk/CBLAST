/* cblast: the MT_LOCK shim, on the portable threads of cb_thread.c */
#include <connect/ncbi_core.h>
#include <cblast/cb_thread.h>
#include <stdlib.h>
struct MT_LOCK_tag { CbMutex* m; };
MT_LOCK MT_LOCK_Create(void) {
    MT_LOCK lk = (MT_LOCK)malloc(sizeof(*lk));
    if (lk) lk->m = cb_mutex_new();
    return lk;
}
int MT_LOCK_DoInternal(MT_LOCK lk, EMT_Lock how) {
    switch (how) {
    case eMT_Lock: case eMT_LockRead: cb_mutex_lock(lk->m); return 1;
    case eMT_TryLock: case eMT_TryLockRead: return cb_mutex_trylock(lk->m);
    case eMT_Unlock: cb_mutex_unlock(lk->m); return 1;
    }
    return 0;
}
MT_LOCK MT_LOCK_Delete(MT_LOCK lk) {
    if (lk) { cb_mutex_free(lk->m); free(lk); }
    return NULL;
}
