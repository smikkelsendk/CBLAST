/* cblast shim: replaces the NCBI connect library's ncbi_core.h.
 * The BLAST core only needs the MT_LOCK mutex abstraction. */
#ifndef CBLAST_NCBI_CORE_H
#define CBLAST_NCBI_CORE_H
#include <corelib/ncbitype.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { eMT_Lock, eMT_LockRead, eMT_Unlock, eMT_TryLock, eMT_TryLockRead } EMT_Lock;
struct MT_LOCK_tag;
typedef struct MT_LOCK_tag* MT_LOCK;
MT_LOCK MT_LOCK_Create(void);
int     MT_LOCK_DoInternal(MT_LOCK lk, EMT_Lock how);
MT_LOCK MT_LOCK_Delete(MT_LOCK lk);
#define MT_LOCK_Do(lk, how) ((lk) ? MT_LOCK_DoInternal((lk), (how)) : -1)
#ifdef __cplusplus
}
#endif
#endif
