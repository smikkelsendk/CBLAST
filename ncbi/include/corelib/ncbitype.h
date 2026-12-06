/* cblast shim: replaces the NCBI C++ Toolkit's corelib/ncbitype.h */
#ifndef CBLAST_NCBITYPE_H
#define CBLAST_NCBITYPE_H
#include <stdint.h>
typedef int8_t   Int1;  typedef uint8_t  Uint1;
typedef int16_t  Int2;  typedef uint16_t Uint2;
typedef int32_t  Int4;  typedef uint32_t Uint4;
typedef int64_t  Int8;  typedef uint64_t Uint8;
#define NCBI_CONST_INT8(v)  INT64_C(v)
#define NCBI_CONST_UINT8(v) UINT64_C(v)
#define NCBI_FAKE_WARNING
#endif
