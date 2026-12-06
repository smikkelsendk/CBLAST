#!/usr/bin/env python3
"""Dump a v4/v5 BLAST database volume (index, packed sequence, ambiguity words)."""
import sys
def rd(d, o): return int.from_bytes(d[o:o+4], 'big')
def main(base, kind):
    p = 'p' if kind == 'prot' else 'n'
    idx = open(f"{base}.{p}in", 'rb').read(); sq = open(f"{base}.{p}sq", 'rb').read()
    ver = rd(idx, 0); o = 8 + (4 if ver == 5 else 0)
    tl = rd(idx, o); o += 4 + tl
    if ver == 5: o += 4 + rd(idx, o)
    o += 4 + rd(idx, o)
    n = rd(idx, o); o += 16
    arr = lambda k: [rd(idx, o + 4*(k*(n+1) + i)) for i in range(n+1)]
    H, S = arr(0), arr(1)
    A = arr(2) if p == 'n' else None
    print("oids", n, "H", H[:5], "S", S[:5], "A", A[:5] if A else None)
    for i in range(n):
        if p == 'p':
            print(i, sq[S[i]:S[i+1]-1].hex())
        else:
            amb = sq[A[i]:S[i+1]]
            words = [amb[j:j+4].hex() for j in range(0, len(amb), 4)]
            print(i, sq[S[i]:A[i]].hex(), words)
main(sys.argv[1], sys.argv[2])
