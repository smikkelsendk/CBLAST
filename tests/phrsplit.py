#!/usr/bin/env python3
"""Print each OID's header bytes (hex) of a v4 database, for diffing."""
import sys
def rd(d, o): return int.from_bytes(d[o:o+4], 'big')
base, p = sys.argv[1], sys.argv[2]
idx = open(f"{base}.{p}in", 'rb').read(); h = open(f"{base}.{p}hr", 'rb').read()
o = 8; o += 4 + rd(idx, o); o += 4 + rd(idx, o); n = rd(idx, o); o += 16
H = [rd(idx, o + 4*i) for i in range(n+1)]
for i in range(n):
    print(i, h[H[i]:H[i+1]].hex())
