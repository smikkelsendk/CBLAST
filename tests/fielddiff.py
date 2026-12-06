#!/usr/bin/env python3
"""Summarize which tabular fields differ between two outputs: fielddiff.py A B 'fields...'"""
import collections
import sys
a = open(sys.argv[1]).read().splitlines()
b = open(sys.argv[2]).read().splitlines()
h = sys.argv[3].split() if len(sys.argv) > 3 else []
c = collections.Counter()
ex = {}
for x, y in zip(a, b):
    x = x.split('\t'); y = y.split('\t')
    for i, (u, v) in enumerate(zip(x, y)):
        if u != v:
            k = h[i] if i < len(h) else str(i + 1)
            c[k] += 1
            ex.setdefault(k, (x[0], x[1], u[:70], v[:70]))
if len(a) != len(b):
    print('  line counts differ: %d vs %d' % (len(a), len(b)))
for k, v in c.most_common():
    print('  %s %d %s' % (k, v, ex[k]))
