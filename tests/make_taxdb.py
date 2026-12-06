#!/usr/bin/env python3
"""Write a small NCBI taxonomy name database (taxdb.bti / taxdb.btd).

usage: make_taxdb.py DIR < names.tsv   (tests/data/taxdb.bt? come from
       tests/data/taxdb.tsv)

Each input line is "taxid<TAB>scientific<TAB>common<TAB>blast name<TAB>kingdom".
The format is the one CSeqDBTaxInfo (objtools/blast/seqdb_reader/seqdbtax.cpp)
reads: taxdb.bti holds the magic number 0x8739, the number of taxids, four
reserved words, then a (taxid, offset into taxdb.btd) pair per taxid, sorted
by taxid, all big-endian 32-bit; taxdb.btd holds the four tab-separated names
of each taxid, one record after another.
"""
import struct
import sys


def main():
    out = sys.argv[1]
    recs = []
    for line in sys.stdin:
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        taxid, names = line.split("\t", 1)
        recs.append((int(taxid), names.encode("ascii")))
    recs.sort()
    data = b""
    index = []
    for taxid, names in recs:
        index.append(struct.pack(">II", taxid, len(data)))
        data += names
    with open(out + "/taxdb.bti", "wb") as f:
        f.write(struct.pack(">II", 0x8739, len(recs)) + b"\0" * 16 + b"".join(index))
    with open(out + "/taxdb.btd", "wb") as f:
        f.write(data)


main()
