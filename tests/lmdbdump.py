#!/usr/bin/env python3
"""Dump the named databases of an LMDB file (the .pdb/.ndb and .ptf/.ntf
files of version 5 BLAST databases), like liblmdb's "mdb_dump -a": per
database its flags, then its key/value pairs in hex, in stored order.

Files with the same dump hold the same data, however their pages are laid
out.  The keys (and the duplicate values of a key) must be in LMDB's order;
the dump stops with an error otherwise.  64-bit LMDB layout, little-endian.

usage: lmdbdump.py FILE
"""
import struct
import sys

P_BRANCH, P_LEAF, P_OVERFLOW, P_META, P_LEAF2 = 0x01, 0x02, 0x04, 0x08, 0x20
F_BIGDATA, F_SUBDATA, F_DUPDATA = 0x01, 0x02, 0x04
DUPSORT, INTEGERKEY, DUPFIXED = 0x04, 0x08, 0x10
DB = struct.Struct('<IHHQQQQQ')  # pad flags depth branch leaf overflow entries root


class Lmdb:
    def __init__(self, data):
        self.d = data
        if len(data) < 2 * 4096 or struct.unpack_from('<I', data, 16)[0] != 0xBEEFC0DE:
            raise ValueError('not an LMDB file')
        self.psize = DB.unpack_from(data, 16 + 24)[0]
        metas = []
        for i in (0, 1):
            m = i * self.psize + 16
            if struct.unpack_from('<H', data, i * self.psize + 10)[0] & P_META == 0:
                raise ValueError('page %d is not a meta page' % i)
            txnid = struct.unpack_from('<Q', data, m + 24 + 2 * DB.size + 8)[0]
            metas.append((txnid, DB.unpack_from(data, m + 24 + DB.size)))
        self.main = max(metas)[1]

    def page(self, pgno):
        o = pgno * self.psize
        if o + self.psize > len(self.d):
            raise ValueError('page %d is past the end of the file' % pgno)
        return o

    def nodes(self, o):
        """(flags, key, data offset, data size) of the nodes of the page at o"""
        lower = struct.unpack_from('<H', self.d, o + 12)[0]
        for i in range((lower - 16) // 2):
            n = o + struct.unpack_from('<H', self.d, o + 16 + 2 * i)[0]
            lo, hi, fl, ks = struct.unpack_from('<HHHH', self.d, n)
            yield fl, lo | hi << 16, self.d[n + 8:n + 8 + ks], n + 8 + ks

    def walk(self, o, ksize):
        """(key, node flags, data offset, data size) of a tree's leaves, in order"""
        flags = struct.unpack_from('<H', self.d, o + 10)[0]
        if flags & P_LEAF2:
            n = (struct.unpack_from('<H', self.d, o + 12)[0] - 16) // 2
            for i in range(n):
                yield self.d[o + 16 + i * ksize:o + 16 + (i + 1) * ksize], 0, 0, 0
        elif flags & P_BRANCH:
            for fl, size, _key, _at in self.nodes(o):
                child = (size & 0xFFFFFFFF) | fl << 32
                yield from self.walk(self.page(child), ksize)
        elif flags & P_LEAF:
            for fl, size, key, at in self.nodes(o):
                yield key, fl, at, size
        else:
            raise ValueError('unexpected page flags %#x' % flags)

    def tree(self, rec):
        pad, flags, _d, _b, _l, _o, entries, root = rec
        if entries == 0:
            return
        yield from self.walk(self.page(root), pad)

    def values(self, fl, at, size, ksize):
        """the value(s) of a leaf node"""
        d = self.d
        if fl & F_DUPDATA and fl & F_SUBDATA:
            rec = DB.unpack_from(d, at)
            return [k for k, *_ in self.tree(rec)]
        if fl & F_DUPDATA:  # an inline sub-page
            sub_flags, lower = struct.unpack_from('<HH', d, at + 10)
            if sub_flags & P_LEAF2:
                ks = struct.unpack_from('<H', d, at + 8)[0]
                return [d[at + 16 + i * ks:at + 16 + (i + 1) * ks] for i in range((lower - 16) // 2)]
            return [k for _f, _s, k, _a in self.nodes(at)]
        if fl & F_BIGDATA:
            o = self.page(struct.unpack_from('<Q', d, at)[0])
            return [d[o + 16:o + 16 + size]]
        return [d[at:at + size]]

    def databases(self):
        out = {}
        for name, fl, at, size in self.tree(self.main):
            if not fl & F_SUBDATA:
                raise ValueError('main database entry %r is not a database' % name)
            out[name.decode()] = DB.unpack_from(self.d, at)
        return out


def order_key(flags, key):
    if flags & INTEGERKEY:
        return int.from_bytes(key, 'little')
    return key


def dump(path, out):
    db = Lmdb(open(path, 'rb').read())
    for name, rec in sorted(db.databases().items()):
        flags = rec[1]
        names = [n for bit, n in ((DUPSORT, 'dupsort'), (DUPFIXED, 'dupfixed'),
                                  (INTEGERKEY, 'integerkey')) if flags & bit]
        out.write('database=%s %s\n' % (name, ' '.join(names)))
        prev = None
        count = 0
        for key, fl, at, size in db.tree(rec):
            vals = db.values(fl, at, size, rec[0])
            if prev is not None and order_key(flags, key) <= order_key(flags, prev):
                raise ValueError('%s: keys out of order at %s' % (name, key.hex()))
            if vals != sorted(set(vals)) and flags & DUPSORT:
                raise ValueError('%s: values of %s out of order' % (name, key.hex()))
            for v in vals:
                out.write(' %s %s\n' % (key.hex(), v.hex()))
            count += len(vals)
            prev = key
        if count != rec[6]:
            raise ValueError('%s: %d values, the record says %d' % (name, count, rec[6]))


if __name__ == '__main__':
    try:
        dump(sys.argv[1], sys.stdout)
    except (ValueError, struct.error, OSError) as e:
        sys.exit('%s: %s' % (sys.argv[1], e))
