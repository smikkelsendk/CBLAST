#!/usr/bin/env python3
"""Generate synthetic but realistic-looking data for comparing cblast
with NCBI BLAST+: protein families with substitutions and indels, coding
sequences embedded in nucleotide "contigs" on both strands, repeats, low
complexity regions and ambiguity codes.

usage: gen_search_data.py OUTDIR [SEED]
writes: prot_db.fa nucl_db.fa prot_q.fa nucl_q.fa cds_q.fa
"""
import random
import sys

AA = "ACDEFGHIKLMNPQRSTVWY"
# rough background frequencies (Robinson & Robinson)
AA_W = [78, 19, 54, 63, 39, 74, 22, 51, 57, 90, 22, 45, 52, 43, 51, 71, 58, 64, 13, 32]
CODONS = {}
GC = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
B = "TCAG"
for i, a in enumerate(GC):
    CODONS.setdefault(a, []).append(B[i // 16] + B[(i // 4) % 4] + B[i % 4])
SIMILAR = ["ILVM", "FYW", "KRH", "DENQ", "ST", "AG"]

def rand_prot(r, n):
    return "".join(r.choices(AA, AA_W, k=n))

def mutate_prot(r, s, sub, indel):
    out = []
    for c in s:
        x = r.random()
        if x < indel / 2:
            continue  # deletion
        if x < indel:
            out.append(rand_prot(r, r.randint(1, 4)))  # insertion
        if r.random() < sub:
            grp = [g for g in SIMILAR if c in g]
            if grp and r.random() < 0.6:
                c = r.choice(grp[0])
            else:
                c = r.choice(AA)
        out.append(c)
    return "".join(out)

def rand_dna(r, n, gc=0.5):
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(r.choices("ACGT", w, k=n))

def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN"))

def mutate_dna(r, s, sub, indel):
    out = []
    for c in s:
        x = r.random()
        if x < indel / 2:
            continue
        if x < indel:
            out.append(rand_dna(r, r.randint(1, 3)))
        if r.random() < sub:
            c = r.choice("ACGT")
        out.append(c)
    return "".join(out)

def back_translate(r, p):
    return "".join(r.choice(CODONS[a]) for a in p) + r.choice(CODONS["*"])

def low_complexity(r):
    k = r.random()
    if k < 0.3:
        return r.choice("ACGT") * r.randint(20, 80)
    if k < 0.7:
        u = rand_dna(r, r.randint(2, 6))
        return u * r.randint(8, 30)
    return "".join(r.choice("AT") for _ in range(r.randint(30, 100)))

def lc_prot(r):
    if r.random() < 0.5:
        return r.choice(AA) * r.randint(10, 30)
    u = rand_prot(r, r.randint(2, 4))
    return u * r.randint(5, 15)

def wrap(s, w=70):
    return "\n".join(s[i:i + w] for i in range(0, len(s), w))

def write(path, recs):
    with open(path, "w") as f:
        for d, s in recs:
            f.write(">%s\n%s\n" % (d, wrap(s)))

def main(outdir, seed=1):
    r = random.Random(seed)
    # protein families
    roots = [rand_prot(r, r.randint(80, 600)) for _ in range(60)]
    prot_db = []
    for fi, root in enumerate(roots):
        for m in range(r.randint(3, 12)):
            s = mutate_prot(r, root, r.choice([0.05, 0.2, 0.4, 0.6]), r.choice([0, 0.01, 0.03]))
            if r.random() < 0.2:
                p = r.randrange(len(s))
                s = s[:p] + lc_prot(r) + s[p:]
            if r.random() < 0.05:
                s = s[:10] + "X" * 5 + s[15:]
            prot_db.append(("fam%d_m%d protein family %d member %d" % (fi, m, fi, m), s))
    for i in range(400):
        prot_db.append(("rnd%d random protein %d" % (i, i), rand_prot(r, r.randint(30, 800))))
    r.shuffle(prot_db)
    write(outdir + "/prot_db.fa", prot_db)

    prot_q = []
    for i in range(40):
        root = r.choice(roots)
        s = mutate_prot(r, root, r.choice([0.1, 0.3, 0.5]), r.choice([0, 0.02]))
        if r.random() < 0.5:
            a = r.randrange(len(s) // 2)
            s = s[a:a + r.randint(40, 300)]
        if r.random() < 0.2:
            s = lc_prot(r) + s
        prot_q.append(("pq%d query protein %d" % (i, i), s))
    prot_q.append(("pq_rand unrelated", rand_prot(r, 200)))
    prot_q.append(("pq_short short", rand_prot(r, 8)))
    write(outdir + "/prot_q.fa", prot_q)

    # nucleotide contigs with genes on both strands, repeats, low complexity
    repeat = rand_dna(r, 300)
    nucl_db = []
    genes = []
    for ci in range(80):
        parts = []
        for _ in range(r.randint(3, 10)):
            k = r.random()
            if k < 0.35:
                p = mutate_prot(r, r.choice(roots), 0.2, 0.01)
                g = back_translate(r, p)
                genes.append(g)
                parts.append(revcomp(g) if r.random() < 0.5 else g)
            elif k < 0.5:
                parts.append(mutate_dna(r, repeat, 0.1, 0.01))
            elif k < 0.6:
                parts.append(low_complexity(r))
            elif k < 0.65:
                parts.append("N" * r.randint(1, 120))
            else:
                parts.append(rand_dna(r, r.randint(100, 3000), r.choice([0.35, 0.5, 0.65])))
        s = "".join(parts)
        if r.random() < 0.3:
            s = "".join(c if r.random() > 0.002 else r.choice("RYKMSWN") for c in s)
        nucl_db.append(("contig%d synthetic contig %d" % (ci, ci), s))
    write(outdir + "/nucl_db.fa", nucl_db)

    nucl_q = []
    for i in range(40):
        src = r.choice(nucl_db)[1]
        a = r.randrange(max(1, len(src) - 500))
        s = src[a:a + r.randint(60, 2500)]
        s = mutate_dna(r, s, r.choice([0.0, 0.02, 0.08, 0.2]), r.choice([0, 0.005, 0.02]))
        if r.random() < 0.5:
            s = revcomp(s)
        if r.random() < 0.2:
            s = low_complexity(r) + s
        if r.random() < 0.1:
            s = s[:20] + "NNNNNNNNNN" + s[30:]
        nucl_q.append(("nq%d nucleotide query %d" % (i, i), s.replace("-", "")))
    nucl_q.append(("nq_rand unrelated", rand_dna(r, 500)))
    nucl_q.append(("nq_lc low complexity", low_complexity(r) * 3))
    write(outdir + "/nucl_q.fa", nucl_q)

    cds_q = []
    for i in range(25):
        g = mutate_dna(r, r.choice(genes), r.choice([0.05, 0.15, 0.3]), 0.0)
        if r.random() < 0.5:
            g = revcomp(g)
        cds_q.append(("cq%d coding query %d" % (i, i), rand_dna(r, r.randint(0, 50)) + g))
    for i in range(5):
        root = r.choice(roots)
        cds_q.append(("cqr%d coding query from protein root" % i,
                      back_translate(r, mutate_prot(r, root, 0.3, 0.01))))
    write(outdir + "/cds_q.fa", cds_q)

if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1)
