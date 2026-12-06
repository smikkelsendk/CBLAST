#!/usr/bin/env python3
"""Generate test FASTA files with awkward cases for database comparisons."""
import random, sys

def wrap(s, w=60):
    return "\n".join(s[i:i+w] for i in range(0, len(s), w)) or ""

def main(outdir, seed=7):
    rnd = random.Random(seed)
    iupac = "RYKMSWBDHVN"
    # nucleotide with ambiguities, runs of N (short and > 16 and > 4095), gaps, lowercase
    recs = []
    for i in range(60):
        L = rnd.choice([1, 2, 3, 4, 5, 7, 8, 15, 16, 17, 100, 1000, 5000])
        s = [rnd.choice("ACGT") for _ in range(L)]
        for _ in range(rnd.randint(0, 6)):
            if L > 2:
                p = rnd.randrange(L)
                run = rnd.choice([1, 2, 5, 16, 17, 40])
                ch = rnd.choice(iupac)
                for j in range(p, min(L, p + run)):
                    s[j] = ch
        if i % 7 == 0 and L > 10:
            s[3] = '-'
        seq = "".join(s)
        if i % 5 == 0:
            seq = seq.lower()
        recs.append((f"nuc{i} test sequence {i}", seq))
    recs.append(("bigN long run of N", "ACGT" + "N" * 5000 + "ACGT"))
    with open(f"{outdir}/nucl.fa", "w") as f:
        for d, s in recs:
            f.write(f">{d}\n{wrap(s)}\n")

    aa = "ACDEFGHIKLMNPQRSTVWY"
    with open(f"{outdir}/prot.fa", "w") as f:
        for i in range(80):
            L = rnd.choice([1, 2, 10, 50, 300, 1200])
            s = "".join(rnd.choice(aa + "XBZUOJ*") if rnd.random() < 0.02 else rnd.choice(aa) for _ in range(L))
            title = f"prot{i} protein number {i}"
            if i == 3:
                title = "longtitle " + "x" * 300
            f.write(f">{title}\n{wrap(s)}\n")

    ids = [
        "lcl|myid desc", "lcl|123 numeric local", "123456 bare number",
        "0123 leading zero", "gb|AAA12345.1| genbank", "gb|AAA12346| noversion",
        "emb|CAA12345.2|NAME1 embl", "dbj|BAA00001.1| ddbj", "ref|NP_000001.1| refseq",
        "ref|XP_000002.3|NAME refseq named", "gi|555|ref|XP_1.2| gi plus ref",
        "gi|777 gi only", "pdb|1ABC|A pdb chain", "pdb|2XYZ|AB two-char chain",
        "sp|P12345.2|ABC_HUMAN swissprot", "tr|Q9XYZ1|Q9XYZ1_MOUSE trembl",
        "pir||S12345 pir name only", "prf||1234567A prf", "tpg|DAA00001.1| tpg",
        "gnl|mydb|abc123 general", "gnl|mydb|42 general numeric",
        "AB123456.1 plain accession", "contig_1 plain word", "weird|thing unknown prefix",
        "gb|AAA99999.1|NAME|gi|99 trailing gi",
        "nodesc", "sp|P99999.1|X_HUMAN\x01sp|P88888.1|Y_HUMAN second\x01ref|NP_5.1| third",
    ]
    with open(f"{outdir}/ids_prot.fa", "w") as f:
        for i, d in enumerate(ids):
            s = "".join(rnd.choice(aa) for _ in range(30 + i))
            f.write(f">{d}\n{s}\n")
    with open(f"{outdir}/ids_nucl.fa", "w") as f:
        for i, d in enumerate(ids):
            s = "".join(rnd.choice("ACGT") for _ in range(30 + i))
            f.write(f">{d}\n{s}\n")

if __name__ == "__main__":
    main(sys.argv[1])
