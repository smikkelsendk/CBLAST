#!/bin/bash
# Fetch the benchmark data (public, about 440 MB unpacked) and derive the
# query sets from it.  Files already present are kept.
#
# usage: bench/prepare.sh DATADIR
#
#   sprot.fa       UniProtKB/Swiss-Prot (UniProt, current release)
#   sprot_map.txt  its taxid map (accession -> OX=)
#   genomes.fa     12 complete bacterial chromosomes (NCBI RefSeq)
#   human_chr.fa   human chromosomes 21 and 22 (UCSC hg38, soft-masked)
#   q_human_mrna.fa, q_mouse_mrna.fa
#                  mRNAs of 12 genes on chromosomes 21 and 22 (NCBI RefSeq),
#                  and of 8 of their mouse orthologues
#   q_prot.fa      200 Swiss-Prot proteins, evenly spread
#   q_tbn.fa       1000 Swiss-Prot proteins of E. coli and B. subtilis
#   q_ecoli_*.fa   the E. coli K-12 chromosome (whole), and windows of it:
#                  100 x 1.5 kb (blastx), 3000 x 1 kb (blastn), 60 x 2 kb
#                  (tblastx)
set -eu
d=${1:?usage: bench/prepare.sh DATADIR}
mkdir -p "$d"
cd "$d"

if [ ! -s sprot.fa ]; then
  curl -fsSL -o sprot.fa.gz \
    https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
  gzip -d sprot.fa.gz
fi

# E. coli K-12, Salmonella LT2, P. aeruginosa PAO1, B. subtilis 168,
# S. aureus NCTC 8325, L. monocytogenes EGD-e, L. innocua, E. faecalis V583,
# M. tuberculosis H37Rv, V. cholerae (2 chromosomes), H. influenzae Rd
acc="NC_000913.3 NC_003197.2 NC_002516.2 NC_000964.3 NC_007795.1 NC_003210.1
     NC_003212.1 NC_004668.1 NC_000962.3 NC_002505.1 NC_002506.1 NC_000907.1"
if [ ! -s genomes.fa ]; then
  for a in $acc; do
    [ -s "$a.fa" ] || curl -fsSL -o "$a.fa" \
      "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$a&rettype=fasta&retmode=text"
    sleep 0.4 # NCBI E-utilities: at most 3 requests a second without a key
  done
  for a in $acc; do cat "$a.fa"; done > genomes.fa.tmp && mv genomes.fa.tmp genomes.fa
fi

if [ ! -s human_chr.fa ]; then
  for c in chr21 chr22; do
    [ -s $c.fa ] || curl -fsSL "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/$c.fa.gz" |
      gzip -d > $c.fa
  done
  cat chr21.fa chr22.fa > human_chr.fa
fi
efetch() { # OUT ACCESSIONS: RefSeq records as FASTA, the latest versions
  [ -s "$1" ] || curl -fsSL -o "$1" \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$2&rettype=fasta&retmode=text"
  sleep 0.4
}
# APP SOD1 RUNX1 DYRK1A CBS COL6A1 (chr21), BCR COMT NF2 MAPK1 CHEK2 EP300 (chr22)
efetch q_human_mrna.fa NM_000484,NM_000454,NM_001754,NM_001396,NM_000071,NM_001848,NM_004327,NM_000754,NM_000268,NM_002745,NM_007194,NM_001429
# mouse App Sod1 Comt Nf2 Mapk1 Chek2 Ep300 Cbs
efetch q_mouse_mrna.fa NM_007471,NM_011434,NM_007744,NM_010898,NM_011949,NM_016681,NM_177821,NM_144855

python3 -I - <<'PY'
import re

def records(path):
    head, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if head is not None:
                yield head, "".join(seq)
            head, seq = line[1:].rstrip("\n"), []
        else:
            seq.append(line.strip())
    if head is not None:
        yield head, "".join(seq)

def write(path, recs):
    with open(path, "w") as f:
        for h, s in recs:
            f.write(">%s\n" % h)
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")

sp = list(records("sprot.fa"))
with open("sprot_map.txt", "w") as m:
    for h, _ in sp:
        ox = re.search(r" OX=(\d+)", h)
        if ox:
            m.write("%s %s\n" % (h.split("|")[1], ox.group(1)))
step = len(sp) // 200
write("q_prot.fa", [sp[i * step] for i in range(200)])
bact = [r for r in sp if "OS=Escherichia coli" in r[0] or "OS=Bacillus subtilis" in r[0]]
step = max(1, len(bact) // 1000)
write("q_tbn.fa", [bact[i * step] for i in range(1000)][:1000])

ecoli = next(s for h, s in records("genomes.fa") if h.startswith("NC_000913"))
def windows(n, size, tag):
    step = (len(ecoli) - size) // n
    return [("ecoli_%s_%d %d-%d" % (tag, i, i * step + 1, i * step + size),
             ecoli[i * step:i * step + size]) for i in range(n)]
write("q_ecoli_whole.fa", [("NC_000913.3 Escherichia coli K-12 MG1655", ecoli)])
write("q_ecoli_bx.fa", windows(100, 1500, "bx"))
write("q_ecoli_bn.fa", windows(3000, 1000, "bn"))
write("q_ecoli_tbx.fa", windows(60, 2000, "tbx"))
PY
ls -la
