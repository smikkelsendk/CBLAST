#!/bin/bash
# Compare cblast with NCBI BLAST+ on database restrictions: the -gilist,
# -seqidlist, -taxids and -taxidlist options (and their -negative_ forms),
# alias files with GILIST, SEQIDLIST, TAXIDLIST, OIDLIST and
# FIRST_OID/LAST_OID, and blastdbcmd -tax_info and -taxids.
#
# usage: tests/compare_lists.sh REF_BIN WORKDIR
# The databases are built by NCBI makeblastdb (version 5, and version 4
# where given), and copies of the version 5 ones by cblast makeblastdb.
# Standard output, standard error and the exit status of each command are
# compared; NCBI's source paths in exception messages are not.
set -u
here=$(cd "$(dirname "$0")" && pwd)
mb=$(cd "$here/.." && pwd)/cblast
ref=$(cd "$1" && pwd)
w=$2/lists
mkdir -p "$w/o"
cp "$here"/data/lists/* "$here"/data/taxdb.bti "$here"/data/taxdb.btd "$w"/
cd "$w" || exit 2
pass=0 fail=0
failed=()

# --- data ---------------------------------------------------------------
# a database of 4000 sequences in 4 volumes, and lists over it
python3 -I - <<'PY'
import random
r = random.Random(11)
aa = "ACDEFGHIKLMNPQRSTVWY"
tax = [9606, 562, 10090, 3702, 7227]
base = "".join(r.choice(aa) for _ in range(400))
with open("big.fa", "w") as fa, open("big_map.txt", "w") as m, \
     open("big_gi.txt", "w") as g, open("big_si.txt", "w") as s:
    for i in range(4000):
        a = r.randrange(50)
        seq = base[a:a + 300 + r.randrange(60)]
        seq = "".join(c if r.random() > 0.15 else r.choice(aa) for c in seq)
        if i % 2 == 0:
            acc = "YP_%06d.1" % i
            fa.write(">gi|%d|ref|%s| big %d\n%s\n" % (70000 + i, acc, i, seq))
            if i % 7 == 0:
                g.write("%d\n" % (70000 + i))
        else:
            acc = "Q%05d.1" % i
            fa.write(">sp|%s|B%d_HUMAN big %d\n%s\n" % (acc, i, i, seq))
        m.write("%s %d\n" % (acc, tax[i % 5]))
        if i % 11 == 0:
            s.write(acc.split(".")[0] + "\n")
PY
# taxonomy4blast.sqlite3 (CTaxonomy4BlastSQLite reads TaxidInfo) for -taxids
mkdir -p sq
python3 -I - <<'PY'
import sqlite3
c = sqlite3.connect("sq/taxonomy4blast.sqlite3")
c.execute("CREATE TABLE TaxidInfo (taxid INTEGER PRIMARY KEY, parent INTEGER, rank TEXT)")
c.execute("CREATE INDEX TaxidInfoCompositeIdx_parent ON TaxidInfo(parent,taxid)")
rows = [(1, 0), (2, 1), (562, 2), (2222, 1), (2759, 1), (3702, 2759), (4932, 2759),
        (7227, 33208), (9606, 33208), (10090, 33208), (12345, 9606), (33208, 2759)]
c.executemany("INSERT INTO TaxidInfo VALUES (?, ?, 'x')", rows)
c.commit()
PY

mk() { "$ref/makeblastdb" "$@" > /dev/null || { echo "makeblastdb failed: $*"; exit 2; }; }
mk -in mix.fa -dbtype prot -parse_seqids -taxid_map mix_map.txt -out mix5
mk -in mix.fa -dbtype prot -parse_seqids -taxid_map mix_map.txt -out mix4 -blastdb_version 4
mk -in nmix.fa -dbtype nucl -parse_seqids -taxid_map nmix_map.txt -out nmix5
mk -in nmix.fa -dbtype nucl -parse_seqids -taxid_map nmix_map.txt -out nmix4 -blastdb_version 4
mk -in big.fa -dbtype prot -parse_seqids -taxid_map big_map.txt -out big5 -max_file_sz 400000
mk -in big.fa -dbtype prot -parse_seqids -taxid_map big_map.txt -out big4 -max_file_sz 400000 -blastdb_version 4
"$ref/blastdb_aliastool" -seqid_file_in si2.txt -seqid_file_out si2.bsl > /dev/null 2>&1
"$ref/blastdb_aliastool" -seqid_file_in nsi.txt -seqid_file_out nsi.bsl > /dev/null 2>&1
"$ref/blastdb_aliastool" -gi_file_in g1.txt -gi_file_out bin_gi.bgl > /dev/null 2>&1

# alias files: from blastdb_aliastool (with NSEQ and LENGTH) and without
# the counts (the totals are then scanned)
al() { "$ref/blastdb_aliastool" "$@" > /dev/null 2>&1 || { echo "aliastool failed: $*"; exit 2; }; }
al -db mix5 -dbtype prot -gilist g2.txt -out a_gi5 -title "gi subset"
al -db mix4 -dbtype prot -gilist g2.txt -out a_gi4 -title "gi subset"
al -db mix5 -dbtype prot -seqidlist si2.txt -out a_si5 -title "si subset"
al -db mix4 -dbtype prot -seqidlist si2.txt -out a_si4 -title "si subset"
al -db mix5 -dbtype prot -taxidlist tl.txt -out a_tx5 -title "tax subset"
al -db big5 -dbtype prot -gilist big_gi.txt -out a_bgi5 -title "big gi"
al -db nmix5 -dbtype nucl -gilist ng.txt -out a_ngi5 -title "n gi"
al -db nmix4 -dbtype nucl -seqidlist nsi.txt -out a_nsi4 -title "n si"
for f in a_gi5 a_gi4 a_si5 a_si4 a_tx5 a_bgi5; do grep -v "^NSEQ\|^LENGTH" $f.pal > n$f.pal; done
for f in a_ngi5 a_nsi4; do grep -v "^NSEQ\|^LENGTH" $f.nal > n$f.nal; done
printf 'TITLE n tax\nDBLIST nmix5\nTAXIDLIST tl.txt\n' > na_ntx5.nal
python3 -I - <<'PY'
import struct
n = 48
bits = bytearray((n + 31) // 32 * 4)
for o in (0, 2, 3, 10, 40, 47):
    bits[o >> 3] |= 0x80 >> (o & 7)
open("mix.msk", "wb").write(struct.pack(">I", n - 1) + bits)
PY
printf 'TITLE oid subset\nDBLIST mix5\nOIDLIST mix.msk\n' > a_oid5.pal
printf 'TITLE oid subset\nDBLIST mix4\nOIDLIST mix.msk\nNSEQ 6\nLENGTH 2000\n' > a_oid4.pal
printf 'TITLE range\nDBLIST mix5\nFIRST_OID 5\nLAST_OID 20\n' > a_rng5.pal
printf 'TITLE nested\nDBLIST na_gi5 a_rng5\n' > a_nest5.pal
printf 'TITLE nested gi over tax\nDBLIST na_tx5\nGILIST g2.txt\n' > a_nest2.pal
printf 'TITLE bad\nDBLIST mix5\nGILIST g1.txt g2.txt\n' > a_bad.pal
printf 'TITLE tx4\nDBLIST mix4\nTAXIDLIST tl.txt\n' > a_tx4.pal
printf 'TITLE rng gi\nDBLIST na_gi5\nFIRST_OID 2\nLAST_OID 30\n' > a_rgi.pal
printf 'TITLE r2\nDBLIST mix5\nFIRST_OID 3\nLAST_OID 10\n' > a_r2.pal
printf 'TITLE r3\nDBLIST mix5\nFIRST_OID 3\nLAST_OID 10\nNSEQ 7\nLENGTH 2000\n' > a_r3.pal
printf 'TITLE r4\nDBLIST na_gi5\nFIRST_OID 1\nLAST_OID 4\n' > a_r4.pal

# --- comparisons --------------------------------------------------------
n=0
c() { # program args...: compare stdout, stderr and the exit status
  local prog=$1; shift
  n=$((n+1))
  local o=o/$n
  "$ref/$prog" "$@" > $o.n.out 2> $o.n.err; local rn=$?
  "$mb" "$prog" "$@" > $o.c.out 2> $o.c.err; local rc=$?
  sed -i -e 's/(CFileException.*//' -e 's|"[^"]*/\(ncbi[a-z]*\.cpp\)"|"\1"|' $o.n.err $o.c.err
  if [ $rn = 255 ] && grep -q '^Error: NCBI C++ Exception' $o.n.err; then
    # NCBI's uncaught exceptions (a missing list file, a taxid that is not
    # a number): cblast gives a plain error and status 1 instead (README,
    # "Known differences"); the output must be the same
    if [ $rc = 1 ] && cmp -s $o.n.out $o.c.out && grep -q ": error: " $o.c.err &&
       ! grep -q 'Exception' $o.c.err; then
      pass=$((pass+1))
    else
      fail=$((fail+1))
      failed+=("$n: $prog $* (NCBI exception case)")
    fi
    return
  fi
  if [ $rn = $rc ] && cmp -s $o.n.out $o.c.out && cmp -s $o.n.err $o.c.err; then
    pass=$((pass+1))
  else
    fail=$((fail+1))
    failed+=("$n: $prog $*")
  fi
}
F="6 sseqid sallseqid staxids stitle evalue"

# the list options
for db in mix5 mix4; do
  for o in "-gilist g1.txt" "-gilist g2.txt" "-negative_gilist g1.txt" "-seqidlist si2.txt" \
           "-negative_seqidlist si2.txt" "-gilist g_none.txt" "-gilist bin_gi.bgl" \
           "-gilist hash_gi.txt" "-gilist bad_gi.txt" "-gilist empty.txt" "-seqidlist si2.bsl" \
           "-gilist missing.txt"; do
    for f in 0 "$F" 5; do c blastp -query q.fa -db $db -evalue 1e10 $o -outfmt "$f"; done
  done
done
for o in "-taxids 9606" "-taxids 9606,562 -no_taxid_expansion" \
         "-negative_taxids 9606 -no_taxid_expansion" "-taxidlist tl.txt -no_taxid_expansion" \
         "-negative_taxidlist tl.txt -no_taxid_expansion" "-taxids 1 -no_taxid_expansion" \
         "-negative_taxids 1 -no_taxid_expansion"; do
  for f in 0 "$F"; do
    c blastp -query q.fa -db mix5 -evalue 1e10 $o -outfmt "$f"
    BLASTDB=sq c blastp -query q.fa -db mix5 -evalue 1e10 $o -outfmt "$f"
  done
done
c blastp -query q.fa -db mix4 -taxids 9606 -no_taxid_expansion -evalue 1e10
for o in "-gilist big_gi.txt" "-negative_gilist big_gi.txt" "-seqidlist big_si.txt" \
         "-negative_seqidlist big_si.txt"; do
  for db in big5 big4 "big5 mix5"; do
    c blastp -query q.fa -db "$db" -evalue 1 $o -outfmt 0 -num_threads 4
  done
done
for o in "-gilist ng.txt" "-seqidlist nsi.txt" "-negative_seqidlist nsi.bsl" \
         "-taxids 9606 -no_taxid_expansion"; do
  c blastn -query nq.fa -db nmix5 -evalue 1e5 $o
  c tblastn -query q.fa -db nmix5 -evalue 1e5 $o -outfmt "$F"
done

# alias files
for d in a_gi5 a_gi4 a_si5 a_si4 a_tx5 na_gi5 na_gi4 na_si5 na_si4 na_tx5 a_oid5 a_oid4 \
         a_rng5 a_nest5 a_nest2 a_tx4 na_bgi5; do
  for f in 0 "$F" 5; do c blastp -query q.fa -evalue 1e10 -db $d -outfmt "$f"; done
  c blastdbcmd -db $d -entry all
  c blastdbcmd -db $d -info
  c blastdbcmd -db $d -info -exact_length
done
c blastp -query q.fa -db a_bad -evalue 1e10
c blastdbcmd -db a_bad -dbtype prot -info
for d in na_ngi5 na_nsi4 na_ntx5; do c blastn -query nq.fa -evalue 1e5 -db $d; done
c blastp -query q.fa -db "big5 mix5 a_nest5" -evalue 1 -outfmt 0
c blastdbcmd -db "big5 mix5 a_nest5" -info
c blastp -query q.fa -db "a_nest5 na_si5 na_tx5" -evalue 1 -outfmt 0 -seqidlist si2.txt
c blastn -query nq.fa -db "nmix5 nmix4"
c blastdbcmd -db "mix5 a_gi5" -info
for o in "-gilist g1.txt" "-seqidlist si2.txt" "-taxids 9606 -no_taxid_expansion"; do
  c blastp -query q.fa -db na_si5 -evalue 1e10 $o -outfmt "$F"
done
# an iteration range from the alias files (FIRST_OID/LAST_OID at the top)
for d in "mix5 a_rng5" "mix5 a_rgi" "mix5 a_r2" a_r2 a_rgi "mix5 a_r3" "mix5 a_r4" a_r4 \
         "big5 a_rng5" "a_rng5 a_r2"; do
  c blastdbcmd -db "$d" -entry all -outfmt %o
  c blastdbcmd -db "$d" -info
  c blastdbcmd -db "$d" -tax_info -outfmt "%T %n"
  c blastp -query q.fa -db "$d" -evalue 1e10 -outfmt 0
  c blastp -query q.fa -db "$d" -evalue 1e10 -outfmt 6 -negative_gilist g1.txt
done

# blastdbcmd -tax_info
for td in "" .; do
  for d in mix5 mix4 big5 na_tx5 na_si5 a_oid5 a_nest5 "mix5 a_rng5" nmix5 na_ntx5; do
    BLASTDB=$td c blastdbcmd -db "$d" -tax_info
    for f in "%T|%S|%L|%K|%B|%n" "x%Ty" abc "%T%" "%%T %n %f|" "%f%n%T" "%q%T%" "%%"; do
      BLASTDB=$td c blastdbcmd -db "$d" -tax_info -outfmt "$f"
    done
  done
done

# blastdbcmd -taxids, -taxidlist
for d in mix5 a_oid5 a_rng5 "mix5 a_rng5" "mix5 a_r2" "mix5 a_rgi" nmix5 big5 na_tx5 na_si5 a_nest5; do
  for o in "-taxids 9606" "-taxids 9606,562" "-taxids 1" "-taxids 3702 -target_only" \
           "-taxidlist tl.txt" "-taxids 4932" "-taxids 10090,3702 -target_only"; do
    c blastdbcmd -db "$d" $o -no_taxid_expansion -outfmt "%o %a %T"
    c blastdbcmd -db "$d" $o -no_taxid_expansion
  done
done
c blastdbcmd -db mix5 -taxids 9606 -outfmt %o

# --- cblast-built version 5 databases ----------------------------------
# Copies of mix5, nmix5 and big5 made by cblast makeblastdb -input_type
# blastdb (the deflines with their taxids are kept, the id and taxonomy
# tables rebuilt): NCBI's programs and cblast read them alike (c), and
# NCBI's programs find the same in them as in the NCBI-built originals (same)
for d in mix5 nmix5 big5; do
  t=prot extra=
  [ $d = nmix5 ] && t=nucl
  [ $d = big5 ] && extra="-max_file_sz 400000"
  "$mb" makeblastdb -in $d -input_type blastdb -dbtype $t -out c$d $extra > /dev/null ||
    { echo "cblast makeblastdb failed: $d"; exit 2; }
done
same() { # program db args...: NCBI's program on db and on its cblast-built copy
  local prog=$1 db=$2; shift 2
  n=$((n+1))
  local o=o/$n
  "$ref/$prog" -db "$db" "$@" > $o.a 2>&1
  echo "exit $?" >> $o.a
  "$ref/$prog" -db "c$db" "$@" > $o.b 2>&1
  echo "exit $?" >> $o.b
  # the name, and the creation dates (-info, the pairwise report)
  sed -i -e "s/c$db/$db/g" -e 's/^Date: [^	]*/Date: (date)/' \
      -e 's/^    Posted date: .*/    Posted date: (date)/' $o.a $o.b
  if cmp -s $o.a $o.b; then
    pass=$((pass+1))
  else
    fail=$((fail+1))
    failed+=("$n: $prog -db $db / c$db $* (NCBI on both)")
  fi
}
for o in "-taxids 9606" "-taxids 9606,562 -no_taxid_expansion" "-taxids 1" \
         "-negative_taxids 9606 -no_taxid_expansion" "-taxidlist tl.txt -no_taxid_expansion" \
         "-negative_taxidlist tl.txt -no_taxid_expansion" "-taxids 1 -no_taxid_expansion" \
         "-seqidlist si2.txt" "-negative_seqidlist si2.txt" "-seqidlist si2.bsl" \
         "-gilist g1.txt" "-negative_gilist g1.txt"; do
  for f in 0 "$F"; do
    c blastp -query q.fa -db cmix5 -evalue 1e10 $o -outfmt "$f"
    same blastp mix5 -query q.fa -evalue 1e10 $o -outfmt "$f"
  done
done
for o in "-taxids 9606 -no_taxid_expansion" "-negative_taxids 9606 -no_taxid_expansion" \
         "-seqidlist nsi.txt" "-negative_seqidlist nsi.bsl" "-gilist ng.txt"; do
  c blastn -query nq.fa -db cnmix5 -evalue 1e5 $o
  same blastn nmix5 -query nq.fa -evalue 1e5 $o
  c tblastn -query q.fa -db cnmix5 -evalue 1e5 $o -outfmt "$F"
done
for o in "-seqidlist big_si.txt" "-negative_seqidlist big_si.txt" "-taxids 9606" \
         "-negative_taxids 562 -no_taxid_expansion"; do
  c blastp -query q.fa -db cbig5 -evalue 1 $o -outfmt 0 -num_threads 4
  same blastp big5 -query q.fa -evalue 1 $o -outfmt "$F"
done
for d in mix5 nmix5 big5; do
  c blastdbcmd -db c$d -tax_info -outfmt "%T|%S|%n"
  same blastdbcmd $d -tax_info -outfmt "%T|%S|%n"
  same blastdbcmd $d -info
  same blastdbcmd $d -entry all -outfmt "%o %a %g %T %l"
  for o in "-taxids 9606" "-taxids 9606,562" "-taxids 1" "-taxidlist tl.txt" \
           "-taxids 10090,3702 -target_only"; do
    c blastdbcmd -db c$d $o -no_taxid_expansion -outfmt "%o %a %T"
    same blastdbcmd $d $o -no_taxid_expansion -outfmt "%o %a %T"
  done
  BLASTDB=. same blastdbcmd $d -taxids 9606 -outfmt "%o %a %T"
done
same blastdbcmd mix5 -entry_batch si2.txt -outfmt "%o %a"

# built by cblast from FASTA with -taxid_map, as mix5 and nmix5 are by NCBI:
# the same taxids, and taxid filtering on them alike in NCBI and cblast
"$mb" makeblastdb -in mix.fa -dbtype prot -parse_seqids -taxid_map mix_map.txt -out fmix5 \
  > /dev/null || { echo "cblast makeblastdb -taxid_map failed"; exit 2; }
"$mb" makeblastdb -in nmix.fa -dbtype nucl -parse_seqids -taxid_map nmix_map.txt -out fnmix5 \
  > /dev/null || { echo "cblast makeblastdb -taxid_map failed"; exit 2; }
for d in mix5 nmix5; do
  n=$((n+1))
  if [ "$("$ref/blastdbcmd" -db $d -entry all -outfmt "%o %a %T")" = \
       "$("$ref/blastdbcmd" -db f$d -entry all -outfmt "%o %a %T")" ]; then pass=$((pass+1))
  else fail=$((fail+1)); failed+=("$n: taxids of f$d (cblast -taxid_map) and $d (NCBI)"); fi
done
for o in "-taxids 9606" "-taxids 9606,562 -no_taxid_expansion" "-taxidlist tl.txt" \
         "-negative_taxids 9606 -no_taxid_expansion"; do
  c blastp -query q.fa -db fmix5 -evalue 1e10 $o -outfmt "$F"
  c blastn -query nq.fa -db fnmix5 -evalue 1e5 $o
  c blastdbcmd -db fmix5 ${o/negative_/} -outfmt "%o %a %T"
done
BLASTDB=sq c blastdbcmd -db mix5 -taxids 1 -outfmt "%o %T"
BLASTDB=sq c blastdbcmd -db mix5 -taxids 9606 -outfmt "%o %T"
BLASTDB=sq c blastdbcmd -db mix5 -taxids 1 -outfmt "%o %T" -target_only
for v in abc "9606," ",9606" "" " 96x6 " 99999999999 -5 +562 " 562 " - + "1 2" "12  x" \
         -2147483649 2147483647; do
  c blastdbcmd -db mix5 -taxids "$v" -no_taxid_expansion -outfmt %o
done
c blastdbcmd -db mix5 -taxids abc -outfmt %o
c blastdbcmd -db mix5 -taxidlist tl_sp.txt -no_taxid_expansion -outfmt %o
c blastdbcmd -db mix5 -taxidlist nofile.txt -no_taxid_expansion
c blastdbcmd -db mix4 -taxids 9606 -no_taxid_expansion
c blastdbcmd -db mix4 -dbtype prot -taxids 9606 -no_taxid_expansion -target_only
c blastdbcmd -db mix5 -dbtype prot -taxids 1 -no_taxid_expansion -target_only
c blastdbcmd -db a_oid5 -taxids 4932 -no_taxid_expansion -outfmt %o

# gi entries in a seqid list on a version 5 database (README, "Known
# differences"): NCBI drops them silently, and with only gis left searches
# the whole database; cblast warns, and stops when nothing is left
sed 's/^/gi|/' g2.txt > si_gi.txt
cat si_gi.txt si2.txt > si_mixed.txt
cblast_only() { # expected-exit stderr-pattern program args...
  local want=$1 pat=$2; shift 2
  n=$((n+1))
  local o=o/$n
  "$mb" "$@" > $o.c.out 2> $o.c.err; local rc=$?
  if [ $rc = "$want" ] && grep -q "$pat" $o.c.err; then
    pass=$((pass+1))
  else
    fail=$((fail+1))
    failed+=("$n: $* (cblast only: exit $rc, want $want and /$pat/)")
  fi
}
for o in -seqidlist -negative_seqidlist; do
  cblast_only 2 "none of the 3 entries" blastp -query q.fa -db mix5 -evalue 1e10 $o si_gi.txt
  cblast_only 0 "3 entries of the seqid list ignored" \
              blastp -query q.fa -db mix5 -evalue 1e10 $o si_mixed.txt -outfmt 6
  # the hits are those of the list without the gis
  n=$((n+1))
  "$mb" blastp -query q.fa -db mix5 -evalue 1e10 $o si_mixed.txt -outfmt 6 > o/$n.a 2>/dev/null
  "$mb" blastp -query q.fa -db mix5 -evalue 1e10 $o si2.txt -outfmt 6 > o/$n.b 2>/dev/null
  if cmp -s o/$n.a o/$n.b; then pass=$((pass+1)); else
    fail=$((fail+1)); failed+=("$n: $o si_mixed.txt hits differ from si2.txt"); fi
done
# version 4 looks gis up in its string index, as NCBI does
c blastp -query q.fa -db mix4 -evalue 1e10 -seqidlist si_gi.txt -outfmt 6
c blastp -query q.fa -db mix4 -evalue 1e10 -negative_seqidlist si_mixed.txt -outfmt 6

echo "passed $pass, failed $fail"
for f in "${failed[@]}"; do echo "  failed $f"; done
[ $fail = 0 ]
