#!/bin/bash
# Compare cblast blastdbcmd with NCBI blastdbcmd.
#
# usage: tests/compare_dbcmd.sh REF_BIN WORKDIR
#   WORKDIR must hold the FASTA files written by gen_search_data.py and
#   gen_fasta.py (run_tests.sh creates them).
# Compares standard output and the exit status of each command.
set -u
here=$(cd "$(dirname "$0")" && pwd)
mb=$here/../cblast
ref=$(cd "$1" && pwd)
w=$2
pass=0 fail=0
failed=()
cd "$w" || exit 2

mkdb() { # name fasta type [args]: NCBI-built and cblast-built (version 5 unless given)
  local name=$1 fa=$2 type=$3; shift 3
  "$ref/makeblastdb" -in "$fa" -dbtype "$type" -out "dbc_${name}_ncbi" "$@" >/dev/null 2>&1 || echo "note: NCBI makeblastdb failed for $name $*"
  "$mb" makeblastdb -in "$fa" -dbtype "$type" -out "dbc_${name}_mb" "$@" >/dev/null 2>&1 || echo "note: cblast makeblastdb failed for $name"
}
mkdb prot  prot_db.fa prot
mkdb nucl  nucl_db.fa nucl
mkdb tax   prot_db.fa prot -taxid 9606
mkdb vols  nucl_db.fa nucl -max_file_sz 60k
mkdb idp   ids_prot.fa prot -parse_seqids -blastdb_version 4
mkdb idn4  ids_nucl.fa nucl -parse_seqids -blastdb_version 4
# NCBI makeblastdb 2.17.0 aborts on a gi-only record when writing version 5
awk '/^>/{skip = ($1 == ">gi|777")} !skip' ids_nucl.fa > dbc_ids_nucl_nogi.fa
mkdb idn5  dbc_ids_nucl_nogi.fa nucl -parse_seqids
mkdb pv4   nucl_db.fa nucl -parse_seqids -max_file_sz 60k -blastdb_version 4
mkdb pv5   nucl_db.fa nucl -parse_seqids -max_file_sz 60k
# cblast writes version 5 with the gi-only record too
"$mb" makeblastdb -in ids_prot.fa -dbtype prot -parse_seqids -out dbc_idp5_mb >/dev/null 2>&1 || echo "note: cblast makeblastdb failed for idp5"

check() { # name args...  (both programs on the same database)
  local name=$1; shift
  check2 "$name" "" "" "$@"
}
check2() { # name refdb mbdb args...: "-db X" is replaced by refdb / mbdb when given
  local name=$1 rdb=$2 mdb=$3; shift 3
  local ra=("$@") ma=("$@")
  if [ -n "$rdb" ]; then ra=(-db "$rdb" "$@"); ma=(-db "$mdb" "$@"); fi
  "$ref/blastdbcmd" "${ra[@]}" > "dbc_ref.out" 2>"dbc_ref.err"; local rs=$?
  "$mb" blastdbcmd "${ma[@]}" > "dbc_mb.out" 2>"dbc_mb.err"; local ms=$?
  if cmp -s dbc_ref.out dbc_mb.out && [ $rs = $ms ]; then
    pass=$((pass+1))
  else
    fail=$((fail+1))
    failed+=("$name [${ma[*]}] (exit $rs vs $ms)")
  fi
}

for db in dbc_prot_ncbi dbc_prot_mb dbc_nucl_ncbi dbc_nucl_mb dbc_vols_ncbi dbc_vols_mb \
          dbc_tax_ncbi dbc_tax_mb dbc_idp_ncbi dbc_idn4_ncbi dbc_idn5_ncbi dbc_idn5_mb \
          dbc_idp5_mb; do
  check info  -db $db -info
  check exact -db $db -info -exact_length
  check all   -db $db -entry all
  check fmt   -db $db -entry all -outfmt '%o|%a|%g|%i|%t|%l|%T|%X|%e|%P|%h'
  check names -db $db -entry all -outfmt '%a %L %S %B %K %C %N %%'
  check seq   -db $db -entry all -outfmt '%s' -line_length 7
  check ll    -db $db -entry all -line_length 33 -ctrl_a
done
for db in dbc_nucl_ncbi dbc_nucl_mb dbc_idn4_ncbi dbc_idn5_mb; do
  check minus  -db $db -entry all -strand minus
  check range  -db $db -entry all -range 5-70
  check rangem -db $db -entry all -range 5-70 -strand minus
  check open   -db $db -entry all -range 30-
  check over   -db $db -entry all -range 9000000-9000010
  check rseq   -db $db -entry all -outfmt '%a %s' -range 3-12 -strand minus
done
check guess -db dbc_nucl_mb -dbtype guess -info
check typed -db dbc_prot_mb -dbtype prot -entry all -outfmt '%o %l'
check multi -db "dbc_prot_ncbi dbc_tax_ncbi" -info
check multi -db "dbc_prot_mb dbc_tax_mb" -info

ids="myid lcl|myid 123 lcl|123 123456 0123 AAA12345 AAA12345.1 gb|AAA12345.1| gb|AAA12345
aaa12345.1 AAA12345.2 AAA12346 CAA12345 CAA12345.2 NAME1 emb|CAA12345.2|NAME1 BAA00001
NP_000001 NP_000001.1 ref|NP_000001.1| XP_000002.3 NAME 555 gi|555 XP_1 XP_1.2 777 gi|777
1ABC 1ABC_A pdb|1ABC|A 2XYZ_AB 2XYZ P12345 P12345.2 ABC_HUMAN sp|P12345 Q9XYZ1 Q9XYZ1_MOUSE
S12345 pir||S12345 1234567A prf||1234567A DAA00001 tpg|DAA00001.1| gnl|mydb|abc123 abc123
mydb:abc123 gnl|mydb|42 42 AB123456.1 AB123456 contig_1 weird|thing AAA99999 99 nodesc
P99999 P88888 Y_HUMAN NP_5 NP_5.1 nonexistent"
printf '%s\n' "myid 2-5" "AAA12345.1 3-" "NP_000001 1-4 minus" "nonexistent" "777" "P88888" > dbc_batch.txt
for pair in "dbc_idp_ncbi dbc_idp_ncbi" "dbc_idp_mb dbc_idp_mb" "dbc_idn4_ncbi dbc_idn4_ncbi" \
            "dbc_idn4_mb dbc_idn4_mb" "dbc_idn5_ncbi dbc_idn5_ncbi" "dbc_idn5_mb dbc_idn5_mb" \
            "dbc_idp5_mb dbc_idp5_mb"; do
  set -- $pair
  r=$1 m=$2
  for id in $ids; do
    check2 "id" $r $m -entry "$id"
    check2 "idt" $r $m -entry "$id" -target_only -outfmt '%a %g %t'
  done
  check2 list   $r $m -entry 'NP_000001,777,nonexistent,1ABC_A' -outfmt '%o %a'
  check2 batch  $r $m -entry_batch dbc_batch.txt
  check2 batcht $r $m -entry_batch dbc_batch.txt -target_only
  check2 batchd $r $m -entry_batch dbc_batch.txt -get_dups -outfmt '%o %a'
done

# ids in multi-volume databases (OIDs across volumes)
for db in dbc_pv4_ncbi dbc_pv4_mb dbc_pv5_ncbi dbc_pv5_mb; do
  check vlist -db $db -entry 'contig0,CONTIG41,lcl|contig79,contig50,nothere' -outfmt '%o %a %l'
  check vtgt  -db $db -entry 'contig63' -target_only
  printf '%s\n' contig79 contig1 "contig40 5-20 minus" > dbc_vbatch.txt
  check vbatch -db $db -entry_batch dbc_vbatch.txt -get_dups
done
for db in dbc_prot_ncbi dbc_prot_mb; do # no -parse_seqids: no ids to find
  check noids -db $db -entry 'rnd17,fam1_m0'
done

echo "blastdbcmd: passed $pass  failed $fail"
for f in "${failed[@]}"; do echo "  failed: $f"; done
[ $fail = 0 ]
