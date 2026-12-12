#!/bin/bash
# Every search option of every search program, compared with NCBI BLAST+:
# each option with one or two values other than the default, in the pairwise
# report and in a tabular one (output limits and filters, scoring and gap
# costs, matrices, word sizes and thresholds, X-dropoffs, masking, genetic
# codes, strands, tasks, threads, gi/seqid/taxid lists, -subject, -out).
#
# usage: tests/compare_params.sh REF_BIN WORKDIR
# Standard output, standard error and the exit status are compared.  When
# both refuse the options (an option the program does not have, a
# combination the search engine rejects), the exit status and standard
# output are: cblast words its errors in its own style.
set -u
here=$(cd "$(dirname "$0")" && pwd)
mb=$(cd "$here/.." && pwd)/cblast
ref=$(cd "$1" && pwd)
w=$2/params
mkdir -p "$w/o"
cp "$here"/data/prot_db.fa "$here"/data/nucl_db.fa "$here"/data/prot_q.fa \
   "$here"/data/nucl_q.fa "$here"/data/cds_q.fa "$here"/data/lc_p.fa "$here"/data/lc_q.fa \
   "$here"/data/subj_p.fa "$here"/data/subj_n.fa "$here"/data/lists/mix.fa \
   "$here"/data/lists/mix_map.txt "$here"/data/lists/nmix.fa "$here"/data/lists/nmix_map.txt \
   "$here"/data/lists/q.fa "$here"/data/lists/nq.fa "$here"/data/lists/g1.txt \
   "$here"/data/lists/ng.txt "$here"/data/lists/si2.txt "$here"/data/lists/nsi.txt \
   "$here"/data/lists/tl.txt "$w"/
cd "$w" || exit 2
pass=0 fail=0 n=0
failed=()

# --- databases (NCBI-built, version 5) -----------------------------------
mk() { "$ref/makeblastdb" "$@" > /dev/null || { echo "makeblastdb failed: $*"; exit 2; }; }
mk -in prot_db.fa -dbtype prot -out pdb
mk -in nucl_db.fa -dbtype nucl -out ndb
mk -in mix.fa -dbtype prot -parse_seqids -taxid_map mix_map.txt -out mix5
mk -in nmix.fa -dbtype nucl -parse_seqids -taxid_map nmix_map.txt -out nmix5
# taxonomy4blast.sqlite3 for the taxid lists' descendants (as compare_lists.sh)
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

# --- comparison ------------------------------------------------------------
c() { # program args...: stdout (or the -out file), stderr and the exit status
  local prog=$1; shift
  n=$((n+1))
  local o=o/$n args=("$@") i
  local ra=() ca=()
  for i in "${args[@]}"; do
    case $i in
      OUTFILE) ra+=("$o.n.file"); ca+=("$o.c.file") ;;
      *) ra+=("$i"); ca+=("$i") ;;
    esac
  done
  "$ref/$prog" "${ra[@]}" > $o.n.out 2> $o.n.err; local rn=$?
  "$mb" "$prog" "${ca[@]}" > $o.c.out 2> $o.c.err; local rc=$?
  sed -i -e 's|"[^"]*/\(ncbi[a-z]*\.cpp\)"|"\1"|' $o.n.err $o.c.err
  local same=1
  if [ $rn != 0 ] && [ $rc != 0 ]; then
    cmp -s $o.n.out $o.c.out || same=0
  else
    [ $rn = $rc ] && cmp -s $o.n.out $o.c.out && cmp -s $o.n.err $o.c.err || same=0
  fi
  if [ -e $o.n.file ] || [ -e $o.c.file ]; then cmp -s $o.n.file $o.c.file || same=0; fi
  if [ $same = 1 ]; then
    pass=$((pass+1))
  else
    fail=$((fail+1))
    failed+=("$n: $prog $* (exit ncbi $rn, cblast $rc)")
  fi
}
T="6 std qcovs qcovhsp"

# the search of each program, its query with lower-case letters and its
# -subject file
declare -A base lcq subj list
base[blastn]="-query nucl_q.fa -db ndb";     lcq[blastn]=lc_q.fa;  subj[blastn]=subj_n.fa
base[blastp]="-query prot_q.fa -db pdb";     lcq[blastp]=lc_p.fa;  subj[blastp]=subj_p.fa
base[blastx]="-query cds_q.fa -db pdb";      lcq[blastx]=lc_q.fa;  subj[blastx]=subj_p.fa
base[tblastn]="-query prot_q.fa -db ndb";    lcq[tblastn]=lc_p.fa; subj[tblastn]=subj_n.fa
base[tblastx]="-query cds_q.fa -db ndb";     lcq[tblastx]=lc_q.fa; subj[tblastx]=subj_n.fa
list[blastn]="-query nq.fa -db nmix5";       list[blastp]="-query q.fa -db mix5"
list[blastx]="-query nq.fa -db mix5";        list[tblastn]="-query q.fa -db nmix5"
list[tblastx]="-query nq.fa -db nmix5"

# options for every program, in both formats
common=("" "-evalue 1e-5" "-evalue 1000" "-max_target_seqs 3" "-max_hsps 1"
        "-qcov_hsp_perc 60" "-culling_limit 1" "-best_hit_overhang 0.1"
        "-best_hit_score_edge 0.1" "-best_hit_overhang 0.25 -best_hit_score_edge 0.05"
        "-subject_besthit" "-num_threads 3" "-xdrop_ungap 5" "-xdrop_gap 5"
        "-xdrop_gap_final 10" "-window_size 0" "-soft_masking true" "-soft_masking false")
# options for the programs that score proteins
protein=("-matrix PAM30" "-matrix PAM70" "-matrix BLOSUM45" "-matrix BLOSUM80"
         "-matrix BLOSUM90" "-gapopen 9 -gapextend 2" "-gapopen 13 -gapextend 1"
         "-matrix BLOSUM45 -gapopen 15 -gapextend 2" "-threshold 8" "-threshold 16"
         "-word_size 2" "-window_size 20" "-seg yes" "-seg no" "-seg '10 1.8 2.1'"
         "-sum_stats true" "-sum_stats false")
declare -A extra
extra[blastn]="-task@blastn -task@blastn-short -task@dc-megablast -word_size@16
  -task@blastn@-word_size@7 -penalty@-2@-reward@1 -penalty@-3@-reward@2@-task@blastn
  -penalty@-1@-reward@1@-task@blastn -gapopen@4@-gapextend@4@-task@blastn
  -gapopen@2@-gapextend@2@-task@blastn -perc_identity@95 -no_greedy
  -no_greedy@-gapopen@2@-gapextend@1 -no_greedy@-task@blastn -strand@plus
  -strand@minus -ungapped -dust@no -dust@'20@64@1' -window_size@40@-task@dc-megablast
  -num_threads@3@-mt_mode@1 -num_threads@3@-mt_mode@2"
extra[blastp]="-task@blastp-fast -task@blastp-short -comp_based_stats@0 -comp_based_stats@1
  -comp_based_stats@2 -comp_based_stats@3 -ungapped -ungapped@-comp_based_stats@0 -word_size@5
  -num_threads@3@-mt_mode@1 -num_threads@3@-mt_mode@2"
extra[blastx]="-task@blastx-fast -comp_based_stats@0 -comp_based_stats@1 -comp_based_stats@3
  -ungapped -ungapped@-comp_based_stats@0 -strand@plus -strand@minus -query_gencode@2 -query_gencode@11 -word_size@5
  -num_threads@3@-mt_mode@1 -num_threads@3@-mt_mode@2"
extra[tblastn]="-task@tblastn-fast -comp_based_stats@0 -comp_based_stats@1 -comp_based_stats@3
  -ungapped -ungapped@-comp_based_stats@0 -db_gencode@2 -db_gencode@11 -word_size@5 -num_threads@3@-mt_mode@1
  -num_threads@3@-mt_mode@2"
extra[tblastx]="-strand@plus -strand@minus -query_gencode@2 -db_gencode@4
  -query_gencode@11@-db_gencode@11 -word_size@2"

for prog in blastn blastp blastx tblastn tblastx; do
  opts=("${common[@]}")
  [ $prog != blastn ] && opts+=("${protein[@]}")
  for e in ${extra[$prog]}; do opts+=("${e//@/ }"); done
  for o in "${opts[@]}"; do
    eval "set -- $o"
    c $prog ${base[$prog]} "$@" -outfmt "$T"
    c $prog ${base[$prog]} "$@"
  done
  # the pairwise report's own options
  for o in "-num_descriptions 3" "-num_alignments 2" "-num_descriptions 5 -num_alignments 1" \
           "-line_length 40" "-line_length 100"; do
    c $prog ${base[$prog]} $o
  done
  # lower-case masking, -subject and -subject_loc, -out
  q=${lcq[$prog]} s=${subj[$prog]}
  c $prog -query $q -db "${base[$prog]##*-db }" -lcase_masking -outfmt "$T"
  c $prog -query $q -db "${base[$prog]##*-db }" -lcase_masking
  qq=${base[$prog]#-query }; qq=${qq%% *}
  c $prog -query $qq -subject $s -outfmt "$T"
  c $prog -query $qq -subject $s -subject_loc 20-400 -outfmt "$T"
  c $prog -query $qq -subject $s -lcase_masking -outfmt "$T"
  c $prog ${base[$prog]} -out OUTFILE
  c $prog ${base[$prog]} -outfmt "$T" -out OUTFILE
  # gi, seqid and taxid lists
  case $prog in blastn|tblastn|tblastx) gl=ng.txt sl=nsi.txt ;; *) gl=g1.txt sl=si2.txt ;; esac
  for o in "-gilist $gl" "-negative_gilist $gl" "-seqidlist $sl" "-negative_seqidlist $sl" \
           "-taxids 9606 -no_taxid_expansion" "-negative_taxids 9606 -no_taxid_expansion" \
           "-taxidlist tl.txt -no_taxid_expansion" \
           "-negative_taxidlist tl.txt -no_taxid_expansion" "-taxids 33208"; do
    BLASTDB=sq c $prog ${list[$prog]} -evalue 1e5 $o -outfmt "$T staxid"
  done
done

echo "passed $pass, failed $fail"
for f in "${failed[@]}"; do echo "  failed $f"; done
[ $fail = 0 ]
