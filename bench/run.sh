#!/bin/bash
# Time cblast against NCBI BLAST+ on real data (bench/prepare.sh): building
# the databases, and searches with each program.  Each command runs REPS
# times (default 3); the median wall time and the peak memory are reported,
# and whether the two wrote the same output.
#
# usage: bench/run.sh NCBI_BIN DATADIR WORKDIR [THREADS]
#   THREADS: for the threaded searches (default 8); REPS in the environment
# Run it on an otherwise idle machine.
set -u
here=$(cd "$(dirname "$0")" && pwd)
cb=$(cd "$here/.." && pwd)/cblast
ncbi=$(cd "$1" && pwd)
data=$(cd "$2" && pwd)
mkdir -p "$3"
w=$(cd "$3" && pwd)
T=${4:-8}
reps=${REPS:-3}
export LC_ALL=C
cd "$w" || exit 2
results="$w/results.md"
{
  echo "| | NCBI BLAST+ | cblast | cblast/NCBI | NCBI memory | cblast memory | same output |"
  echo "|---|---:|---:|---:|---:|---:|:---:|"
} > "$results"

median() { sort -n | awk '{a[NR] = $1} END {print a[int((NR + 1) / 2)]}'; }

# one timed run: wall seconds and peak RSS (MB) in $t_wall, $t_rss
timed() {
  /usr/bin/time -f "%e %M" -o "$w/time.tmp" "$@" > /dev/null 2> "$w/err.tmp" || {
    echo "failed: $*" >&2
    cat "$w/err.tmp" >&2
    return 1
  }
  read -r t_wall t_rss < <(tail -1 "$w/time.tmp")
  t_rss=$((t_rss / 1024))
}

# bench NAME OUTPUT_KIND NCBI_CMD... -- CBLAST_CMD...
#   OUTPUT_KIND: "file" (the commands write \$OUT) or "db" (they build \$OUT.*)
bench() {
  local name=$1 kind=$2; shift 2
  local ncmd=() ccmd=() side=n
  for a in "$@"; do
    if [ "$a" = -- ]; then side=c; continue; fi
    if [ $side = n ]; then ncmd+=("$a"); else ccmd+=("$a"); fi
  done
  local nw=() cw=() nr=0 cr=0 i
  local f=$w/$(echo "$name" | tr -c 'A-Za-z0-9\n' '_')
  for ((i = 0; i < reps; i++)); do
    for who in n c; do
      local out="$f.$who" cmd
      rm -rf "$out" "$out".*
      if [ $who = n ]; then cmd=("${ncmd[@]}"); else cmd=("${ccmd[@]}"); fi
      timed "${cmd[@]//\$OUT/$out}" || return 1
      if [ $who = n ]; then nw+=("$t_wall"); [ $t_rss -gt $nr ] && nr=$t_rss
      else cw+=("$t_wall"); [ $t_rss -gt $cr ] && cr=$t_rss; fi
    done
  done
  local nm cm same
  nm=$(printf '%s\n' "${nw[@]}" | median)
  cm=$(printf '%s\n' "${cw[@]}" | median)
  if [ $kind = file ]; then
    cmp -s "$f.n" "$f.c" && same=yes || same=NO
  else # the same sequences, deflines and taxids
    if [ "$("$ncbi/blastdbcmd" -db "$f.n" -entry all -outfmt '%o %a %T %l' | md5sum)" = \
         "$("$ncbi/blastdbcmd" -db "$f.c" -entry all -outfmt '%o %a %T %l' | md5sum)" ]
    then same=yes; else same=NO; fi
  fi
  printf '| %s | %.1f s | %.1f s | %.2f | %d MB | %d MB | %s |\n' "$name" "$nm" "$cm" \
    "$(echo "$cm $nm" | awk '{print ($2 > 0) ? $1 / $2 : 0}')" "$nr" "$cr" "$same" | tee -a "$results"
}

sp=$data/sprot.fa
gen=$data/genomes.fa
db() { # NAME ARGS...: makeblastdb, NCBI and cblast
  local n=$1; shift
  bench "$n" db "$ncbi/makeblastdb" "$@" -out '$OUT' -- "$cb" makeblastdb "$@" -out '$OUT'
}
db "makeblastdb Swiss-Prot" -in "$sp" -dbtype prot -title sprot
db "makeblastdb Swiss-Prot -parse_seqids" -in "$sp" -dbtype prot -title sprot -parse_seqids
db "makeblastdb Swiss-Prot -parse_seqids -taxid_map" -in "$sp" -dbtype prot -title sprot \
   -parse_seqids -taxid_map "$data/sprot_map.txt"
db "makeblastdb Swiss-Prot -parse_seqids v4" -in "$sp" -dbtype prot -title sprot -parse_seqids \
   -blastdb_version 4
db "makeblastdb 12 bacterial genomes -parse_seqids" -in "$gen" -dbtype nucl -title genomes \
   -parse_seqids
db "makeblastdb human chr21+22" -in "$data/human_chr.fa" -dbtype nucl -title human

# the searches use NCBI-built databases (version 5), the same for both
"$ncbi/makeblastdb" -in "$sp" -dbtype prot -parse_seqids -taxid_map "$data/sprot_map.txt" \
  -out "$w/sprot" -title sprot > /dev/null || exit 2
"$ncbi/makeblastdb" -in "$gen" -dbtype nucl -parse_seqids -out "$w/genomes" -title genomes \
  > /dev/null || exit 2
"$ncbi/makeblastdb" -in "$data/human_chr.fa" -dbtype nucl -out "$w/human" -title human \
  > /dev/null || exit 2
F="6 std staxid"
s() { # NAME PROGRAM ARGS...
  local n=$1 p=$2; shift 2
  bench "$n" file "$ncbi/$p" "$@" -outfmt "$F" -out '$OUT' -- "$cb" "$p" "$@" -outfmt "$F" -out '$OUT'
}
head -2 "$data/q_prot.fa" > "$w/one.fa"
s "start-up: blastp 1 protein vs itself" blastp -query "$w/one.fa" -subject "$w/one.fa"
s "blastp 200 proteins vs Swiss-Prot, 1 thread" blastp -query "$data/q_prot.fa" -db "$w/sprot" \
  -evalue 1e-5
s "blastp 200 proteins vs Swiss-Prot, $T threads" blastp -query "$data/q_prot.fa" -db "$w/sprot" \
  -evalue 1e-5 -num_threads "$T"
s "blastp, -taxids 562 (E. coli)" blastp -query "$data/q_prot.fa" -db "$w/sprot" -evalue 1e-5 \
  -num_threads "$T" -taxids 562 -no_taxid_expansion
s "blastx 100 x 1.5 kb E. coli vs Swiss-Prot, $T threads" blastx -query "$data/q_ecoli_bx.fa" \
  -db "$w/sprot" -evalue 1e-5 -num_threads "$T"
s "tblastn 1000 proteins vs 12 genomes, $T threads" tblastn -query "$data/q_tbn.fa" \
  -db "$w/genomes" -evalue 1e-5 -num_threads "$T"
s "megablast 12 genomes vs 12 genomes, $T threads" blastn -query "$gen" -db "$w/genomes" \
  -num_threads "$T"
s "dc-megablast E. coli genome vs 12 genomes, $T threads" blastn -task dc-megablast \
  -query "$data/q_ecoli_whole.fa" -db "$w/genomes" -num_threads "$T"
s "blastn 3000 x 1 kb E. coli vs 12 genomes, $T threads" blastn -task blastn \
  -query "$data/q_ecoli_bn.fa" -db "$w/genomes" -evalue 1e-5 -num_threads "$T"
s "tblastx 60 x 2 kb E. coli vs 12 genomes, $T threads" tblastx -query "$data/q_ecoli_tbx.fa" \
  -db "$w/genomes" -evalue 1e-5 -num_threads "$T"
s "megablast 12 human mRNAs vs human chr21+22, $T threads" blastn \
  -query "$data/q_human_mrna.fa" -db "$w/human" -num_threads "$T"
s "dc-megablast 8 mouse mRNAs vs human chr21+22, $T threads" blastn -task dc-megablast \
  -query "$data/q_mouse_mrna.fa" -db "$w/human" -evalue 1e-5 -num_threads "$T"

echo
echo "results: $results"
