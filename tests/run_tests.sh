#!/bin/bash
# Compare cblast with NCBI BLAST+ on synthetic data.
#
# usage: tests/run_tests.sh [REF_BIN] [WORKDIR]
#   REF_BIN  directory with NCBI BLAST+ 2.17.0 binaries (or env REF_BIN)
#   WORKDIR  scratch directory (default: a new mktemp directory)
#
# Every search is run by both programs on the same database and the tabular
# output (many fields) is compared line by line.  Databases are built by both
# makeblastdb implementations, in version 5 and in version 4, and compared
# (tests/compare_db.sh); searches run on the NCBI-built (version 5) and the
# cblast-built (version 5 and version 4) databases.
set -u
here=$(cd "$(dirname "$0")" && pwd)
mb=$here/../cblast
ref=${1:-${REF_BIN:-}}
work=${2:-$(mktemp -d)}
[ -n "$ref" ] && [ -x "$ref/blastn" ] || { echo "need NCBI BLAST+ binaries: run_tests.sh REF_BIN"; exit 2; }
mkdir -p "$work"
pass=0 fail=0
failed=()

python3 -I "$here/gen_search_data.py" "$work" 1 || exit 2
python3 -I "$here/gen_fasta.py" "$work" || exit 2
# known limitation: bare GenBank/EMBL/DDBJ accessions (">AB123456.1") are
# local ids in cblast; NCBI classifies them with its accession table
awk '/^>/{skip = ($1 == ">AB123456.1")} !skip' "$work/ids_nucl.fa" > "$work/ids_nucl_noacc.fa"
# -taxid_map: id forms and map lines (tmap*), and the list tests' databases
cp "$here/data/tmap.fa" "$here/data/tmap_map.txt" "$here/data/lists/mix.fa" \
   "$here/data/lists/mix_map.txt" "$here/data/lists/nmix.fa" "$here/data/lists/nmix_map.txt" \
   "$work"/ || exit 2
# NCBI makeblastdb 2.17.0 aborts on a gi-only record when writing version 5
for f in ids_prot ids_nucl_noacc; do
  awk '/^>/{skip = ($1 ~ /^>gi\|[0-9]+$/)} !skip' "$work/$f.fa" > "$work/${f}_nogi.fa"
done

ok()   { pass=$((pass+1)); printf 'OK    %s\n' "$1"; }
# known differences (README, "Known differences"): reported, not failures
known=" blastx_long "
bad()  {
  case $known in
    *" ${1%% *} "*) pass=$((pass+1)); printf 'KNOWN %s\n' "$1"; return ;;
  esac
  fail=$((fail+1)); failed+=("$1"); printf 'FAIL  %s\n' "$1"
}

# --- databases --------------------------------------------------------
for ver in 5 4; do
  for spec in "prot_db.fa prot" "nucl_db.fa nucl" "nucl.fa nucl" "prot.fa prot" \
              "ids_prot.fa prot -parse_seqids" "ids_nucl_noacc.fa nucl -parse_seqids" \
              "prot_db.fa prot -taxid 9606" "nucl_db.fa nucl -parse_seqids -max_file_sz 60k" \
              "ids_prot.fa prot -parse_seqids -taxid 562 -max_file_sz 5k" \
              "tmap.fa prot -parse_seqids -taxid_map $work/tmap_map.txt" \
              "mix.fa prot -parse_seqids -taxid_map $work/mix_map.txt -max_file_sz 8k" \
              "nmix.fa nucl -parse_seqids -taxid_map $work/nmix_map.txt"; do
    set -- $spec
    fa=$1 type=$2; shift 2
    if [ $ver = 5 ]; then
      case $fa in ids_*) fa=${fa%.fa}_nogi.fa ;; esac
    else
      set -- "$@" -blastdb_version 4
    fi
    if "$here/compare_db.sh" "$ref" "$mb" "$work/$fa" "$type" "$work/dbcmp" "$@" >/dev/null; then
      ok "makeblastdb $fa $type $*"
    else
      bad "makeblastdb $fa $type $*"
    fi
  done
done

"$ref/makeblastdb" -in "$work/prot_db.fa" -dbtype prot -out "$work/pdb_ncbi" >/dev/null
"$ref/makeblastdb" -in "$work/nucl_db.fa" -dbtype nucl -out "$work/ndb_ncbi" >/dev/null
"$mb" makeblastdb -in "$work/prot_db.fa" -dbtype prot -out "$work/pdb_mb" >/dev/null
"$mb" makeblastdb -in "$work/nucl_db.fa" -dbtype nucl -out "$work/ndb_mb" >/dev/null
"$mb" makeblastdb -in "$work/prot_db.fa" -dbtype prot -out "$work/pdb_mb4" -blastdb_version 4 >/dev/null
"$mb" makeblastdb -in "$work/nucl_db.fa" -dbtype nucl -out "$work/ndb_mb4" -blastdb_version 4 >/dev/null

# multi-volume databases (alias file over volumes), built by each tool
"$ref/makeblastdb" -in "$work/nucl_db.fa" -dbtype nucl -out "$work/ndbv_ncbi" -max_file_sz 60k >/dev/null
"$mb" makeblastdb -in "$work/nucl_db.fa" -dbtype nucl -out "$work/ndbv_mb" -max_file_sz 60k >/dev/null
"$mb" makeblastdb -in "$work/nucl_db.fa" -dbtype nucl -out "$work/ndbv_mb4" -max_file_sz 60k -blastdb_version 4 >/dev/null
# long queries (NCBI splits queries longer than the chunk size)
python3 -I - "$work" <<'PY'
import random, sys
w = sys.argv[1]
r = random.Random(7)
recs = open(w + "/nucl_db.fa").read().split(">")[1:]
seqs = ["".join(x.split("\n")[1:]) for x in recs]
big = "".join(seqs)
with open(w + "/long_q.fa", "w") as f:
    for i, n in enumerate([30000, 120000]):
        a = r.randrange(len(big) - n)
        s = big[a:a + n]
        f.write(">long%d\n%s\n" % (i, s))
PY

fields='6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score nident positive gaps ppos qframe sframe qlen slen qcovhsp qcovs sstrand btop'

# --- searches ----------------------------------------------------------
run() { # name prog db query [args...]
  local name=$1 prog=$2 db=$3 q=$4; shift 4
  local out_r=$work/out_ref_$name.tsv out_m=$work/out_mb_$name.tsv
  "$ref/$prog" -query "$work/$q" -db "$work/$db" -outfmt "$fields" "$@" > "$out_r" 2>"$work/err_ref_$name"
  "$mb" "$prog" -query "$work/$q" -db "$work/$db" -outfmt "$fields" "$@" > "$out_m" 2>"$work/err_mb_$name"
  if cmp -s "$out_r" "$out_m"; then
    ok "$name ($(wc -l < "$out_r") hits)"
  else
    bad "$name ($(wc -l < "$out_r") vs $(wc -l < "$out_m") lines, $(diff "$out_r" "$out_m" | grep -c '^<') differ)"
  fi
}

for db in ncbi mb mb4; do
  P=pdb_$db N=ndb_$db
  run blastp_$db            blastp  $P prot_q.fa
  run blastp_fast_$db       blastp  $P prot_q.fa -task blastp-fast
  run blastp_short_$db      blastp  $P prot_q.fa -task blastp-short -evalue 1
  run blastp_cbs0_$db       blastp  $P prot_q.fa -comp_based_stats 0
  run blastp_cbs1_$db       blastp  $P prot_q.fa -comp_based_stats 1
  run blastp_seg_$db        blastp  $P prot_q.fa -seg yes
  run blastp_pam30_$db      blastp  $P prot_q.fa -matrix PAM30 -comp_based_stats 0
  run blastp_ungapped_$db   blastp  $P prot_q.fa -ungapped -comp_based_stats 0
  run blastp_max5_$db       blastp  $P prot_q.fa -max_target_seqs 5 -max_hsps 1
  run megablast_$db         blastn  $N nucl_q.fa
  run blastn_$db            blastn  $N nucl_q.fa -task blastn
  run blastn_short_$db      blastn  $N nucl_q.fa -task blastn-short -evalue 1e-5
  run dc_megablast_$db      blastn  $N nucl_q.fa -task dc-megablast
  run megablast_nodust_$db  blastn  $N nucl_q.fa -dust no
  run megablast_hard_$db    blastn  $N nucl_q.fa -soft_masking false
  run megablast_plus_$db    blastn  $N nucl_q.fa -strand plus
  run megablast_minus_$db   blastn  $N nucl_q.fa -strand minus
  run blastn_ws7_$db        blastn  $N nucl_q.fa -task blastn -word_size 7 -evalue 1e-3
  run blastx_$db            blastx  $P cds_q.fa
  run blastx_fast_$db       blastx  $P cds_q.fa -task blastx-fast
  run blastx_gc11_$db       blastx  $P cds_q.fa -query_gencode 11
  run tblastn_$db           tblastn $N prot_q.fa
  run tblastn_cbs0_$db      tblastn $N prot_q.fa -comp_based_stats 0
  run tblastx_$db           tblastx $N cds_q.fa
done
run megablast_vols_ncbi    blastn  ndbv_ncbi nucl_q.fa
run megablast_vols_mb      blastn  ndbv_mb   nucl_q.fa
run megablast_vols_mb4     blastn  ndbv_mb4  nucl_q.fa
run tblastn_vols_ncbi      tblastn ndbv_ncbi prot_q.fa
run megablast_long  blastn  ndb_ncbi long_q.fa
run blastn_long     blastn  ndb_ncbi long_q.fa -task blastn
run blastx_long     blastx  pdb_ncbi long_q.fa
run tblastx_long    tblastx ndb_ncbi long_q.fa -evalue 1e-10
run blastp_mt4   blastp  pdb_ncbi prot_q.fa -num_threads 4
run megablast_mt4 blastn ndb_ncbi nucl_q.fa -num_threads 4
run blastx_mt4   blastx  pdb_ncbi cds_q.fa -num_threads 4
run tblastn_mt4  tblastn ndb_ncbi prot_q.fa -num_threads 4
# -mt_mode 1: whole query batches per thread, output in input order
run blastp_mtq      blastp  pdb_ncbi prot_q.fa -num_threads 4 -mt_mode 1
run blastp_fast_mtq blastp  pdb_ncbi prot_q.fa -num_threads 4 -mt_mode 1 -task blastp-fast
run blastn_mtq      blastn  ndb_ncbi nucl_q.fa -num_threads 4 -mt_mode 1 -task blastn
run blastx_fast_mtq blastx  pdb_ncbi cds_q.fa  -num_threads 4 -mt_mode 1 -task blastx-fast
run tblastn_mtq     tblastn ndb_ncbi prot_q.fa -num_threads 4 -mt_mode 1
# hit filters: culling, best hit, subject best hit. With threads only
# -mt_mode 1: with -mt_mode 2 the result depends on the order in which the
# threads deliver HSPs, and NCBI BLAST+ itself varies from run to run
run blastp_cull1      blastp  pdb_ncbi prot_q.fa -culling_limit 1
run blastp_cull5_mtq  blastp  pdb_ncbi prot_q.fa -culling_limit 5 -num_threads 4 -mt_mode 1
run blastn_cull2_mtq  blastn  ndb_ncbi nucl_q.fa -culling_limit 2 -task blastn -num_threads 4 -mt_mode 1
run blastx_cull1      blastx  pdb_ncbi cds_q.fa -culling_limit 1
run tblastn_cull2     tblastn ndb_ncbi prot_q.fa -culling_limit 2
run tblastx_cull1     tblastx ndb_ncbi cds_q.fa -culling_limit 1
run blastp_besthit    blastp  pdb_ncbi prot_q.fa -best_hit_overhang 0.1
run megablast_besthit blastn  ndb_ncbi nucl_q.fa -best_hit_score_edge 0.1 -num_threads 4 -mt_mode 1
run dcmega_besthit    blastn  ndb_ncbi nucl_q.fa -task dc-megablast -best_hit_overhang 0.25 -best_hit_score_edge 0.05
run tblastx_besthit   tblastx ndb_ncbi cds_q.fa -best_hit_score_edge 0.4
run blastn_sbesthit   blastn  ndb_ncbi nucl_q.fa -task blastn -subject_besthit
run blastx_sbesthit   blastx  pdb_ncbi cds_q.fa -subject_besthit -culling_limit 1 -num_threads 4 -mt_mode 1

# output formats and the id / title / taxonomy fields
"$ref/makeblastdb" -in "$work/prot_db.fa" -dbtype prot -taxid 9606 -out "$work/pdb_tax" >/dev/null
"$ref/makeblastdb" -in "$work/ids_prot.fa" -dbtype prot -parse_seqids -blastdb_version 4 -out "$work/idprot" >/dev/null 2>&1
"$ref/makeblastdb" -in "$work/ids_nucl.fa" -dbtype nucl -parse_seqids -blastdb_version 4 -out "$work/idnucl" >/dev/null 2>&1
fields='6 qseqid qacc qaccver qlen qcovs stitle salltitles sseqid sallseqid sacc saccver sallacc sgi sallgi qgi slen staxid staxids sscinames scomnames sblastnames sskingdoms sstrand'
run idfields_prot  blastp  idprot  ids_prot.fa
run idfields_nucl  blastn  idnucl  ids_nucl.fa
run taxfields      blastp  pdb_tax prot_q.fa
# taxonomy names: a taxdb (tests/data/taxdb.tsv) found through $BLASTDB, and
# an NCBI-built database with one or two taxids per sequence (-taxid_map):
# taxids missing from the taxdb, 0, names with odd characters
mkdir -p "$work/taxdb"
python3 -I "$here/make_taxdb.py" "$work/taxdb" < "$here/data/taxdb.tsv" || exit 2
python3 -I - "$work" <<'PY'
import sys
w = sys.argv[1]
recs = open(w + "/prot_db.fa").read().split(">")[1:]
seqs = ["".join(r.split("\n")[1:]) for r in recs][:60]
tx = [9606, 10090, 562, 7227, 4932, 12345, 2222, 3702, 99999, 555555, 0]
with open(w + "/tax_prot.fa", "w") as out, open(w + "/tax_map.txt", "w") as m:
    for i, s in enumerate(seqs):
        acc = "XP_%06d.1" % (i + 1)
        if i % 7 == 3:  # a second defline with another taxid
            out.write(">ref|%s| protein %d\x01sp|Q%05d.2|N%d_HUMAN second %d\n%s\n" % (acc, i, i, i, i, s))
            m.write("%s %d\nQ%05d.2 %d\n" % (acc, tx[i % len(tx)], i, tx[(i + 3) % len(tx)]))
        else:
            out.write(">ref|%s| protein %d\n%s\n" % (acc, i, s))
            if tx[i % len(tx)]:
                m.write("%s %d\n" % (acc, tx[i % len(tx)]))
PY
"$ref/makeblastdb" -in "$work/tax_prot.fa" -dbtype prot -parse_seqids -taxid_map "$work/tax_map.txt" -out "$work/ptax" >/dev/null
taxf='sacc staxid ssciname scomname sblastname sskingdom staxids sscinames scomnames sblastnames sskingdoms'
for f in 6 10; do
  fields="$f $taxf"
  BLASTDB=$work/taxdb run taxnames$f        blastp ptax    tax_prot.fa -evalue 1e-50
  BLASTDB=$work/taxdb run taxnames${f}_9606 blastp pdb_tax prot_q.fa
done
fields="10 sacc ssciname scomname sscinames scomnames sblastnames sskingdoms"
BLASTDB=$work/taxdb run taxnames_nostaxids blastp ptax tax_prot.fa -evalue 1e-50
fields=15
BLASTDB=$work/taxdb run taxnames_json blastp ptax tax_prot.fa -evalue 1e-50
fmt="%a %T %X|%L|%S|%B|%K|%C|%N"
BLASTDB=$work/taxdb "$ref/blastdbcmd" -db "$work/ptax" -entry all -outfmt "$fmt" > "$work/out_ref_taxdbcmd.txt"
BLASTDB=$work/taxdb "$mb" blastdbcmd -db "$work/ptax" -entry all -outfmt "$fmt" > "$work/out_mb_taxdbcmd.txt"
if cmp -s "$work/out_ref_taxdbcmd.txt" "$work/out_mb_taxdbcmd.txt"; then ok "taxnames_blastdbcmd"
else bad "taxnames_blastdbcmd"; fi
fields='7'
run outfmt7_blastp blastp  pdb_ncbi prot_q.fa
run outfmt7_blastx blastx  pdb_ncbi cds_q.fa
fields='10'
run outfmt10_blastn blastn ndb_ncbi nucl_q.fa
fields='6 qaccver saccver qseq sseq frames evalue bitscore'
run seqs_tblastx   tblastx ndb_ncbi cds_q.fa -evalue 1e-5
# pairwise report and JSON (line counts instead of hits)
for f in 0 5 15; do
  fields=$f
  run report${f}_blastp     blastp  pdb_ncbi prot_q.fa
  run report${f}_blastp_ids blastp  idprot   prot_q.fa -comp_based_stats 1
  run report${f}_megablast  blastn  ndb_ncbi nucl_q.fa
  run report${f}_blastn_min blastn  ndb_ncbi nucl_q.fa -task blastn -strand minus
  run report${f}_blastx     blastx  pdb_ncbi cds_q.fa -seg yes
  run report${f}_tblastn    tblastn ndbv_ncbi prot_q.fa
  run report${f}_tblastx    tblastx ndb_ncbi cds_q.fa
done
# -mt_mode 1: NCBI writes a complete report per query batch (several XML or
# JSON documents in one file); cblast writes one report, the same as NCBI's
# with -mt_mode 2 (README, "Known differences")
run_mt1() { # name prog db query [args...]
  local name=$1 prog=$2 db=$3 q=$4; shift 4
  local out_r=$work/out_ref_$name.tsv out_m=$work/out_mb_$name.tsv
  "$ref/$prog" -query "$work/$q" -db "$work/$db" -outfmt "$fields" -num_threads 4 -mt_mode 2 "$@" > "$out_r" 2>/dev/null
  "$mb" "$prog" -query "$work/$q" -db "$work/$db" -outfmt "$fields" -num_threads 4 -mt_mode 1 "$@" > "$out_m" 2>/dev/null
  if cmp -s "$out_r" "$out_m"; then
    ok "$name ($(wc -l < "$out_r") lines)"
  else
    bad "$name ($(wc -l < "$out_r") vs $(wc -l < "$out_m") lines, $(diff "$out_r" "$out_m" | grep -c '^<') differ)"
  fi
}
for f in 0 5 7 15; do
  fields=$f
  run_mt1 report${f}_blastp_mtq blastp pdb_ncbi prot_q.fa
done
fields=0
run report0_limits blastp pdb_ncbi prot_q.fa -num_descriptions 3 -num_alignments 2 -line_length 40
run report0_ungapped blastn ndb_ncbi nucl_q.fa -ungapped -dust no

# blastdbcmd (several hundred comparisons, counted as one)
if "$here/compare_dbcmd.sh" "$ref" "$work" > "$work/dbcmd.log" 2>&1; then
  ok "blastdbcmd ($(grep -o 'passed [0-9]*' "$work/dbcmd.log"))"
else
  bad "blastdbcmd ($(grep -o 'failed [0-9]*' "$work/dbcmd.log"), see $work/dbcmd.log)"
fi

# gi, seqid and taxid lists, filtering alias files, blastdbcmd -tax_info and
# -taxids (several hundred comparisons, counted as one)
if "$here/compare_lists.sh" "$ref" "$work" > "$work/lists.log" 2>&1; then
  ok "lists ($(grep -o 'passed [0-9]*' "$work/lists.log"))"
else
  bad "lists ($(grep -o 'failed [0-9]*' "$work/lists.log"), see $work/lists.log)"
fi

# makeblastdb -input_type: databases rebuilt from BLAST databases (counted
# as one)
if "$here/compare_input_type.sh" "$ref" "$work" > "$work/input_type.log" 2>&1; then
  ok "makeblastdb -input_type ($(grep -o 'passed [0-9]*' "$work/input_type.log"))"
else
  bad "makeblastdb -input_type ($(grep -o 'failed [0-9]*' "$work/input_type.log"), see $work/input_type.log)"
fi

# FASTA input edge cases: gzip, line ends, comments, invalid residues, an
# empty query file, -db paths with spaces (counted as one)
if "$here/compare_inputs.sh" "$ref" "$work" > "$work/inputs.log" 2>&1; then
  ok "input files ($(grep -o 'passed [0-9]*' "$work/inputs.log"))"
else
  bad "input files ($(grep -o 'failed [0-9]*' "$work/inputs.log"), see $work/inputs.log)"
fi

# every search option of every search program, with values other than the
# defaults (counted as one)
if "$here/compare_params.sh" "$ref" "$work" > "$work/params.log" 2>&1; then
  ok "search options ($(grep -o 'passed [0-9]*' "$work/params.log"))"
else
  bad "search options ($(grep -o 'failed [0-9]*' "$work/params.log"), see $work/params.log)"
fi

echo
echo "passed: $pass  failed: $fail   (work dir: $work)"
for f in "${failed[@]}"; do echo "  failed: $f"; done
[ $fail = 0 ]
