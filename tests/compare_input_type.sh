#!/bin/bash
# Compare cblast makeblastdb -input_type with NCBI BLAST+, writing version 4
# and version 5: databases rebuilt from existing ones (-input_type blastdb)
# from NCBI-built version 4 and 5 and cblast-built sources, several databases
# at once, volumes, -taxid, alias files that filter, and the error cases.
#
# usage: tests/compare_input_type.sh REF_BIN WORKDIR
# The files written are compared byte for byte (the creation date masked),
# the LMDB files of version 5 by their contents (lmdbdump.py); for the error
# cases the exit status (zero or not) on both sides.  NCBI makeblastdb 2.17.0
# aborts writing version 5 when a record has only a gi; those cases count as
# known differences.
set -u
here=$(cd "$(dirname "$0")" && pwd)
mb=$(cd "$here/.." && pwd)/cblast
ref=$(cd "$1" && pwd)
w=$2/input_type
mkdir -p "$w" "$w/r" "$w/c"
cp "$here"/data/*.fa "$here"/data/lists/* "$w"/
cd "$w" || exit 2
pass=0 fail=0 known=0
failed=()

# --- sources ------------------------------------------------------------
"$ref/makeblastdb" -in prot_db.fa -dbtype prot -out sp4 -blastdb_version 4 >/dev/null
"$ref/makeblastdb" -in ids_prot.fa -dbtype prot -out sps4 -parse_seqids -blastdb_version 4 -taxid 9606 >/dev/null
"$ref/makeblastdb" -in nucl_db.fa -dbtype nucl -out sn4 -blastdb_version 4 >/dev/null
"$ref/makeblastdb" -in nucl_db.fa -dbtype nucl -out snv4 -blastdb_version 4 -max_file_sz 60k >/dev/null
"$ref/makeblastdb" -in prot_db.fa -dbtype prot -out sp5 -parse_seqids -taxid 562 >/dev/null
"$ref/makeblastdb" -in nucl_db.fa -dbtype nucl -out sn5 >/dev/null
"$ref/makeblastdb" -in mix.fa -dbtype prot -parse_seqids -out lmix -blastdb_version 4 -taxid_map mix_map.txt >/dev/null
"$ref/makeblastdb" -in nmix.fa -dbtype nucl -parse_seqids -out lnmix -blastdb_version 4 >/dev/null
"$mb" makeblastdb -in ids_nucl.fa -dbtype nucl -out cns -parse_seqids -blastdb_version 4 >/dev/null
"$mb" makeblastdb -in prot_db.fa -dbtype prot -out cp -taxid 77 -blastdb_version 4 >/dev/null
"$mb" makeblastdb -in ids_nucl.fa -dbtype nucl -out cns5 -parse_seqids >/dev/null
"$mb" makeblastdb -in prot_db.fa -dbtype prot -out cp5 -taxid 77 >/dev/null

# --- comparison ---------------------------------------------------------
same_files() { # NAME: r/NAME.* and c/NAME.*
  python3 -I - "$1" "$here/lmdbdump.py" <<'PY'
import os, subprocess, sys
n, dump = sys.argv[1], sys.argv[2]
def files(d):
    return sorted(f[len(n):] for f in os.listdir(d)
                  if f.startswith(n + '.') and not f.endswith('js') and not f.endswith('.err'))
def norm(path):
    if path[-2:] in ('db', 'tf'):  # LMDB: the contents
        return subprocess.run([sys.executable, '-I', dump, path], check=True,
                              capture_output=True).stdout
    d = open(path, 'rb').read()
    if path[-2:] == 'in':  # mask the creation date
        o = 12 if d[3] == 5 else 8
        o += 4 + int.from_bytes(d[o:o + 4], 'big')
        if d[3] == 5:
            o += 4 + int.from_bytes(d[o:o + 4], 'big')
        dl = int.from_bytes(d[o:o + 4], 'big'); d = d[:o] + d[o + 4 + dl:]
    elif path[-2:] == 'al':  # the creation date
        d = b'\n'.join(l for l in d.split(b'\n') if not l.startswith(b'# Alias file created'))
    return d
fa, fb = files('r'), files('c')
if fa != fb:
    print("  files differ:", fa, fb); sys.exit(1)
st = 0
for s in fa:
    if norm('r/' + n + s) != norm('c/' + n + s):
        print("  differs:", s); st = 1
sys.exit(st)
PY
}

cmp_db() { # NAME ARGS...: version 4 and version 5, the same name on both sides
  local n=$1; shift
  for ver in 4 5; do
    rm -f r/"$n".* c/"$n".*
    # (in a subshell, so that the shell's report of NCBI's abort stays quiet)
    local rs
    rs=$( { "$ref/makeblastdb" -blastdb_version $ver -out "r/$n" "$@" >/dev/null 2>"r/$n.err"
            echo $?; } 2>/dev/null )
    "$mb" makeblastdb -blastdb_version $ver -out "c/$n" "$@" >/dev/null 2>"c/$n.err"
    local cs=$?
    if [ $rs = 0 ] && [ $cs = 0 ] && same_files "$n"; then
      pass=$((pass + 1))
    elif [ $rs != 0 ] && [ $cs != 0 ]; then
      pass=$((pass + 1))  # both refuse
    elif [ $ver = 5 ] && [ $cs = 0 ] && grep -q "not in ascending oid order" "r/$n.err"; then
      known=$((known + 1))  # NCBI aborts on a record with only a gi
    else
      fail=$((fail + 1)); failed+=("$n v$ver"); echo "FAIL $n v$ver (exit ncbi $rs, cblast $cs): $*"
      head -3 "r/$n.err" "c/$n.err"
    fi
  done
}

bdb() { local n=$1 in=$2 t=$3; shift 3; cmp_db "$n" -in "$in" -input_type blastdb -dbtype "$t" "$@"; }

bdb p4      sp4   prot
bdb ps4     sps4  prot
bdb n4      sn4   nucl
bdb nv4     snv4  nucl
bdb p5      sp5   prot
bdb n5      sn5   nucl
bdb cns     cns   nucl
bdb cp      cp    prot
bdb cns5    cns5  nucl
bdb cp5     cp5   prot
bdb mix     lmix  prot
bdb nmix    lnmix nucl
bdb title   sps4  prot -title "a new title"
bdb tax     sps4  prot -taxid 7
bdb tax5    sp5   prot -taxid 0
bdb ntax    snv4  nucl -taxid 42
bdb tmap    lmix  prot -parse_seqids -taxid_map mix_map.txt
bdb tmapn   lnmix nucl -parse_seqids -taxid_map nmix_map.txt -max_file_sz 30k
bdb tmap0   sp5   prot -parse_seqids -taxid_map mix_map.txt
bdb vols    sp4   prot -max_file_sz 20k
bdb nvols   sn4   nucl -max_file_sz 30k
bdb volsidx lmix  prot -max_file_sz 5k
bdb two     "sp4 sps4" prot -title two
bdb twon    "sn4 cns sn5" nucl -title three
bdb twon5   "sn5 cns5" nucl -title two
bdb repeat  "sps4 sps4" prot -title rep
for a in lgi loid lrng lsi; do bdb "al_$a" "$a" prot; done
bdb al_lnsi lnsi nucl
bdb al_two  "lgi lrng" prot -title al
# -input_type fasta is the default
cmp_db fasta    -in prot_db.fa -input_type fasta -dbtype prot -title T
cmp_db fastaids -in ids_prot.fa -input_type fasta -dbtype prot -parse_seqids -title T
# -in is split as SeqDB_SplitQuoted splits it: quoted names, several files
cmp_db quoted   -in '"prot_db.fa"' -dbtype prot
cmp_db multi    -in '"prot_db.fa" ids_prot.fa' -dbtype prot -parse_seqids
cmp_db multin   -in "nucl_db.fa ids_nucl.fa" -dbtype nucl -title two
# errors: same output name, no title for several databases, duplicate ids,
# no such database, wrong molecule type, -randomize with FASTA, bad type
"$ref/makeblastdb" -in ids_prot.fa -dbtype prot -out sps4b -parse_seqids -blastdb_version 4 >/dev/null
bdb e_dup   "sps4 sps4b" prot -title d
bdb e_title "sp4 sps4" prot
bdb e_none  nosuch prot
bdb e_type  sp4 nucl
cmp_db e_rand -in prot_db.fa -dbtype prot -randomize
cmp_db e_type2 -in prot_db.fa -dbtype prot -input_type genbank
for args in "-in sp4 -input_type blastdb -dbtype prot" "-in sp4 -input_type blastdb -dbtype prot -out sp4"; do
  "$ref/makeblastdb" $args >/dev/null 2>&1; rs=$?
  "$mb" makeblastdb $args >/dev/null 2>&1; cs=$?
  if [ $rs != 0 ] && [ $cs != 0 ]; then pass=$((pass + 1)); else
    fail=$((fail + 1)); failed+=("same name: $args"); echo "FAIL same name: $args"; fi
done

# -randomize: the same sequences and deflines, in some order
"$mb" makeblastdb -in lmix -input_type blastdb -dbtype prot -out c_rand -randomize >/dev/null
if [ "$("$ref/blastdbcmd" -db c_rand -entry all -outfmt '%a %T %s %t' | sort)" = \
     "$("$ref/blastdbcmd" -db lmix -entry all -outfmt '%a %T %s %t' | sort)" ]; then
  pass=$((pass + 1))
else
  fail=$((fail + 1)); failed+=("randomize"); echo "FAIL randomize"
fi

echo "passed $pass, failed $fail (and $known known: NCBI aborts writing version 5)"
for f in "${failed[@]}"; do echo "  failed: $f"; done
[ $fail = 0 ]
