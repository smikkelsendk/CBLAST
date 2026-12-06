#!/bin/bash
# Build the same FASTA with NCBI makeblastdb (v4) and cblast makeblastdb and
# compare the files byte for byte (the creation date in the index is masked),
# including the id index files written with -parse_seqids.
# usage: compare_db.sh NCBI_BIN CBLAST FASTA nucl|prot WORKDIR [extra args]
set -u
ref_bin=$1 mb=$2 fa=$3 type=$4 work=$5; shift 5
mkdir -p "$work"
name=$(basename "$fa" .fa)_${type}$(echo "$*" | tr -d ' -')
rm -f "$work/ref_$name".* "$work/mb_$name".* 2>/dev/null
"$ref_bin/makeblastdb" -in "$fa" -dbtype "$type" -out "$work/ref_$name" -blastdb_version 4 -title T "$@" >/dev/null 2>&1 || { echo "FAIL $name: NCBI makeblastdb failed"; exit 1; }
"$mb" makeblastdb -in "$fa" -dbtype "$type" -out "$work/mb_$name" -title T "$@" >/dev/null 2>&1 || { echo "FAIL $name: cblast makeblastdb failed"; exit 1; }
p=$([ "$type" = prot ] && echo p || echo n)
status=0
# id indices (with -parse_seqids): the same set of files on both sides
for ext in ${p}og ${p}si ${p}sd ${p}ni ${p}nd; do
  ra=$([ -e "$work/ref_$name.$ext" ] && echo 1 || echo 0)
  mb_=$([ -e "$work/mb_$name.$ext" ] && echo 1 || echo 0)
  if [ $ra != $mb_ ]; then echo "  $ext exists only in one database"; status=1; fi
done
for ext in ${p}hr ${p}sq ${p}in ${p}og ${p}si ${p}sd ${p}ni ${p}nd; do
  a="$work/ref_$name.$ext" b="$work/mb_$name.$ext"
  [ -e "$a" ] || continue
  if [ "$ext" = ${p}in ]; then
    # mask the date string (bytes after the title)
    python3 -I - "$a" "$b" <<'PY' || status=1
import sys
def norm(p):
    d = open(p, 'rb').read()
    tl = int.from_bytes(d[8:12], 'big'); o = 12 + tl
    dl = int.from_bytes(d[o:o+4], 'big')
    if (o + 4 + dl) % 8:
        print(f"  {p}: date string does not end on a multiple of 8"); sys.exit(1)
    return d[:o] + d[o+4+dl:]
a, b = norm(sys.argv[1]), norm(sys.argv[2])
if a != b:
    print(f"  index differs ({len(a)} vs {len(b)} bytes)"); sys.exit(1)
PY
  elif ! cmp -s "$a" "$b"; then
    echo "  $ext differs: $(cmp "$a" "$b" 2>&1 | head -1)"; status=1
  fi
done
[ $status = 0 ] && echo "OK   $name" || echo "FAIL $name"
exit $status
