#!/bin/bash
# Build the same FASTA with NCBI makeblastdb and cblast makeblastdb (the same
# arguments, so version 5 unless they include -blastdb_version 4) and compare
# the databases: the same files, byte for byte (the creation date in the
# index and in an alias file is masked), except the LMDB files of version 5
# (.?db, .?tf), whose contents are compared (tests/lmdbdump.py) because
# cblast lays out their pages differently.  NCBI's .?js metadata file, which
# cblast does not write, is left out.
# usage: compare_db.sh NCBI_BIN CBLAST FASTA nucl|prot WORKDIR [extra args]
set -u
here=$(cd "$(dirname "$0")" && pwd)
ref_bin=$1 mb=$2 fa=$3 type=$4 work=$5; shift 5
mkdir -p "$work"
name=$(basename "$fa" .fa)_${type}$(echo "$*" | tr -d ' -')
rm -rf "$work/ref_$name" "$work/mb_$name"
mkdir -p "$work/ref_$name" "$work/mb_$name"
# the same database name on both sides (it is stored in the LMDB files)
(cd "$work/ref_$name" && "$ref_bin/makeblastdb" -in "$fa" -dbtype "$type" -out db -title T "$@" >/dev/null 2>&1) || { echo "FAIL $name: NCBI makeblastdb failed"; exit 1; }
(cd "$work/mb_$name" && "$mb" makeblastdb -in "$fa" -dbtype "$type" -out db -title T "$@" >/dev/null 2>&1) || { echo "FAIL $name: cblast makeblastdb failed"; exit 1; }
a=$work/ref_$name b=$work/mb_$name
status=0
fa_list=$(cd "$a" && ls | grep -v -e '\.[pn]js$' | sort)
fb_list=$(cd "$b" && ls | sort)
if [ "$fa_list" != "$fb_list" ]; then
  echo "  different files: NCBI:" $fa_list "/ cblast:" $fb_list; status=1
fi
for f in $fa_list; do
  [ -e "$b/$f" ] || continue
  case $f in
    *.[pn]in)
      # mask the date string (bytes after the title and, in version 5, the
      # LMDB file name)
      python3 -I - "$a/$f" "$b/$f" <<'PY' || status=1
import sys
def norm(p):
    d = open(p, 'rb').read()
    v5 = d[3] == 5
    o = 12 if v5 else 8
    o += 4 + int.from_bytes(d[o:o+4], 'big')
    if v5:
        o += 4 + int.from_bytes(d[o:o+4], 'big')
    dl = int.from_bytes(d[o:o+4], 'big')
    if (o + 4 + dl) % 8:
        print(f"  {p}: date string does not end on a multiple of 8"); sys.exit(1)
    return d[:o] + d[o+4+dl:]
x, y = norm(sys.argv[1]), norm(sys.argv[2])
if x != y:
    print(f"  {sys.argv[1].rsplit('/', 1)[1]} differs ({len(x)} vs {len(y)} bytes)"); sys.exit(1)
PY
      ;;
    *.[pn]al)
      # "# Alias file created: <date>"
      cmp -s <(sed 2d "$a/$f") <(sed 2d "$b/$f") || { echo "  $f differs"; status=1; } ;;
    *.[pn]db|*.[pn]tf)
      python3 -I "$here/lmdbdump.py" "$a/$f" > "$a/$f.dump" &&
        python3 -I "$here/lmdbdump.py" "$b/$f" > "$b/$f.dump" &&
        cmp -s "$a/$f.dump" "$b/$f.dump" || { echo "  $f: LMDB contents differ"; status=1; }
      rm -f "$a/$f.dump" "$b/$f.dump" ;;
    *)
      cmp -s "$a/$f" "$b/$f" || { echo "  $f differs: $(cmp "$a/$f" "$b/$f" 2>&1 | head -1)"; status=1; } ;;
  esac
done
[ $status = 0 ] && echo "OK   $name" || echo "FAIL $name"
exit $status
