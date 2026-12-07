#!/bin/sh
# Write tests/expected: the cases of tests/cases.txt run with NCBI BLAST+.
#
# usage: tests/make_expected.sh REF_BIN   (directory with the NCBI BLAST+
#        2.17.0 programs: makeblastdb, blastdbcmd, blastn, ...)
here=$(cd "$(dirname "$0")" && pwd)
ref=${1:?usage: make_expected.sh REF_BIN}
case $ref in /*) ;; *) ref=$(pwd)/$ref ;; esac
[ -x "$ref/blastn" ] || { echo "no NCBI BLAST+ programs in $ref"; exit 2; }

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp "$here"/data/*.fa "$here"/data/*.fa.gz "$here"/data/taxdb.bti "$here"/data/taxdb.btd "$work"/
cp "$here"/data/lists/* "$work"/
cd "$work" || exit 2
mkdir -p "$here/expected"

normalize() { sed 's/^    Posted date:  .*$/    Posted date:  (date)/' "$1"; }

while IFS= read -r line; do
  case $line in ''|'#'*) continue ;; esac
  name=${line%%[ 	]*}
  cmd=${line#"$name"}
  eval "set -- $cmd"
  tool=$1
  shift
  if [ "$name" = db ]; then
    "$ref/$tool" "$@" > /dev/null || { echo "failed: $cmd"; exit 1; }
    continue
  fi
  "$ref/$tool" "$@" > out.raw || { echo "failed: $name"; exit 1; }
  normalize out.raw > "$here/expected/$name"
  echo "$name: $(wc -l < "$here/expected/$name") lines"
done < "$here/cases.txt"
