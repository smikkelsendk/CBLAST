#!/bin/sh
# Run the cases in tests/cases.txt with cblast and compare the output with
# tests/expected (made by NCBI BLAST+ 2.17.0, see make_expected.sh).
#
# usage: tests/check.sh [CBLAST]       (default: ./cblast or ./cblast.exe)
#
# Needs only a POSIX shell with sed, cmp and diff (Git Bash on Windows).
here=$(cd "$(dirname "$0")" && pwd)
cb=${1:-}
if [ -z "$cb" ]; then
  if [ -x "$here/../cblast.exe" ]; then cb=$here/../cblast.exe; else cb=$here/../cblast; fi
fi
[ -x "$cb" ] || { echo "cblast not found (build it with make)"; exit 2; }
case $cb in /*|[A-Za-z]:*) ;; *) cb=$(pwd)/$cb ;; esac

work=$(mktemp -d 2>/dev/null || mktemp -d -t cblast)
trap 'rm -rf "$work"' EXIT
cp "$here"/data/*.fa "$here"/data/*.fa.gz "$here"/data/taxdb.bti "$here"/data/taxdb.btd "$work"/
cp "$here"/data/lists/* "$work"/
cd "$work" || exit 2

# the date a database was made is part of the pairwise report
normalize() { sed 's/^    Posted date:  .*$/    Posted date:  (date)/' "$1"; }

pass=0 fail=0 failed=
while IFS= read -r line; do
  case $line in ''|'#'*) continue ;; esac
  name=${line%%[ 	]*}
  cmd=${line#"$name"}
  eval "set -- $cmd"
  if [ "$name" = db ]; then
    "$cb" "$@" > /dev/null 2> db.err || { echo "FAIL  db: $cmd"; cat db.err; exit 1; }
    continue
  fi
  "$cb" "$@" > out.raw 2> out.err
  status=$?
  normalize out.raw > out.txt
  if [ $status -eq 0 ] && cmp -s out.txt "$here/expected/$name"; then
    pass=$((pass + 1))
  else
    fail=$((fail + 1))
    failed="$failed $name"
    echo "FAIL  $name (exit $status):$cmd"
    head -5 out.err
    diff "$here/expected/$name" out.txt | head -20
  fi
done < "$here/cases.txt"

echo "passed: $pass  failed: $fail"
[ $fail -eq 0 ] || { echo "failed:$failed"; exit 1; }
