#!/bin/bash
# FASTA input edge cases, compared with NCBI BLAST+ where NCBI handles them
# and checked against cblast's own documented behaviour where it does not
# (README, "Known differences"):
#   - same as NCBI: gzip input to makeblastdb, CR and CRLF line ends,
#     comment lines ('!', '#', ';', and ';' within a line), characters that
#     are not residues (left out), data before the first defline
#     (makeblastdb refuses it), -query left out (standard input);
#   - cblast only: gzipped queries and -subject files, a UTF-8 byte order
#     mark, corrupt gzip data and other compressions (clear errors), an
#     empty query file (valid XML and JSON), -db paths with spaces;
#   - makeblastdb -taxid_map files: the same taxids as NCBI's for the lines
#     NCBI reads; cblast also reads fields separated by several spaces and
#     lines ended by a lone CR, skips lines of spaces (NCBI crashes), and
#     gives plain errors for bad numbers (NCBI: an exception dump).
#
# usage: tests/compare_inputs.sh REF_BIN WORKDIR
set -u
here=$(cd "$(dirname "$0")" && pwd)
mb=$(cd "$here/.." && pwd)/cblast
ref=$(cd "$1" && pwd)
w=$2/inputs
mkdir -p "$w"
cp "$here"/data/prot_db.fa "$here"/data/nucl_db.fa "$here"/data/prot_q.fa "$here"/data/nucl_q.fa \
   "$here"/data/tmap.fa "$here"/data/tmap_map.txt "$w"/
cd "$w" || exit 2
pass=0 fail=0
failed=()
ok()  { pass=$((pass + 1)); }
bad() { fail=$((fail + 1)); failed+=("$1"); echo "FAIL $1"; }

# --- data ---------------------------------------------------------------
python3 -I - <<'PY'
import gzip, random, zlib
r = random.Random(17)
prot = open("prot_db.fa", "rb").read()
nucl = open("nucl_db.fa", "rb").read()
def gz(name, data, level=6, strategy=zlib.Z_DEFAULT_STRATEGY):
    c = zlib.compressobj(level, zlib.DEFLATED, 31, 9, strategy)
    open(name, "wb").write(c.compress(data) + c.flush())
for lv in (0, 1, 9):
    gz(f"n_l{lv}.fa.gz", nucl, lv)
gz("n_huff.fa.gz", nucl, 6, zlib.Z_HUFFMAN_ONLY)
gz("n_fixed.fa.gz", nucl, 6, zlib.Z_FIXED)
cut = nucl.find(b"\n>", len(nucl) // 2) + 1
open("n_multi.fa.gz", "wb").write(gzip.compress(nucl[:cut]) + gzip.compress(nucl[cut:]))
gz("p.fa.gz", prot)
gz("q.fa.gz", open("prot_q.fa", "rb").read())
g = gzip.compress(prot)
open("trunc.fa.gz", "wb").write(g[: len(g) // 2])
b = bytearray(g); b[len(b) // 2] ^= 0x55
open("corrupt.fa.gz", "wb").write(bytes(b))
open("p.fa.bz2", "wb").write(b"BZh91AY&SY" + b"\0" * 40)
open("p.fa.zst", "wb").write(b"\x28\xb5\x2f\xfd" + b"\0" * 40)
open("p.fa.xz", "wb").write(b"\xfd7zXZ\0" + b"\0" * 40)
# line ends and a byte order mark
open("n_cr.fa", "wb").write(nucl.replace(b"\n", b"\r"))
open("n_crlf.fa", "wb").write(nucl.replace(b"\n", b"\r\n"))
open("p_cr.fa", "wb").write(prot.replace(b"\n", b"\r"))
open("p_bom.fa", "wb").write(b"\xef\xbb\xbf" + prot)
open("q_bom.fa", "wb").write(b"\xef\xbb\xbf" + open("prot_q.fa", "rb").read())
# comment lines and characters that are not residues
def mangle(data, bad, comments):
    out = []
    for line in data.split(b"\n"):
        if line.startswith(b">") or not line:
            out.append(line); continue
        k = r.random()
        if comments and k < 0.03:
            out.append(r.choice([b"!", b"#", b";", b"  #", b"\t;"]) + line)
            continue
        line = bytearray(line)
        for _ in range(r.randrange(3)):
            line.insert(r.randrange(len(line) + 1), ord(r.choice(bad)))
        if comments and k > 0.97:
            line[r.randrange(len(line)):r.randrange(len(line)) or 0] = b";" + line[:5]
        out.append(bytes(line))
    return b"\n".join(out)
nb = "!\"$%&'()*+,./:<=?@EFIJLOPQXZ[\\]^_`efijlopqxz{|}~"
pb = "!\"$%&'()+,./:<=?@[\\]^_`{|}~"
open("n_bad.fa", "wb").write(mangle(nucl, nb, True))
open("p_bad.fa", "wb").write(mangle(prot, pb, True))
open("nq_bad.fa", "wb").write(mangle(open("nucl_q.fa", "rb").read(), nb, True))
open("pq_bad.fa", "wb").write(mangle(open("prot_q.fa", "rb").read(), pb, True))
open("raw.fa", "wb").write(b"\n\nMKVLAAGIVALLLAAGCSS\n")
open("empty.fa", "wb").write(b"")
open("blank.fa", "wb").write(b"\n \n")
PY

same_db() { # REF_BASE CBLAST_BASE: the files written, the date masked
  python3 -I - "$1" "$2" <<'PY'
import os, sys
a, b = sys.argv[1], sys.argv[2]
def files(base):
    return sorted(f[len(base):] for f in os.listdir('.')
                  if f.startswith(base + '.') and not f.endswith('js'))
def norm(p):
    d = open(p, 'rb').read()
    if p[-2:] == 'in':
        tl = int.from_bytes(d[8:12], 'big'); o = 12 + tl
        dl = int.from_bytes(d[o:o + 4], 'big'); d = d[:o] + d[o + 4 + dl:]
    return d
if files(a) != files(b): sys.exit(1)
sys.exit(0 if all(norm(a + s) == norm(b + s) for s in files(a)) else 1)
PY
}

# makeblastdb: NCBI and cblast give the same files.  Version 4 on both
# sides: the databases have different names, which version 5 stores in the
# .pin and .pdb files (the version 5 files: compare_db.sh)
db() { # NAME ARGS...
  local n=$1; shift
  "$ref/makeblastdb" -blastdb_version 4 -out "r_$n" -title T "$@" >/dev/null 2>&1
  local rs=$?
  "$mb" makeblastdb -blastdb_version 4 -out "c_$n" -title T "$@" >/dev/null 2>/dev/null
  local cs=$?
  if [ $rs = 0 ] && [ $cs = 0 ] && same_db "r_$n" "c_$n"; then ok
  elif [ $rs != 0 ] && [ $cs != 0 ]; then ok
  else bad "makeblastdb $n (exit ncbi $rs, cblast $cs): $*"; fi
}
# a search: the same output and exit status (stderr differs in wording)
srch() { # NAME PROG ARGS...
  local n=$1 prog=$2; shift 2
  "$ref/$prog" "$@" > "r_$n.out" 2>/dev/null; local rs=$?
  "$mb" "$prog" "$@" > "c_$n.out" 2>/dev/null; local cs=$?
  if [ $rs = $cs ] && cmp -s "r_$n.out" "c_$n.out"; then ok
  else bad "$prog $n (exit ncbi $rs, cblast $cs): $*"; fi
}
# cblast only: the output equals that of other cblast arguments
same_out() { # NAME "ARGS A" "ARGS B" (each run through cblast)
  local n=$1
  eval "\"\$mb\" $2" > "a_$n.out" 2>/dev/null; local sa=$?
  eval "\"\$mb\" $3" > "b_$n.out" 2>/dev/null; local sb=$?
  if [ $sa = 0 ] && [ $sb = 0 ] && cmp -s "a_$n.out" "b_$n.out" && [ -s "a_$n.out" ]; then ok
  else bad "$n: $2 | $3"; fi
}
# cblast only: exits with 1 and an error that contains TEXT
refuses() { # NAME TEXT ARGS...
  local n=$1 text=$2; shift 2
  "$mb" "$@" >/dev/null 2>"e_$n.err"; local s=$?
  if [ $s = 1 ] && grep -q -- "$text" "e_$n.err"; then ok
  else bad "$n (exit $s, expected 1 and '$text'): $(head -c 200 "e_$n.err")"; fi
}

"$ref/makeblastdb" -in prot_db.fa -dbtype prot -out pdb -blastdb_version 4 >/dev/null
"$ref/makeblastdb" -in nucl_db.fa -dbtype nucl -out ndb -blastdb_version 4 >/dev/null

# --- the same as NCBI ---------------------------------------------------
for f in n_l0 n_l1 n_l9 n_huff n_fixed n_multi; do db "$f" -in "$f.fa.gz" -dbtype nucl; done
db p_gz    -in p.fa.gz -dbtype prot -parse_seqids
db n_cr    -in n_cr.fa -dbtype nucl
db n_crlf  -in n_crlf.fa -dbtype nucl -parse_seqids
db p_cr    -in p_cr.fa -dbtype prot
db n_bad   -in n_bad.fa -dbtype nucl
db p_bad   -in p_bad.fa -dbtype prot
db nasp    -in p_bad.fa -dbtype nucl    # protein letters in a nucleotide database
db raw     -in raw.fa -dbtype prot      # no defline: both refuse
i=0
for f in 0 "6 std qlen" 5; do
  i=$((i + 1))
  srch nq_bad_$i   blastn  -query nq_bad.fa -db ndb -outfmt "$f" -evalue 1e-10
  srch pq_bad_$i   blastp  -query pq_bad.fa -db pdb -outfmt "$f"
done
srch x_bad   blastx  -query nq_bad.fa -db pdb -outfmt "6 std qlen"
srch tn_bad  tblastn -query pq_bad.fa -db ndb -outfmt "6 std qlen"
srch tx_bad  tblastx -query nq_bad.fa -db ndb -outfmt "6 std qlen" -evalue 1e-20
srch q_cr    blastn  -query n_cr.fa -db ndb -outfmt "6 std qlen" -evalue 1e-20
srch q_crlf  blastp  -query p_cr.fa -db pdb -outfmt "6 std qlen" -evalue 1e-20
srch subj_bad blastp -query pq_bad.fa -subject p_bad.fa -outfmt "6 std qlen slen"
# -query left out: standard input, as in NCBI
"$ref/blastp" -db pdb -outfmt 6 < prot_q.fa > r_stdin.out 2>/dev/null
"$mb" blastp -db pdb -outfmt 6 < prot_q.fa > c_stdin.out 2>/dev/null
if cmp -s r_stdin.out c_stdin.out && [ -s c_stdin.out ]; then ok; else bad "query from standard input"; fi

# --- cblast only (README, "Known differences") ---------------------------
same_out q_gz      "blastp -query q.fa.gz -db pdb -outfmt 6"  "blastp -query prot_q.fa -db pdb -outfmt 6"
same_out q_gz_in   "blastp -db pdb -outfmt 6 < q.fa.gz"       "blastp -query prot_q.fa -db pdb -outfmt 6"
same_out subj_gz   "blastp -query prot_q.fa -subject p.fa.gz -outfmt 6" \
                   "blastp -query prot_q.fa -subject prot_db.fa -outfmt 6"
same_out q_bom     "blastp -query q_bom.fa -db pdb -outfmt 6" "blastp -query prot_q.fa -db pdb -outfmt 6"
"$mb" makeblastdb -in p_bom.fa -dbtype prot -out c_bom -title T -blastdb_version 4 >/dev/null 2>&1
"$mb" makeblastdb -in prot_db.fa -dbtype prot -out c_plain -title T -blastdb_version 4 >/dev/null 2>&1
if same_db c_plain c_bom; then ok; else bad "makeblastdb with a byte order mark"; fi
gzip -c prot_db.fa 2>/dev/null | "$mb" makeblastdb -dbtype prot -out c_stdin_gz -title T -blastdb_version 4 >/dev/null 2>&1
if same_db c_plain c_stdin_gz; then ok; else bad "makeblastdb gzip on standard input"; fi
refuses trunc   "corrupt or truncated gzip data" makeblastdb -in trunc.fa.gz -dbtype prot -out x1
refuses corrupt "corrupt or truncated gzip data" makeblastdb -in corrupt.fa.gz -dbtype prot -out x2
refuses q_trunc "corrupt or truncated gzip data" blastp -query trunc.fa.gz -db pdb
refuses bz2     "bzip2-compressed" makeblastdb -in p.fa.bz2 -dbtype prot -out x3
refuses zst     "zstd-compressed"  makeblastdb -in p.fa.zst -dbtype prot -out x4
refuses xz      "xz-compressed"    blastp -query p.fa.xz -db pdb
# an empty query file: NCBI writes no output at all; cblast writes valid
# XML and JSON with no results, and NCBI's warning
for f in empty blank; do
  "$mb" blastp -query $f.fa -db pdb -outfmt 5 > e_$f.xml 2> e_$f.err
  "$mb" blastp -query $f.fa -db pdb -outfmt 15 > e_$f.json 2>> e_$f.err
  if python3 -I -c 'import sys, json, xml.dom.minidom as m
d = m.parse(sys.argv[1]); assert not d.getElementsByTagName("Iteration")
assert json.load(open(sys.argv[2]))["BlastOutput2"] == []' e_$f.xml e_$f.json 2>/dev/null &&
     grep -q 'Warning: \[blastp\] Query is Empty!' e_$f.err; then ok
  else bad "empty query file ($f)"; fi
done
# -db with a space in the path, quoted (as NCBI) and not (NCBI fails)
mkdir -p "my dir"
"$mb" makeblastdb -in prot_db.fa -dbtype prot -out "my dir/db" -title T >/dev/null 2>&1
same_out db_space "blastp -query prot_q.fa -db 'my dir/db' -outfmt 6" \
                  "blastp -query prot_q.fa -db '\"my dir/db\"' -outfmt 6"
same_out db_space2 "blastp -query prot_q.fa -db 'my dir/db' -outfmt 6" \
                   "blastp -query prot_q.fa -db pdb -outfmt 6"

# --- makeblastdb -taxid_map ---------------------------------------------
# the map with CRLF line ends and none after the last line: the same database
tr -d '\r' < tmap_map.txt | awk 'NF {printf "%s%s", sep, $0; sep = "\r\n"}' > tmap_crlf.txt
db tmap_crlf -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_crlf.txt
# cblast only: a line of spaces is skipped (NCBI crashes) and a lone CR ends
# a line (NCBI reads "loc6 16<CR>loc8 18" as one line of three fields)
printf 'loc6 16\n   \nloc8 18\rloc10 20\n' > tmap_ws.txt
"$mb" makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_ws.txt -out c_tws \
  -title T >/dev/null 2>&1
if [ "$("$ref/blastdbcmd" -db c_tws -entry loc6,loc8,loc10 -outfmt %T | tr '\n' ' ')" = "16 18 20 " ]
then ok; else bad "taxid map with a line of spaces and a lone CR"; fi
# several spaces or tabs between the fields: NCBI ignores such a line
# (taxid 0), cblast reads it
printf 'loc6   16\nloc8 \t 18\n' > tmap_sp.txt
"$mb" makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_sp.txt -out c_tsp \
  -title T >/dev/null 2>&1
if [ "$("$ref/blastdbcmd" -db c_tsp -entry loc6,loc8 -outfmt %T | tr '\n' ' ')" = "16 18 " ]; then ok
else bad "taxid map with several spaces between the fields"; fi
printf 'loc6 9606 extra\nloc8 7\n' > tmap_3f.txt
"$mb" makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_3f.txt -out c_t3f \
  -title T >/dev/null 2>"e_t3f.err"
if grep -q "1 line(s) of the taxid map 'tmap_3f.txt' ignored" e_t3f.err; then ok
else bad "taxid map: a line with three fields is reported"; fi
printf 'loc6 abc\n' > tmap_b1.txt
printf 'loc6 2147483648\n' > tmap_b2.txt
printf '99999999999999999999 5\n' > tmap_b3.txt
printf 'nothere 5\n' > tmap_none.txt
refuses tmap_nan   "line 1: taxid 'abc' is not a whole number" \
        makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_b1.txt -out x5
refuses tmap_big   "line 1: taxid '2147483648'" \
        makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_b2.txt -out x6
refuses tmap_gi    "gi '99999999999999999999' is too large" \
        makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_b3.txt -out x7
refuses tmap_ps    "needs -parse_seqids" \
        makeblastdb -in tmap.fa -dbtype prot -taxid_map tmap_map.txt -out x8
refuses tmap_both  "cannot be used together" \
        makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid 5 -taxid_map tmap_map.txt -out x9
refuses tmap_file  "cannot read the taxid map" \
        makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map no_such_map.txt -out x10
"$mb" makeblastdb -in tmap.fa -dbtype prot -parse_seqids -taxid_map tmap_none.txt -out c_tnone \
  -title T >/dev/null 2>"e_tnone.err"
if [ $? = 0 ] && grep -q "no sequence matched any of the ids" e_tnone.err; then ok
else bad "taxid map that matches no sequence: a warning"; fi
# -input_type blastdb: the ids are always parsed, -parse_seqids not needed
"$mb" makeblastdb -in c_tsp -input_type blastdb -dbtype prot -taxid_map tmap_map.txt \
  -out c_tbdb >/dev/null 2>&1
if [ "$("$ref/blastdbcmd" -db c_tbdb -entry loc8,loc10 -outfmt %T | tr '\n' ' ')" = "18 20 " ]; then ok
else bad "taxid map with -input_type blastdb and no -parse_seqids"; fi

echo "passed $pass, failed $fail"
for f in "${failed[@]}"; do echo "  failed: $f"; done
[ $fail = 0 ]
