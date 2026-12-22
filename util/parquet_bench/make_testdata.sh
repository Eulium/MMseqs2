#!/bin/bash
# Creates the test and benchmark databases for the parquet output of createtsv and convertalis.
# Works on Linux and macOS (bash 3.2, any C++11 compiler): the databases are synthetic, written
# by gen_testdb.cpp, only the sequence databases go through "mmseqs createdb".
#
# usage: make_testdata.sh <mmseqs binary> <output dir> [correctness] [bench]
#
#   correctness  one database of about $SIZE_GB GB (default 1) for every database type createtsv
#                and convertalis can convert: alignment (plain, with backtrace, with taxonomy),
#                prefilter, cluster, taxonomy (plain, lineage, aggregated), amino acid and
#                nucleotide sequences, profile, MSA
#   bench        alignment (with backtrace), cluster and prefilter databases of $BENCH_SIZES GB
#                (default "1 2 5 10"), named r_<type>_<size>g
#
# env: CXX (default c++), SIZE_GB, BENCH_SIZES, NUM_QUERIES (3000000), NUM_TARGETS (1000000),
#      NUM_BIG (40000000, entries of the header only DB used by the cluster and taxonomy tests),
#      SIZE_BYTES (size of the "correctness" databases in bytes instead of SIZE_GB, for small
#      sets, e.g. for sanitizer runs), NUM_NUCL (sequences of the nucleotide DB, 450000 per GB)
# Disk: about 20 GB for "correctness", about 60 GB for "bench" with the default sizes.
set -eu
if [ $# -lt 2 ]; then
  sed -n '2,16p' "$0"
  exit 1
fi
MMSEQS=$1
OUT=$2
shift 2
SETS=${*:-"correctness bench"}
HERE="$(cd "$(dirname "$0")" && pwd)"
CXX=${CXX:-c++}
SIZE_GB=${SIZE_GB:-1}
BENCH_SIZES=${BENCH_SIZES:-"1 2 5 10"}
NUM_QUERIES=${NUM_QUERIES:-3000000}
NUM_TARGETS=${NUM_TARGETS:-1000000}
NUM_BIG=${NUM_BIG:-40000000}
GB=1000000000

mkdir -p "$OUT"
GEN="$OUT/gen_testdb"
"$CXX" -O2 -std=c++11 -o "$GEN" "$HERE/gen_testdb.cpp"

seqdb() { # seqdb <name> <sequences> [nucl]
  if [ ! -f "$OUT/$1.dbtype" ]; then
    "$GEN" fasta "$OUT/$1.fasta" "$2" ${3:-}
    "$MMSEQS" createdb "$OUT/$1.fasta" "$OUT/$1" --shuffle 0 -v 1
    rm -f "$OUT/$1.fasta"
  fi
}
result() { # result <type> <name> <bytes> <queries> <targets>
  if [ ! -f "$OUT/$2.dbtype" ]; then
    "$GEN" "$1" "$OUT/$2" "$3" "$4" "$5"
  fi
}
min() { [ "$1" -lt "$2" ] && echo "$1" || echo "$2"; }

# shared by both sets: query DB q, target DB t, header only DB big
seqdb q "$NUM_QUERIES"
seqdb t "$NUM_TARGETS"
[ -f "$OUT/big.dbtype" ] || "$GEN" headers "$OUT/big" "$NUM_BIG"

for set in $SETS; do
  case $set in
    correctness)
      BYTES=${SIZE_BYTES:-$((SIZE_GB * GB))}
      for t in aln aln_bt aln_tax pref; do
        result $t r_$t $BYTES "$NUM_QUERIES" "$NUM_TARGETS"
      done
      result clu r_clu $BYTES "$(min $((BYTES / 1000 * 12)) "$NUM_BIG")" "$NUM_BIG"
      for t in tax tax_lin tax_agg; do
        result $t r_$t $BYTES "$NUM_BIG" "$NUM_BIG"
      done
      result profile r_profile $BYTES "$NUM_QUERIES" "$NUM_TARGETS"
      result msa r_msa $BYTES "$NUM_QUERIES" "$NUM_TARGETS"
      # sequence DBs as input of createtsv: q is about 1 GB of amino acids, plus a nucleotide DB
      [ -e "$OUT/seq_aa.dbtype" ] || for f in "" .index .dbtype _h _h.index _h.dbtype .lookup .source; do
        ln -sf "q$f" "$OUT/seq_aa$f"
      done
      seqdb seq_nucl "${NUM_NUCL:-$((450000 * SIZE_GB))}" nucl
      ;;
    bench)
      for s in $BENCH_SIZES; do
        result aln_bt r_aln_bt_${s}g $((s * GB)) "$NUM_QUERIES" "$NUM_TARGETS"
        result pref r_pref_${s}g $((s * GB)) "$NUM_QUERIES" "$NUM_TARGETS"
        result clu r_clu_${s}g $((s * GB)) "$(min $((12000000 * s)) "$NUM_BIG")" "$NUM_BIG"
      done
      ;;
    *) echo "unknown set $set"; exit 1 ;;
  esac
done
echo "test data in $OUT"
