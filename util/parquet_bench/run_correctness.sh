#!/bin/bash
# Correctness test of the parquet output of createtsv and convertalis.
#
# Every test database is converted to TSV, to parquet with the reference binary (carquet based
# writer) and to parquet with the new binary (mmparquet). The new parquet output must hold the
# same rows as the TSV (gold standard; profile and MSA databases: the raw database) and as the
# reference parquet output.
#
# usage: run_correctness.sh <data dir of make_testdata.sh> <work dir> <new mmseqs> [<reference mmseqs>]
# env:   PYTHON (python with duckdb and numpy), THREADS, TYPES (subset of the tests), CODEC (--parquet-compression, default 1 = zstd)
set -u
DATA=$1
WORK=$2
NEW=$3
REF=${4:-}
PYTHON=${PYTHON:-python3}
THREADS=${THREADS:-$(getconf _NPROCESSORS_ONLN)}
CODEC=${CODEC:-1}
HERE="$(cd "$(dirname "$0")" && pwd)"
TYPES=${TYPES:-"aln aln_bt aln_tax pref clu tax tax_lin tax_agg seq_aa seq_nucl profile msa convertalis convertalis_full convertalis_inconsistent"}
FULL_FORMAT="query,target,evalue,gapopen,pident,fident,nident,qstart,qend,qlen,tstart,tend,tlen,alnlen,raw,bits,cigar,qseq,tseq,qheader,theader,qaln,taln,qframe,tframe,mismatch,qcov,tcov,ppos"
mkdir -p "$WORK"
FAILED=0

report() { # report <test> <what> <command...>
  local name=$1 what=$2
  shift 2
  local out
  out=$("$@" 2>&1 | tail -1)
  case "$out" in
    IDENTICAL*) echo "OK    $name: $what: $out" ;;
    *) # a difference of the reference (carquet) output is reported but is not a failure of the new writer
       if [ "${what#carquet}" = "$what" ]; then echo "FAIL  $name: $what: $out"; FAILED=1; else echo "NOTE  $name: $what: $out"; fi ;;
  esac
}

for t in $TYPES; do
  out="$WORK/$t"
  mkdir -p "$out"
  tsvmode=tsv-typed
  case $t in
    aln|aln_bt|aln_tax|pref) cmd="createtsv $DATA/q $DATA/t $DATA/r_$t" ;;
    clu)                     cmd="createtsv $DATA/big $DATA/big $DATA/r_clu" ;;
    tax|tax_lin|tax_agg)     cmd="createtsv $DATA/big $DATA/r_$t" ;;
    seq_aa)                  cmd="createtsv $DATA/seq_aa $DATA/seq_aa" ;;
    seq_nucl)                cmd="createtsv $DATA/seq_nucl $DATA/seq_nucl" ;;
    profile|msa)             cmd="createtsv $DATA/q $DATA/r_$t"; tsvmode=raw ;;
    convertalis)             cmd="convertalis $DATA/q $DATA/t $DATA/r_aln_bt"; tsvmode=tsv-format ;;
    convertalis_full)        cmd="convertalis $DATA/q $DATA/t $DATA/r_aln_bt --format-output $FULL_FORMAT"; tsvmode=tsv-format ;;
    convertalis_inconsistent)
      # invalid input (identity larger than the alignment allows): the unsigned mismatch count of
      # the TSV wraps around, the parquet column must hold the same number
      "$PYTHON" "$HERE/make_inconsistent_aln.py" "$DATA/r_aln_bt" "$out/r" || { echo "FAIL  $t: could not write the test DB"; FAILED=1; continue; }
      cmd="convertalis $DATA/q $DATA/t $out/r --format-output $FULL_FORMAT"; tsvmode=tsv-format ;;
    *) echo "unknown test $t"; exit 1 ;;
  esac
  case $t in
    convertalis*) pq="--format-mode 6"; tsvflag="--format-mode 0" ;;
    *)            pq="--output-format 1"; tsvflag="" ;;
  esac
  # $cmd is "<module> <inputs...> [options]": the output path goes behind the inputs
  module=${cmd%% *}
  rest=${cmd#* }
  inputs=${rest%% --*}
  opts=""
  [ "$inputs" != "$rest" ] && opts="--${rest#* --}"
  run() { # run <binary> <output> <extra flags>
    "$1" $module $inputs "$2" $opts $3 --threads $THREADS -v 1 > "$2.log" 2>&1 || { echo "FAIL  $t: $1 $module failed, see $2.log"; FAILED=1; return 1; }
  }
  run "$NEW" "$out/new_parquet" "$pq --parquet-compression $CODEC" || continue
  if [ $tsvmode = raw ]; then
    # binary / multi line entries have no usable TSV form: compare with the database itself
    report $t "mmparquet vs raw DB" "$PYTHON" "$HERE/check_rawdb.py" $t "$DATA/q" "$DATA/r_$t" "$out/new_parquet"
  else
    run "${REF:-$NEW}" "$out/out.tsv" "$tsvflag" || continue
    report $t "mmparquet vs TSV" "$PYTHON" "$HERE/compare.py" $tsvmode "$out/out.tsv" "$out/new_parquet"
  fi
  if [ -n "$REF" ]; then
    run "$REF" "$out/ref_parquet" "$pq --parquet-compression $CODEC" || continue
    vs="mmparquet vs carquet"
    # the reference writes mismatch as a signed number: it cannot match on this input
    [ $t = convertalis_inconsistent ] && vs="carquet vs mmparquet (reference has a signed mismatch column)"
    report $t "$vs" "$PYTHON" "$HERE/compare.py" parquet "$out/ref_parquet" "$out/new_parquet"
    if [ $tsvmode != raw ]; then
      report $t "carquet vs TSV" "$PYTHON" "$HERE/compare.py" $tsvmode "$out/out.tsv" "$out/ref_parquet"
    fi
  fi
  if [ "${KEEP:-0}" != 1 ]; then
    rm -rf "$out"
  fi
done
[ $FAILED = 0 ] && echo "ALL CORRECT" || echo "FAILURES"
exit $FAILED
