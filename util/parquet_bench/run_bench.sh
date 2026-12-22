#!/bin/bash
# Benchmark of createtsv and convertalis: TSV output, parquet output of the reference binary
# (carquet based writer) and parquet output of the new binary (mmparquet), on the "bench"
# databases of make_testdata.sh.
#
# usage: run_bench.sh <data dir> <work dir> <new mmseqs> <reference mmseqs> [results file]
# env:   SIZES ("1 2 5 10"), WORKLOADS ("createtsv_aln createtsv_clu createtsv_pref convertalis"),
#        THREADS (all cores), REPEAT (3), CODEC (--parquet-compression, default 1 = zstd),
#        METHODS ("tsv carquet mmparquet"), PREFIX (command prefix, e.g. "taskset -c 0-9" to pin
#        the runs to cores of one kind on machines with fast and slow cores)
#
# Every result line: workload, size in GB, method, wall seconds (best of $REPEAT, the median is
# appended at the end of the line), CPU seconds
# (user + system, smallest of the repeats), peak memory in MB (largest of the repeats, resident
# set size of the mmseqs process, this includes the memory mapped input), output size in MB.
# The repeats of the three methods alternate, so that other load on the machine hits all of them.
set -u
DATA=$1
WORK=$2
NEW=$3
REF=$4
RESULTS=${5:-$WORK/results.txt}
SIZES=${SIZES:-"1 2 5 10"}
WORKLOADS=${WORKLOADS:-"createtsv_aln createtsv_clu createtsv_pref convertalis"}
THREADS=${THREADS:-$(getconf _NPROCESSORS_ONLN)}
REPEAT=${REPEAT:-3}
CODEC=${CODEC:-1}
METHODS=${METHODS:-"tsv carquet mmparquet"}
PREFIX=${PREFIX:-}
mkdir -p "$WORK"
: > "$RESULTS"
: > "$RESULTS.runs" # every single run: workload size method repeat wall_s MB_peak MB_out cpu_s

if [ "$(uname)" = Darwin ]; then
  measure() { /usr/bin/time -l $PREFIX "$@" 2> "$WORK/time.txt" > /dev/null; }
  peak_mb() { awk '/maximum resident set size/ {printf "%.0f", $1 / 1048576}' "$WORK/time.txt"; }
  wall_s() { awk '/ real / {print $1}' "$WORK/time.txt"; }
  cpu_s() { awk '/ real / {print $3 + $5}' "$WORK/time.txt"; }
else
  measure() { /usr/bin/time -v $PREFIX "$@" 2> "$WORK/time.txt" > /dev/null; }
  peak_mb() { awk '/Maximum resident set size/ {printf "%.0f", $NF / 1024}' "$WORK/time.txt"; }
  wall_s() { awk '/Elapsed \(wall clock\)/ {n = split($NF, t, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + t[i]; print s}' "$WORK/time.txt"; }
  cpu_s() { awk '/User time|System time/ {c += $NF} END {print c}' "$WORK/time.txt"; }
fi
size_mb() { du -sk "$1" | awk '{printf "%.0f", $1 / 1024}'; }

for w in $WORKLOADS; do
  for s in $SIZES; do
    case $w in
      createtsv_aln)  module=createtsv;   in="$DATA/q $DATA/t $DATA/r_aln_bt_${s}g"; pq="--output-format 1"; tsv="" ;;
      createtsv_pref) module=createtsv;   in="$DATA/q $DATA/t $DATA/r_pref_${s}g";   pq="--output-format 1"; tsv="" ;;
      createtsv_clu)  module=createtsv;   in="$DATA/big $DATA/big $DATA/r_clu_${s}g"; pq="--output-format 1"; tsv="" ;;
      convertalis)    module=convertalis; in="$DATA/q $DATA/t $DATA/r_aln_bt_${s}g"; pq="--format-mode 6"; tsv="--format-mode 0" ;;
      *) echo "unknown workload $w"; exit 1 ;;
    esac
    # read the inputs once so that every run finds them in the page cache
    for f in $in; do cat "$f" "$f.index" > /dev/null 2>&1; [ -f "${f}_h" ] && cat "${f}_h" "${f}_h.index" > /dev/null; done
    for m in $METHODS; do : > "$WORK/$m.runs"; done
    for rep in $(seq "$REPEAT"); do
      for m in $METHODS; do
        out="$WORK/out_$m"
        rm -rf "$out"
        case $m in
          tsv)       measure "$NEW" $module $in "$out" $tsv --threads "$THREADS" -v 1 ;;
          carquet)   measure "$REF" $module $in "$out" $pq --parquet-compression "$CODEC" --threads "$THREADS" -v 1 ;;
          mmparquet) measure "$NEW" $module $in "$out" $pq --parquet-compression "$CODEC" --threads "$THREADS" -v 1 ;;
        esac
        echo "$(wall_s) $(peak_mb) $(size_mb "$out") $(cpu_s)" >> "$WORK/$m.runs"
        echo "$w $s $m $rep $(tail -1 "$WORK/$m.runs")" >> "$RESULTS.runs"
        rm -rf "$out" "$out.index" "$out.dbtype"
      done
    done
    for m in $METHODS; do
      LC_ALL=C sort -n "$WORK/$m.runs" | awk -v w="$w" -v s="$s" -v m="$m" '{a[NR] = $1} NR == 1 || $4 < c {c = $4} $2 > r {r = $2} {o = $3}
          END {printf "%s %s %s %.2f s %.0f cpu_s %d MB_peak %d MB_out median %.2f s\n", w, s, m, a[1], c, r, o, a[int((NR + 1) / 2)]}' | tee -a "$RESULTS"
    done
  done
done
