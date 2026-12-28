#!/bin/bash
# Benchmark, profile and sanitizer run of the parquet output of createtsv and convertalis (Linux).
#
# Builds MMseqs2 on this node (new writer from the working tree, reference writer from
# $REF_COMMIT, an ASan/UBSan build of the working tree), creates the test data, and compares TSV
# output, parquet output of the reference (carquet) and parquet output of the new writer
# (mmparquet) on run time and memory. Everything needed to analyse the run on another machine
# is written as text into the output folder.
#
# usage: bench_profile_linux.sh <output dir>
#
# env:
#   STEPS        steps to run, default "build data bench profile asan correctness summary"
#   WORK         build trees and scratch output (large, default <output dir>.work)
#   DATA         test databases (default $WORK/data, about 20 GB + about 6 GB per benchmark GB)
#   SIZES        benchmark sizes in GB (default "1 2 5 10")
#   WORKLOADS    default "createtsv_aln createtsv_clu createtsv_pref convertalis"
#   THREADS      default: all cores
#   REPEAT       benchmark repeats per method (default 5, the methods alternate)
#   PREFIX       command prefix of every measured run, e.g. "taskset -c 0-15" or "numactl -N 0 -m 0"
#   CODEC        --parquet-compression (default 1 = zstd)
#   PROFILE_SIZE size in GB of the profiled runs (default: second entry of SIZES, else the first)
#   PERF_FREQ    perf sampling frequency (default 499)
#   KEEP_PERF_DATA  1 keeps the raw perf.data files and copies the binaries (default 0: text only)
#   ASAN_MB      size in MB of the databases of the ASan run (default 20: the sanitizer build is
#                not optimised and about 100 times slower; they are created in $WORK/data_asan)
#   REF_COMMIT   commit of the reference (carquet) writer (default fe79c711)
#   NEW_BIN, REF_BIN, ASAN_BIN   use existing binaries instead of building
#   JOBS         build jobs (default: all cores)
#   PYTHON       python with duckdb and numpy for the "correctness" step (skipped if missing)
#
# Output folder:
#   summary.md             tables: time, CPU, memory, output size, paired statistics, top symbols
#   system.txt             machine, compiler, perf and build settings
#   source/                commit, status, diff against the reference and copies of the writer sources
#   bench/                 results.txt (best/median), results.txt.runs (every run), log
#   profile/<workload>/    per method: time -v output, mmseqs log, worker finish times, perf stat,
#                          perf report (flat, inclusive, call chains), annotated hot code,
#                          folded stacks
#   asan/                  one log per database type, sanitizer reports, summary.txt
#   correctness/           results.txt of run_correctness.sh (if python with duckdb is available)
#   build/                 cmake and compiler logs
set -u
if [ $# -lt 1 ]; then
  sed -n '2,38p' "$0"
  exit 1
fi
mkdir -p "$1"
OUT="$(cd "$1" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$(cd "$HERE/../.." && pwd)"
STEPS=${STEPS:-"build data bench profile asan correctness summary"}
WORK=${WORK:-$OUT.work}
DATA=${DATA:-$WORK/data}
SIZES=${SIZES:-"1 2 5 10"}
WORKLOADS=${WORKLOADS:-"createtsv_aln createtsv_clu createtsv_pref convertalis"}
THREADS=${THREADS:-$(getconf _NPROCESSORS_ONLN)}
REPEAT=${REPEAT:-5}
PREFIX=${PREFIX:-}
CODEC=${CODEC:-1}
PERF_FREQ=${PERF_FREQ:-499}
KEEP_PERF_DATA=${KEEP_PERF_DATA:-0}
REF_COMMIT=${REF_COMMIT:-fe79c711}
ASAN_MB=${ASAN_MB:-20}
ASAN_DATA=$WORK/data_asan
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN)}
PYTHON=${PYTHON:-python3}
set -- $SIZES
PROFILE_SIZE=${PROFILE_SIZE:-${2:-$1}}
NEW_BIN=${NEW_BIN:-$WORK/build_new/src/mmseqs}
REF_BIN=${REF_BIN:-$WORK/build_ref/src/mmseqs}
ASAN_BIN=${ASAN_BIN:-$WORK/build_asan/src/mmseqs}
mkdir -p "$WORK" "$OUT/build" "$OUT/bench" "$OUT/profile" "$OUT/asan" "$OUT/source"

has_step() { case " $STEPS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
say() { echo "[$(date +%H:%M:%S)] $*"; }

# ---------------------------------------------------------------- system and source state
{
  echo "date: $(date)"; echo "host: $(hostname)"; echo "kernel: $(uname -a)"
  echo "threads: $THREADS  repeat: $REPEAT  sizes: $SIZES  prefix: ${PREFIX:-none}  codec: $CODEC"
  echo "profile size: $PROFILE_SIZE GB  perf frequency: $PERF_FREQ"
  echo; echo "== lscpu"; lscpu 2>/dev/null
  echo; echo "== cpu max frequencies (cpu:MHz)"
  for d in /sys/devices/system/cpu/cpu[0-9]*; do
    [ -r "$d/cpufreq/cpuinfo_max_freq" ] && printf "%s:%d " "${d##*cpu}" $(($(cat "$d/cpufreq/cpuinfo_max_freq") / 1000))
  done; echo
  echo "governor: $(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null)"
  echo; echo "== numa"; numactl -H 2>/dev/null || echo "numactl not available"
  echo; echo "== memory"; free -m
  echo; echo "== load"; uptime
  echo; echo "== disk of work dir"; df -h "$WORK"; findmnt -T "$WORK" 2>/dev/null
  echo; echo "== compiler"; ${CXX:-c++} --version 2>&1 | head -2; cmake --version | head -1
  echo; echo "== perf"; perf --version 2>&1; echo "perf_event_paranoid: $(cat /proc/sys/kernel/perf_event_paranoid 2>/dev/null)"
  echo; echo "== transparent hugepages: $(cat /sys/kernel/mm/transparent_hugepage/enabled 2>/dev/null)"
} > "$OUT/system.txt" 2>&1

{
  echo "HEAD: $(git -C "$SRC" rev-parse HEAD 2>&1)"
  echo "branch: $(git -C "$SRC" rev-parse --abbrev-ref HEAD 2>&1)"
  echo "reference commit: $REF_COMMIT"
  echo; git -C "$SRC" status --short -uno 2>&1
} > "$OUT/source/git.txt"
git -C "$SRC" diff "$REF_COMMIT" -- CMakeLists.txt src/CMakeLists.txt src/commons src/util/createtsv.cpp src/util/convertalignments.cpp \
  > "$OUT/source/diff_against_reference.patch" 2>/dev/null
for f in src/commons/mmparquet.h src/commons/mmparquet.cpp src/commons/ParquetDBWriter.h src/commons/ParquetDBWriter.cpp \
         src/util/createtsv.cpp src/util/convertalignments.cpp; do
  [ -f "$SRC/$f" ] && cp "$SRC/$f" "$OUT/source/"
done

# ---------------------------------------------------------------- build
build() { # build <name> <source dir> <cmake args...>
  local name=$1 src=$2
  shift 2
  say "building $name"
  if ! { cmake -S "$src" -B "$WORK/build_$name" "$@" > "$OUT/build/$name.cmake.log" 2>&1 &&
         cmake --build "$WORK/build_$name" --target mmseqs -j "$JOBS" > "$OUT/build/$name.make.log" 2>&1; }; then
    say "build of $name failed, see $OUT/build/$name.*.log"
    exit 1
  fi
  grep -E "CMAKE_BUILD_TYPE|CMAKE_CXX_FLAGS|CMAKE_C_FLAGS|CMAKE_CXX_COMPILER:|HAVE_[A-Z0-9_]*:BOOL=1|NATIVE_ARCH" \
    "$WORK/build_$name/CMakeCache.txt" > "$OUT/build/$name.settings.txt"
}
if has_step build; then
  # -g and frame pointers in both benchmark binaries: perf needs them, and both get the same flags
  FLAGS="-g -fno-omit-frame-pointer"
  if [ "$NEW_BIN" = "$WORK/build_new/src/mmseqs" ]; then
    build new "$SRC" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="$FLAGS" -DCMAKE_C_FLAGS="$FLAGS"
  fi
  if [ "$REF_BIN" = "$WORK/build_ref/src/mmseqs" ]; then
    if [ ! -d "$WORK/ref_src" ]; then
      git -C "$SRC" worktree add --detach "$WORK/ref_src" "$REF_COMMIT" > "$OUT/build/ref.worktree.log" 2>&1 ||
        { say "cannot check out $REF_COMMIT (set REF_COMMIT or REF_BIN), see $OUT/build/ref.worktree.log"; exit 1; }
    fi
    build ref "$WORK/ref_src" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="$FLAGS" -DCMAKE_C_FLAGS="$FLAGS"
  fi
  if has_step asan && [ "$ASAN_BIN" = "$WORK/build_asan/src/mmseqs" ]; then
    build asan "$SRC" -DCMAKE_BUILD_TYPE=ASan -DHAVE_SANITIZER=1
  fi
fi
for b in "$NEW_BIN" "$REF_BIN"; do
  [ -x "$b" ] || { say "missing binary $b (run the build step or set NEW_BIN / REF_BIN)"; exit 1; }
done
echo "new: $("$NEW_BIN" version 2>&1 | head -1)  reference: $("$REF_BIN" version 2>&1 | head -1)" >> "$OUT/system.txt"

# ---------------------------------------------------------------- data
if has_step data; then
  sets=""
  has_step correctness && sets="correctness"
  { has_step bench || has_step profile; } && sets="$sets bench"
  need="$SIZES"
  case " $SIZES " in *" $PROFILE_SIZE "*) ;; *) need="$need $PROFILE_SIZE" ;; esac
  say "creating test data in $DATA ($sets)"
  BENCH_SIZES="$need" "$HERE/make_testdata.sh" "$NEW_BIN" "$DATA" $sets > "$OUT/build/testdata.log" 2>&1 ||
    { say "test data failed, see $OUT/build/testdata.log"; exit 1; }
fi
if has_step asan && [ ! -f "$ASAN_DATA/r_msa.dbtype" ]; then
  # small copies of every database type: the sanitizer build is far too slow for the 1 GB set
  say "creating ASan test data in $ASAN_DATA ($ASAN_MB MB per database)"
  SIZE_BYTES=$((ASAN_MB * 1000000)) NUM_QUERIES=$((ASAN_MB * 1500)) NUM_TARGETS=$((ASAN_MB * 500)) NUM_BIG=$((ASAN_MB * 20000)) \
    NUM_NUCL=$((ASAN_MB * 450)) "$HERE/make_testdata.sh" "$NEW_BIN" "$ASAN_DATA" correctness > "$OUT/build/testdata_asan.log" 2>&1 ||
    { say "ASan test data failed, see $OUT/build/testdata_asan.log"; exit 1; }
fi

# ---------------------------------------------------------------- benchmark
if has_step bench; then
  say "benchmark: sizes $SIZES, $REPEAT repeats, $THREADS threads"
  PREFIX="$PREFIX" THREADS="$THREADS" REPEAT="$REPEAT" SIZES="$SIZES" WORKLOADS="$WORKLOADS" CODEC="$CODEC" \
    "$HERE/run_bench.sh" "$DATA" "$WORK/bench" "$NEW_BIN" "$REF_BIN" "$OUT/bench/results.txt" > "$OUT/bench/log.txt" 2>&1
fi

# ---------------------------------------------------------------- profile
workload() { # sets module, in, pq, tsv for <workload> <size>
  case $1 in
    createtsv_aln)  module=createtsv;   in="$DATA/q $DATA/t $DATA/r_aln_bt_${2}g";    pq="--output-format 1"; tsv="" ;;
    createtsv_pref) module=createtsv;   in="$DATA/q $DATA/t $DATA/r_pref_${2}g";      pq="--output-format 1"; tsv="" ;;
    createtsv_clu)  module=createtsv;   in="$DATA/big $DATA/big $DATA/r_clu_${2}g";   pq="--output-format 1"; tsv="" ;;
    convertalis)    module=convertalis; in="$DATA/q $DATA/t $DATA/r_aln_bt_${2}g";    pq="--format-mode 6";   tsv="--format-mode 0" ;;
    *) say "unknown workload $1"; exit 1 ;;
  esac
}
fold_stacks() { # perf script output -> "frame;frame;frame count", root first
  awk '
    /^[^ \t]/ { next }
    /^[ \t]*$/ { if (stack != "") count[stack]++; stack = ""; next }
    { line = $0; sub(/^[ \t]+[0-9a-f]+[ \t]+/, "", line); sub(/[ \t]+\([^()]*\)[ \t]*$/, "", line); sub(/\+0x[0-9a-f]+$/, "", line)
      stack = (stack == "") ? line : line ";" stack }
    END { if (stack != "") count[stack]++; for (s in count) print count[s] "\t" s }' | LC_ALL=C sort -rn | head -20000
}
if has_step profile; then
  PERF=0
  if perf stat -o /dev/null true > /dev/null 2>&1; then
    PERF=1
  else
    say "perf is not usable here (perf_event_paranoid $(cat /proc/sys/kernel/perf_event_paranoid 2>/dev/null)): only time, logs and worker finish times are recorded"
    echo "perf not usable: $(perf stat -o /dev/null true 2>&1 | head -3)" > "$OUT/profile/NO_PERF.txt"
  fi
  for w in $WORKLOADS; do
    workload "$w" "$PROFILE_SIZE"
    P="$OUT/profile/$w"
    mkdir -p "$P"
    for f in $in; do cat "$f" "$f.index" > /dev/null 2>&1; [ -f "${f}_h" ] && cat "${f}_h" "${f}_h.index" > /dev/null; done
    for m in tsv carquet mmparquet; do
      case $m in
        tsv)       bin=$NEW_BIN; flags="$tsv" ;;
        carquet)   bin=$REF_BIN; flags="$pq --parquet-compression $CODEC" ;;
        mmparquet) bin=$NEW_BIN; flags="$pq --parquet-compression $CODEC" ;;
      esac
      out="$WORK/profile_out"
      run() { rm -rf "$out" "$out.index" "$out.dbtype"; "$@" $PREFIX "$bin" $module $in "$out" $flags --threads "$THREADS" -v 3; }
      say "profile $w $m"
      # 1. plain run: time -v, mmseqs log, when every worker finished its file
      start=$(date +%s.%N)
      run /usr/bin/time -v -o "$P/$m.time.txt" > "$P/$m.log.txt" 2>&1
      end=$(date +%s.%N)
      {
        echo "wall seconds: $(echo "$end $start" | awk '{printf "%.2f", $1 - $2}')"
        echo "finish time of every output file in seconds after start, size in MB (parquet: one file per worker):"
        [ -d "$out" ] && stat -c '%.3Y %s %n' "$out"/* 2>/dev/null |
          awk -v s="$start" '{n = split($3, p, "/"); printf "%8.2f %8.1f %s\n", $1 - s, $2 / 1048576, p[n]}'
      } > "$P/$m.workers.txt"
      if [ $PERF = 1 ]; then
        # 2. counters
        run perf stat -d -o "$P/$m.perf_stat.txt" > /dev/null 2>&1
        # 3. samples with call chains
        run perf record -F "$PERF_FREQ" -g -o "$WORK/perf_${w}_$m.data" > "$P/$m.perf_record.log" 2>&1
        D="$WORK/perf_${w}_$m.data"
        perf report -i "$D" --stdio --no-children --sort dso,symbol -g none --percent-limit 0.1 > "$P/$m.perf_flat.txt" 2> /dev/null
        perf report -i "$D" --stdio --children --sort symbol -g none --percent-limit 0.5 > "$P/$m.perf_inclusive.txt" 2> /dev/null
        perf report -i "$D" --stdio --no-children --sort symbol -g caller,0.5,callee --percent-limit 1 > "$P/$m.perf_callchains.txt" 2> /dev/null
        perf report -i "$D" --stdio --no-children --sort tid -g none > "$P/$m.perf_threads.txt" 2>&1
        perf script -i "$D" -F ip,sym,dso 2> /dev/null | fold_stacks | gzip > "$P/$m.folded_stacks.txt.gz"
        # 4. annotated code (source lines and instructions with sample shares) of the mmseqs binary
        timeout 3600 perf annotate -i "$D" --stdio -l -d "$(basename "$bin")" 2> /dev/null | gzip > "$P/$m.perf_annotate.txt.gz"
        if [ "$KEEP_PERF_DATA" = 1 ]; then
          mkdir -p "$OUT/profile/raw"
          mv "$D" "$OUT/profile/raw/"
        else
          rm -f "$D"
        fi
      fi
      rm -rf "$out" "$out.index" "$out.dbtype"
    done
  done
  if [ "$KEEP_PERF_DATA" = 1 ] && [ $PERF = 1 ]; then
    cp "$NEW_BIN" "$OUT/profile/raw/mmseqs_new"
    cp "$REF_BIN" "$OUT/profile/raw/mmseqs_ref"
  fi
fi

# ---------------------------------------------------------------- ASan / UBSan
FULL_FORMAT="query,target,evalue,gapopen,pident,fident,nident,qstart,qend,qlen,tstart,tend,tlen,alnlen,raw,bits,cigar,qseq,tseq,qheader,theader,qaln,taln,qframe,tframe,mismatch,qcov,tcov,ppos"
if has_step asan; then
  [ -x "$ASAN_BIN" ] || { say "missing binary $ASAN_BIN (run the build step or set ASAN_BIN)"; exit 1; }
  : > "$OUT/asan/summary.txt"
  for t in aln aln_bt aln_tax pref clu tax tax_lin tax_agg seq_aa seq_nucl profile msa convertalis convertalis_full; do
    flags="--output-format 1"
    case $t in
      aln|aln_bt|aln_tax|pref) cmd="createtsv $ASAN_DATA/q $ASAN_DATA/t $ASAN_DATA/r_$t" ;;
      clu)                     cmd="createtsv $ASAN_DATA/big $ASAN_DATA/big $ASAN_DATA/r_clu" ;;
      tax|tax_lin|tax_agg)     cmd="createtsv $ASAN_DATA/big $ASAN_DATA/r_$t" ;;
      seq_aa|seq_nucl)         cmd="createtsv $ASAN_DATA/$t $ASAN_DATA/$t" ;;
      profile|msa)             cmd="createtsv $ASAN_DATA/q $ASAN_DATA/r_$t" ;;
      convertalis)             cmd="convertalis $ASAN_DATA/q $ASAN_DATA/t $ASAN_DATA/r_aln_bt"; flags="--format-mode 6" ;;
      convertalis_full)        cmd="convertalis $ASAN_DATA/q $ASAN_DATA/t $ASAN_DATA/r_aln_bt"; flags="--format-mode 6 --format-output $FULL_FORMAT" ;;
    esac
    say "asan $t"
    out="$WORK/asan_out"
    rm -rf "$out" "$out.index" "$out.dbtype"
    ASAN_OPTIONS="log_path=$OUT/asan/$t.asan:abort_on_error=0:detect_leaks=1" \
    UBSAN_OPTIONS="log_path=$OUT/asan/$t.ubsan:print_stacktrace=1" \
      /usr/bin/time -v -o "$OUT/asan/$t.time.txt" "$ASAN_BIN" $cmd "$out" $flags --parquet-compression "$CODEC" --threads "$THREADS" -v 3 \
      > "$OUT/asan/$t.log.txt" 2>&1
    rc=$?
    reports=$(ls "$OUT/asan/$t".asan.* "$OUT/asan/$t".ubsan.* 2> /dev/null | wc -l)
    files=$(ls "$out" 2> /dev/null | wc -l)
    echo "$t exit_code $rc sanitizer_reports $reports output_files $files" | tee -a "$OUT/asan/summary.txt"
    rm -rf "$out" "$out.index" "$out.dbtype"
  done
fi

# ---------------------------------------------------------------- correctness
if has_step correctness; then
  if "$PYTHON" -c "import duckdb, numpy" 2> /dev/null; then
    say "correctness"
    mkdir -p "$OUT/correctness"
    PYTHON="$PYTHON" THREADS="$THREADS" CODEC="$CODEC" "$HERE/run_correctness.sh" "$DATA" "$WORK/correct" "$NEW_BIN" "$REF_BIN" \
      > "$OUT/correctness/results.txt" 2>&1
    tail -1 "$OUT/correctness/results.txt"
  else
    say "correctness skipped: $PYTHON has no duckdb and numpy (pip install duckdb numpy)"
  fi
fi

# ---------------------------------------------------------------- summary
if has_step summary; then
  S="$OUT/summary.md"
  {
    echo "# Parquet output benchmark: TSV, carquet (reference), mmparquet (new)"
    echo
    echo "- host: $(hostname), $(uname -m), $(grep -m1 'Model name' "$OUT/system.txt" | sed 's/.*: *//')"
    echo "- threads $THREADS, repeats $REPEAT, prefix \"${PREFIX:-none}\", codec $CODEC, date $(date +%F)"
    echo "- source: $(sed -n '1,3p' "$OUT/source/git.txt" | tr '\n' ' ')"
    echo
    if [ -s "$OUT/bench/results.txt" ]; then
      echo "## Run time and memory"
      echo
      echo "Wall time in seconds (best and median of the repeats), CPU seconds, peak resident memory, output size."
      echo "The percentages compare mmparquet with carquet (negative: mmparquet is lower)."
      echo
      echo "| workload | GB | TSV best | carquet best | mmparquet best | best % | carquet median | mmparquet median | median % | CPU c / m | CPU % | peak MB TSV / c / m | peak % | out MB c / m |"
      echo "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
      awk '{k = $1 " " $2; b[k, $3] = $4; c[k, $3] = $6; p[k, $3] = $8; o[k, $3] = $10; d[k, $3] = $13; if (!(k in seen)) { seen[k] = 1; ord[++n] = k }}
        function pct(a, r) { return r > 0 ? sprintf("%+.1f%%", (a / r - 1) * 100) : "-" }
        END { for (i = 1; i <= n; i++) { k = ord[i]; split(k, a, " ")
          printf "| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s / %s | %s | %s / %s / %s | %s | %s / %s |\n", a[1], a[2],
            b[k, "tsv"], b[k, "carquet"], b[k, "mmparquet"], pct(b[k, "mmparquet"], b[k, "carquet"]),
            d[k, "carquet"], d[k, "mmparquet"], pct(d[k, "mmparquet"], d[k, "carquet"]),
            c[k, "carquet"], c[k, "mmparquet"], pct(c[k, "mmparquet"], c[k, "carquet"]),
            p[k, "tsv"], p[k, "carquet"], p[k, "mmparquet"], pct(p[k, "mmparquet"], p[k, "carquet"]), o[k, "carquet"], o[k, "mmparquet"] } }' "$OUT/bench/results.txt"
      echo
      echo "## Paired repeats (repeat i of mmparquet against repeat i of carquet)"
      echo
      echo "| workload | GB | mean wall % | mean CPU % | repeats with mmparquet <= carquet | wall of every repeat, carquet/mmparquet |"
      echo "|---|---|---|---|---|---|"
      awk '{k = $1 " " $2; r = $4; if ($3 == "carquet") { cw[k, r] = $5; cc[k, r] = $8 }
            if ($3 == "mmparquet") { mw[k, r] = $5; mc[k, r] = $8; if (!(k in seen)) { seen[k] = 1; ord[++n] = k }; if (r > R) R = r }}
        END { for (i = 1; i <= n; i++) { k = ord[i]; split(k, a, " "); w = 0; c = 0; le = 0; cnt = 0; line = ""
          for (r = 1; r <= R; r++) if (cw[k, r] > 0 && mw[k, r] > 0) { cnt++; w += mw[k, r] / cw[k, r] - 1; if (cc[k, r] > 0) c += mc[k, r] / cc[k, r] - 1
            if (mw[k, r] <= cw[k, r]) le++; line = line " " cw[k, r] "/" mw[k, r] }
          if (cnt > 0) printf "| %s | %s | %+.1f%% | %+.1f%% | %d of %d |%s |\n", a[1], a[2], w / cnt * 100, c / cnt * 100, le, cnt, line } }' "$OUT/bench/results.txt.runs"
      echo
    fi
    if ls "$OUT"/profile/*/mmparquet.time.txt > /dev/null 2>&1; then
      echo "## Profiled runs ($PROFILE_SIZE GB)"
      echo
      for P in "$OUT"/profile/*/; do
        [ -f "$P/mmparquet.time.txt" ] || continue
        echo "### $(basename "$P")"
        echo
        echo '```'
        for m in tsv carquet mmparquet; do
          [ -f "$P/$m.time.txt" ] || continue
          awk -v m="$m" '/User time/ {u = $NF} /System time/ {s = $NF} /Elapsed/ {e = $NF} /Maximum resident/ {r = $NF / 1024}
            /Minor/ {mi = $NF} /Voluntary/ {v = $NF} /Involuntary/ {iv = $NF}
            END {printf "%-10s wall %s user %.1f s sys %.1f s peak %.0f MB minor faults %d ctx switches %d / %d\n", m, e, u, s, r, mi, v, iv}' "$P/$m.time.txt"
          awk -v m="$m" 'NR > 2 && NF >= 2 {n++; if (min == "" || $1 < min) min = $1; if ($1 > max) max = $1}
            END {if (n > 1) printf "%-10s %d output files, first finished after %.2f s, last after %.2f s\n", m, n, min, max}' "$P/$m.workers.txt"
          grep -a "Seconds per parquet file" "$P/$m.log.txt" 2> /dev/null | sed "s/^/$m  /"
          [ -f "$P/$m.perf_stat.txt" ] && grep -E "instructions|cycles|cache-misses|branch-misses|LLC-load-misses|L1-dcache-load-misses" "$P/$m.perf_stat.txt" | sed "s/^/$m  /"
        done
        echo '```'
        echo
        for m in carquet mmparquet; do
          [ -s "$P/$m.perf_flat.txt" ] || continue
          echo "Top symbols, $m (self time):"
          echo
          echo '```'
          grep -v "^#" "$P/$m.perf_flat.txt" | grep "%" | head -25 | cut -c1-200
          echo '```'
          echo
        done
      done
      [ -f "$OUT/profile/NO_PERF.txt" ] && { echo "perf was not usable on this node: $(cat "$OUT/profile/NO_PERF.txt")"; echo; }
    fi
    if [ -s "$OUT/asan/summary.txt" ]; then
      echo "## ASan / UBSan (new writer, $ASAN_MB MB per database type)"
      echo
      echo '```'
      cat "$OUT/asan/summary.txt"
      echo '```'
      echo
    fi
    if [ -s "$OUT/correctness/results.txt" ]; then
      echo "## Correctness"
      echo
      echo '```'
      awk '{c[$1]++} END {for (k in c) printf "%s %d\n", k, c[k]}' "$OUT/correctness/results.txt"
      grep -E "^(FAIL|NOTE)" "$OUT/correctness/results.txt"
      echo '```'
    fi
  } > "$S"
  say "summary: $S"
fi
say "done: $OUT ($(du -sh "$OUT" | cut -f1)); the work dir $WORK is not needed for the analysis"
