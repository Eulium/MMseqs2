#!/bin/bash
# Benchmark, profile and sanitizer run of the parquet output of createtsv and convertalis (macOS,
# Apple silicon or Intel). Counterpart of bench_profile_linux.sh, same output folder layout.
#
# Builds MMseqs2 on this machine (new writer from the working tree, reference writer from
# $REF_COMMIT, an ASan/UBSan build of the working tree), creates the test data, and compares TSV
# output, parquet output of the reference (carquet) and parquet output of the new writer
# (mmparquet) on run time and memory. Profiles are taken with "sample" (always) and with
# "xctrace" (XCTRACE=1, needs Xcode). Everything is written as text into the output folder.
#
# Needs: Xcode command line tools, cmake and libomp (brew install cmake libomp), or CC and CXX
# set to a compiler with OpenMP.
#
# usage: bench_profile_macos.sh <output dir>
#
# env:
#   STEPS        steps to run, default "build data bench profile asan correctness summary"
#   WORK         build trees and scratch output (large, default <output dir>.work)
#   DATA         test databases (default $WORK/data, about 20 GB + about 6 GB per benchmark GB)
#   SIZES        benchmark sizes in GB (default "1 2 5 10")
#   WORKLOADS    default "createtsv_aln createtsv_clu createtsv_pref convertalis"
#   THREADS      default: number of performance cores (runs cannot be pinned on macOS)
#   REPEAT       benchmark repeats per method (default 5, the methods alternate)
#   CODEC        --parquet-compression (default 1 = zstd)
#   PROFILE_SIZE size in GB of the profiled runs (default: second entry of SIZES, else the first)
#   SAMPLE_MS    sampling interval of "sample" in milliseconds (default 1)
#   XCTRACE      1 also records an Instruments Time Profiler trace per run (default 0)
#   ASAN_MB      size in MB of the databases of the ASan run (default 20: the sanitizer build is
#                not optimised and about 100 times slower; they are created in $WORK/data_asan)
#   REF_COMMIT   commit of the reference (carquet) writer (default fe79c711)
#   NEW_BIN, REF_BIN, ASAN_BIN   use existing binaries instead of building
#   CMAKE_ARGS   extra cmake arguments for all builds
#   JOBS         build jobs (default: all cores)
#   PYTHON       python with duckdb and numpy for the "correctness" step (skipped if missing)
#
# Output folder:
#   summary.md             tables: time, CPU, memory, output size, paired statistics, top symbols
#   system.txt             machine, compiler and build settings
#   source/                commit, status, diff against the reference and copies of the writer sources
#   bench/                 results.txt (best/median), results.txt.runs (every run), log
#   profile/<workload>/    per method: time -l output (with instructions and cycles on Apple
#                          silicon), mmseqs log, worker finish times, sample call tree,
#                          optional xctrace trace and its exported tables
#   asan/                  one log per database type, sanitizer reports, summary.txt
#   correctness/           results.txt of run_correctness.sh (if python with duckdb is available)
#   build/                 cmake and compiler logs
set -u
if [ $# -lt 1 ]; then
  sed -n '2,44p' "$0"
  exit 1
fi
if [ "$(uname)" != Darwin ]; then
  echo "this script is for macOS, use bench_profile_linux.sh on Linux"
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
PCORES=$(sysctl -n hw.perflevel0.logicalcpu 2> /dev/null || sysctl -n hw.ncpu)
THREADS=${THREADS:-$PCORES}
REPEAT=${REPEAT:-5}
CODEC=${CODEC:-1}
SAMPLE_MS=${SAMPLE_MS:-1}
XCTRACE=${XCTRACE:-0}
REF_COMMIT=${REF_COMMIT:-fe79c711}
ASAN_MB=${ASAN_MB:-20}
ASAN_DATA=$WORK/data_asan
JOBS=${JOBS:-$(sysctl -n hw.ncpu)}
PYTHON=${PYTHON:-python3}
CMAKE_ARGS=${CMAKE_ARGS:-}
set -- $SIZES
PROFILE_SIZE=${PROFILE_SIZE:-${2:-$1}}
NEW_BIN=${NEW_BIN:-$WORK/build_new/src/mmseqs}
REF_BIN=${REF_BIN:-$WORK/build_ref/src/mmseqs}
ASAN_BIN=${ASAN_BIN:-$WORK/build_asan/src/mmseqs}
mkdir -p "$WORK" "$OUT/build" "$OUT/bench" "$OUT/profile" "$OUT/asan" "$OUT/source"

has_step() { case " $STEPS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
say() { echo "[$(date +%H:%M:%S)] $*"; }
now() { perl -MTime::HiRes=time -e 'printf "%.3f\n", time'; }
count() { echo $(($(ls "$@" 2> /dev/null | wc -l))); }
# finish time (seconds after <start>) and size of every file in <dir>
finish_times() { # finish_times <start> <dir>
  perl -MTime::HiRes=stat -e '$s = shift; $d = shift; for $f (sort glob("$d/*")) { @t = stat($f);
    ($n = $f) =~ s{.*/}{}; printf "%8.2f %8.1f %s\n", $t[9] - $s, $t[7] / 1048576, $n }' "$1" "$2"
}

# ---------------------------------------------------------------- system and source state
{
  echo "date: $(date)"; echo "host: $(hostname)"; echo "kernel: $(uname -a)"
  echo "threads: $THREADS  repeat: $REPEAT  sizes: $SIZES  codec: $CODEC"
  echo "profile size: $PROFILE_SIZE GB  sample interval: $SAMPLE_MS ms  xctrace: $XCTRACE"
  echo; echo "== macOS"; sw_vers
  echo; echo "== hardware"; system_profiler SPHardwareDataType 2> /dev/null | grep -v -i "serial\|uuid\|udid"
  echo; echo "== cpu"; sysctl machdep.cpu.brand_string hw.ncpu hw.physicalcpu hw.logicalcpu hw.memsize hw.pagesize \
    hw.cachelinesize hw.l1dcachesize hw.l2cachesize 2> /dev/null
  sysctl hw.nperflevels hw.perflevel0.name hw.perflevel0.physicalcpu hw.perflevel0.l1dcachesize hw.perflevel0.l2cachesize \
    hw.perflevel1.name hw.perflevel1.physicalcpu hw.perflevel1.l1dcachesize hw.perflevel1.l2cachesize 2> /dev/null
  echo; echo "== cpu features"; sysctl -a 2> /dev/null | grep -E "^hw\.optional\.(arm\.FEAT|neon|avx|sse)" | tr '\n' ' '; echo
  echo; echo "== memory"; vm_stat; sysctl vm.swapusage
  echo; echo "== power"; pmset -g batt 2> /dev/null; pmset -g 2> /dev/null | grep -i "lowpowermode\|powermode"
  echo; echo "== load"; uptime
  echo; echo "== disk of work dir"; df -h "$WORK"
  echo; echo "== compiler"; ${CXX:-c++} --version 2>&1 | head -3; cmake --version | head -1
  echo "xcode: $(xcode-select -p 2>&1)  xctrace: $(xcrun xctrace version 2>&1 | head -1)"
} > "$OUT/system.txt" 2>&1

{
  echo "HEAD: $(git -C "$SRC" rev-parse HEAD 2>&1)"
  echo "branch: $(git -C "$SRC" rev-parse --abbrev-ref HEAD 2>&1)"
  echo "reference commit: $REF_COMMIT"
  echo; git -C "$SRC" status --short -uno 2>&1
} > "$OUT/source/git.txt"
git -C "$SRC" diff "$REF_COMMIT" -- CMakeLists.txt src/CMakeLists.txt src/commons src/util/createtsv.cpp src/util/convertalignments.cpp \
  > "$OUT/source/diff_against_reference.patch" 2> /dev/null
for f in src/commons/mmparquet.h src/commons/mmparquet.cpp src/commons/ParquetDBWriter.h src/commons/ParquetDBWriter.cpp \
         src/util/createtsv.cpp src/util/convertalignments.cpp; do
  [ -f "$SRC/$f" ] && cp "$SRC/$f" "$OUT/source/"
done

# ---------------------------------------------------------------- build
# Apple clang has no OpenMP runtime: use libomp of Homebrew unless the caller chose a compiler
OMP_ARGS=()
if [ -z "${CC:-}" ] && [ -z "${CXX:-}" ] && has_step build; then
  LIBOMP=$(brew --prefix libomp 2> /dev/null)
  if [ -n "$LIBOMP" ] && [ -f "$LIBOMP/lib/libomp.dylib" ]; then
    OMP_ARGS=(-DOpenMP_C_FLAGS="-Xpreprocessor -fopenmp -I$LIBOMP/include" -DOpenMP_C_LIB_NAMES=omp
              -DOpenMP_CXX_FLAGS="-Xpreprocessor -fopenmp -I$LIBOMP/include" -DOpenMP_CXX_LIB_NAMES=omp
              -DOpenMP_omp_LIBRARY="$LIBOMP/lib/libomp.dylib")
  else
    say "libomp not found: brew install cmake libomp (or set CC and CXX to a compiler with OpenMP)"
    exit 1
  fi
fi
build() { # build <name> <source dir> <cmake args...>
  local name=$1 src=$2
  shift 2
  say "building $name"
  if ! { cmake -S "$src" -B "$WORK/build_$name" "$@" ${OMP_ARGS[@]+"${OMP_ARGS[@]}"} $CMAKE_ARGS > "$OUT/build/$name.cmake.log" 2>&1 &&
         cmake --build "$WORK/build_$name" --target mmseqs -j "$JOBS" > "$OUT/build/$name.make.log" 2>&1; }; then
    say "build of $name failed, see $OUT/build/$name.*.log"
    exit 1
  fi
  grep -E "CMAKE_BUILD_TYPE|CMAKE_CXX_FLAGS|CMAKE_C_FLAGS|CMAKE_CXX_COMPILER:|HAVE_[A-Z0-9_]*:BOOL=1|NATIVE_ARCH|OpenMP_" \
    "$WORK/build_$name/CMakeCache.txt" > "$OUT/build/$name.settings.txt"
}
if has_step build; then
  # -g and frame pointers in both benchmark binaries: the profilers need them, both get the same flags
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
  THREADS="$THREADS" REPEAT="$REPEAT" SIZES="$SIZES" WORKLOADS="$WORKLOADS" CODEC="$CODEC" \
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
if has_step profile; then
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
      clean() { rm -rf "$out" "$out.index" "$out.dbtype"; }
      say "profile $w $m"
      # 1. plain run: time -l (on Apple silicon with instructions retired and cycles), mmseqs log,
      #    and when every worker finished its file
      clean
      start=$(now)
      /usr/bin/time -l -o "$P/$m.time.txt" "$bin" $module $in "$out" $flags --threads "$THREADS" -v 3 > "$P/$m.log.txt" 2>&1
      end=$(now)
      {
        echo "wall seconds: $(echo "$end $start" | awk '{printf "%.2f", $1 - $2}')"
        echo "finish time of every output file in seconds after start, size in MB (parquet: one file per worker):"
        [ -d "$out" ] && finish_times "$start" "$out"
      } > "$P/$m.workers.txt"
      # 2. sample: call tree of all threads over the whole run
      clean
      "$bin" $module $in "$out" $flags --threads "$THREADS" -v 1 > /dev/null 2>&1 &
      pid=$!
      sample "$pid" 36000 "$SAMPLE_MS" -mayDie -file "$P/$m.sample.txt" > "$P/$m.sample.log" 2>&1 &
      spid=$!
      wait "$pid"
      # sample ends with the process; do not wait forever if it does not
      i=0
      while kill -0 "$spid" 2> /dev/null && [ $i -lt 120 ]; do sleep 1; i=$((i + 1)); done
      kill -INT "$spid" 2> /dev/null
      wait "$spid" 2> /dev/null
      [ -s "$P/$m.sample.txt" ] || say "sample wrote no report for $w $m, see $P/$m.sample.log"
      # 3. optional: Instruments Time Profiler
      if [ "$XCTRACE" = 1 ]; then
        clean
        rm -rf "$P/$m.trace"
        if xcrun xctrace record --template 'Time Profiler' --output "$P/$m.trace" --launch -- \
             "$bin" $module $in "$out" $flags --threads "$THREADS" -v 1 > "$P/$m.xctrace.log" 2>&1; then
          xcrun xctrace export --input "$P/$m.trace" --toc > "$P/$m.xctrace_toc.xml" 2>> "$P/$m.xctrace.log"
          xcrun xctrace export --input "$P/$m.trace" --xpath '/trace-toc/run[@number="1"]/data/table[@schema="time-profile"]' 2>> "$P/$m.xctrace.log" |
            gzip > "$P/$m.xctrace_time_profile.xml.gz"
        else
          say "xctrace failed for $w $m, see $P/$m.xctrace.log"
        fi
      fi
      clean
    done
  done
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
    # the leak checker is not available with Apple clang
    ASAN_OPTIONS="log_path=$OUT/asan/$t.asan:abort_on_error=0:detect_leaks=0" \
    UBSAN_OPTIONS="log_path=$OUT/asan/$t.ubsan:print_stacktrace=1" \
      /usr/bin/time -l -o "$OUT/asan/$t.time.txt" "$ASAN_BIN" $cmd "$out" $flags --parquet-compression "$CODEC" --threads "$THREADS" -v 3 \
      > "$OUT/asan/$t.log.txt" 2>&1
    rc=$?
    reports=$(count "$OUT/asan/$t".asan.* "$OUT/asan/$t".ubsan.*)
    files=$(count "$out")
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
    echo "- host: $(hostname), $(uname -m), $(sysctl -n machdep.cpu.brand_string 2> /dev/null), macOS $(sw_vers -productVersion)"
    echo "- threads $THREADS (not pinned), repeats $REPEAT, codec $CODEC, date $(date +%F)"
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
          awk -v m="$m" '/ real / {e = $1; u = $3; s = $5} /maximum resident set size/ {r = $1 / 1048576} /peak memory footprint/ {f = $1 / 1048576}
            /instructions retired/ {ins = $1} /cycles elapsed/ {cyc = $1} /page reclaims/ {pr = $1}
            / voluntary context switches/ {v = $1} /involuntary context switches/ {iv = $1}
            END {printf "%-10s wall %.2f s user %.1f s sys %.1f s peak rss %.0f MB footprint %.0f MB page reclaims %d ctx switches %d / %d\n", m, e, u, s, r, f, pr, v, iv
                 ipc = (cyc > 0) ? ins / cyc : 0
                 if (ins > 0) printf "%-10s instructions %.3e cycles %.3e instructions per cycle %.2f\n", m, ins, cyc, ipc}' "$P/$m.time.txt"
          awk -v m="$m" 'NR > 2 && NF >= 2 {n++; if (min == "" || $1 < min) min = $1; if ($1 > max) max = $1}
            END {if (n > 1) printf "%-10s %d output files, first finished after %.2f s, last after %.2f s\n", m, n, min, max}' "$P/$m.workers.txt"
          grep -a "Seconds per parquet file" "$P/$m.log.txt" 2> /dev/null | sed "s/^/$m  /"
        done
        echo '```'
        echo
        for m in carquet mmparquet; do
          [ -s "$P/$m.sample.txt" ] || continue
          echo "Top of stack, $m (samples, from sample):"
          echo
          echo '```'
          awk '/^Sort by top of stack/ {on = 1; next} /^Binary Images/ {on = 0} on && NF' "$P/$m.sample.txt" | head -30 | cut -c1-200
          echo '```'
          echo
        done
      done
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
