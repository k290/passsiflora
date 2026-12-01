#!/bin/bash
# The field-discriminant pre-test (src/nf_fdtest.h) on the polynomials that reach the stage in upstream's 31 test work units
# (docs/whitepaper.tex, Section "The field-discriminant pre-test").  Linux.
#   APP=<GetDecics_cpu> DATA=<upstream Test/dataFiles> bash fdtest_checks.sh
# 1. Runs APP on every work unit with NF_FDDUMP, which writes every polynomial that reaches the stage (APP must be built from
#    this tree; the release workflow's Linux CPU program is), and checks each output against its truth file.
# 2. Builds test_fdtest.cpp with build-linux.sh (PARI as there: give the PARI tree the application links, the bundled 2.8).
# 3. test_fdtest verify (exactness at every bound B and at Q = 2^32 and 2^64, the nesting lemma, repeatability),
#    time (the cost of the stage per B) and first (where the first rejecting prime lies).  The timings want an idle
#    machine; CORE=<n> pins them to one CPU (taskset), as the whitepaper's timings are.
# Environment: OUT (default fdtest_build), JOBS (default: the number of CPUs), BS (the bounds, comma-separated), L (bound of
# "first", default 10^7), DUMPS (a directory of existing dumps: skip step 1).
# Exit status 1 if a work unit's output differs from its truth file, or if verify or first finds a violation.
set -o pipefail
cd "$(dirname "$0")"
OUT=${OUT:-fdtest_build}
JOBS=${JOBS:-$(nproc 2>/dev/null || echo 4)}
BS=${BS:-100,1000,10000,30000,100000,300000,1000000,10000000}
L=${L:-10000000}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
fail=0
if [ -z "$DUMPS" ]; then
  [ -x "$APP" ] || { echo "set APP to the application (GetDecics_cpu built from this tree)"; exit 1; }
  [ -d "$DATA" ] || { echo "set DATA to upstream's Test/dataFiles"; exit 1; }
  APP=$(cd "$(dirname "$APP")" && pwd)/$(basename "$APP")
  DATA=$(cd "$DATA" && pwd)
  DUMPS="$OUT/dumps"
  rm -rf "$DUMPS" "$OUT/runs" && mkdir -p "$DUMPS" "$OUT/runs"
  for f in "$DATA"/*DS*_Grp*.dat; do basename "$f" .dat; done | xargs -P "$JOBS" -I{} bash -c '
    d="'"$OUT"'/runs/{}"; mkdir -p "$d"; cd "$d"; cp "'"$DATA"'/{}.dat" in
    NF_FDDUMP="'"$DUMPS"'/{}.txt" "'"$APP"'" > /dev/null 2>&1; rc=$?
    grep -v "Elapsed Time" out > o1 2>/dev/null; grep -v "Elapsed Time" "'"$DATA"'/wu_{}.out.truth" > o2
    if cmp -s o1 o2 && [ $rc -eq 0 ]; then r=MATCH; else r=DIFF; fi
    echo "{} $r $( [ -f "'"$DUMPS"'/{}.txt" ] && wc -l < "'"$DUMPS"'/{}.txt" || echo 0 ) polynomials"' | sort | tee "$OUT/dumps.txt"
  grep -q " DIFF " "$OUT/dumps.txt" && { echo "a work unit's output differs from its truth file"; fail=1; }
fi
OUT="$OUT" TEST=test_fdtest.cpp bash build-linux.sh > "$OUT/build.log" 2>&1 || { cat "$OUT/build.log"; exit 1; }
FILES=$(ls "$DUMPS"/*.txt 2>/dev/null | while read f; do [ -s "$f" ] && echo "$f"; done)
[ -n "$FILES" ] || { echo "no dumps in $DUMPS"; exit 1; }
RUN=""
[ -n "$CORE" ] && RUN="taskset -c $CORE"
"$OUT/test_fdtest" verify "$BS" $FILES | tee "$OUT/verify.txt" || fail=1
$RUN "$OUT/test_fdtest" time "$BS" $FILES | tee "$OUT/time.txt"
"$OUT/test_fdtest" first "$L" $FILES | tee "$OUT/first.txt" || fail=1
echo "results in $OUT: dumps.txt verify.txt time.txt first.txt"
exit $fail
