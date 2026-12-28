#!/bin/bash
# Build the library and the C++ test drivers, run them, and compare the
# output with the reference files in expected_output/.
# usage: ./run_all_tests.sh [--update]   (--update rewrites the references)
set -u
export LC_ALL=C
HERE="$(cd "$(dirname "$0")" && pwd)"
BUILD="$HERE/build"
cmake -S "$HERE" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DLK_BUILD_TESTS=ON >/dev/null || exit 1
cmake --build "$BUILD" --parallel || exit 1
mkdir -p "$HERE/expected_output"
fail=0
for src in "$HERE"/tests-cpp/test*.cc; do
  t=$(basename "$src" .cc)
  exe="$BUILD/$t"
  [ -x "$exe" ] || { echo "MISSING $t"; fail=1; continue; }
  out=$("$exe" 2>&1); rc=$?
  ref="$HERE/expected_output/$t.txt"
  if [ "${1:-}" = "--update" ]; then
    printf '%s\n' "$out" > "$ref"; echo "UPDATED $t (exit $rc)"
  elif [ $rc -ne 0 ]; then
    echo "FAIL    $t (exit $rc)"; fail=1
  elif [ -f "$ref" ] && diff <(printf '%s\n' "$out") "$ref" >/dev/null; then
    echo "OK      $t"
  else
    echo "DIFF    $t (output differs from expected_output/$t.txt)"; fail=1
  fi
done
exit $fail
