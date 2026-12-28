#!/bin/bash
# Build the TOMS Algorithm software component (single zip) from this repository.
# Layout: userManual.pdf  userManual/  CPP/  Matlab/  Doc/
# usage: tools/make_toms_package.sh   -> build/toms/LinkingNumber_TOMS.zip
set -eu
export LC_ALL=C
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/build/toms"
STAGE="$OUT/LinkingNumber"
ZIP="$OUT/LinkingNumber_TOMS.zip"

EXCL=(--exclude=.git --exclude=.gitignore --exclude=.DS_Store --exclude=build
      --exclude='*.o' --exclude='*.a' --exclude='*.so' --exclude='*.dylib'
      --exclude='*.mex*' --exclude='*.mltbx' --exclude=bin --exclude=lib
      --exclude='*.aux' --exclude='*.log' --exclude='*.out' --exclude='*.toc'
      --exclude='*.fls' --exclude='*.fdb_latexmk' --exclude='*.synctex.gz'
      --exclude='*.bbl' --exclude='*.blg')

[ -f "$ROOT/userManual/userManual.tex" ] || { echo "userManual/userManual.tex missing"; exit 1; }
( cd "$ROOT/userManual" && latexmk -pdf -interaction=nonstopmode -halt-on-error userManual.tex >/dev/null )

# safe: OUT is always $ROOT/build/toms
case "$OUT" in "$ROOT"/build/toms) rm -rf "$OUT" ;; *) exit 1 ;; esac
mkdir -p "$STAGE"/{userManual,CPP/toolbox,Matlab,Doc}

cp "$ROOT/userManual/userManual.pdf" "$STAGE/"
rsync -a "${EXCL[@]}" --exclude=userManual.pdf "$ROOT/userManual/" "$STAGE/userManual/"

# C++: library, tests, benchmark drivers, competing package (MIT)
rsync -a "${EXCL[@]}" "$ROOT/CMakeLists.txt" "$ROOT/cmake" "$ROOT/tests-cpp" "$ROOT/Rakefile" "$STAGE/CPP/"
rsync -a "${EXCL[@]}" "$ROOT/toolbox/src" "$STAGE/CPP/toolbox/"
rsync -a "${EXCL[@]}" --exclude='results_t1800_partial.csv' --exclude='results_full.log' \
      "$ROOT/bench" "$STAGE/CPP/"
mkdir -p "$STAGE/CPP/external"
rsync -a "${EXCL[@]}" "$ROOT/external/fastlinkingnumbers" "$STAGE/CPP/external/"
cp "$ROOT/tools/run_all_tests.sh" "$STAGE/CPP/"

# expected outputs of every C++ driver (deterministic)
"$STAGE/CPP/run_all_tests.sh" --update
rm -rf "$STAGE/CPP/build"

# MATLAB toolbox (sources only; MEX files are built by CompileLK.m)
rsync -a "${EXCL[@]}" "$ROOT/toolbox/" "$STAGE/Matlab/"

# Doc
cp "$ROOT/README.md" "$STAGE/Doc/README.md"
cp "$ROOT/toolbox/license.txt" "$STAGE/Doc/LICENSE.txt"

# checks
bad=$(find "$STAGE" \( -name .git -o -name .gitignore -o -name '*.o' -o -name '*.a' -o -name '*.mex*' \) | head -1)
[ -z "$bad" ] || { echo "forbidden file: $bad"; exit 1; }
top=$(ls "$STAGE" | tr '\n' ' ')
echo "top level: $top"

( cd "$OUT" && zip -qr "$ZIP" LinkingNumber )
du -h "$ZIP"
