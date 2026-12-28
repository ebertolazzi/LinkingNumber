#!/bin/bash
# Benchmark of the certified linking number (lk_bench, this repository) against
# Qu & James, "Fast Linking Numbers" (verifycurves, external/fastlinkingnumbers).
#
# usage: bench/run_bench.sh DATASET_DIR REFERENCE_DIR
#   DATASET_DIR    directory with the *.bcc files (any segment type)
#   REFERENCE_DIR  directory with NAME.txt reference certificates (optional per file)
#
# For every NAME.bcc:
#   1. verifycurves --method=barneshut and --method=directsum (their
#      "Computation runtime": potential link search + discretization + linking
#      numbers, all threads)
#   2. fln_discretize: their search + discretization -> PL file + pairs
#   3. lk_bench on the discretized file with their pairs (own candidate search
#      time is not included: t_lk = LK evaluation of the same pairs)
# and appends a row to bench/results.csv.  Times in ms, empty = failed/timeout.
#
# Environment: TIMEOUT (s, default 1800), THREADS (lk_bench, default all),
#   VC_BIN, BUILD_DIR (default bench/build), OUT (csv), OMP_NUM_THREADS (theirs).
#
# Columns: name,segments,curves,pairs,t_vc_bh,t_vc_ds,t_lk,match_ref  (the
#   original ones; segments = after discretization) followed by
#   segments_in,t_fln_pre,t_lk_cand,t_lk_eval,noncert,match_vc_bh,match_vc_ds.
#   t_fln_pre = their search+discretization+pair time (it is inside t_vc_*, not
#   in t_lk).  match_*: 1 equal to the reference, 0 different, NA no reference.
#   t_lk_cand = our own AABB search time (measured in a separate run, no pairs file).

set -u
export LC_ALL=C
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
DATA="${1:?usage: run_bench.sh DATASET_DIR REFERENCE_DIR}"
REFS="${2:?usage: run_bench.sh DATASET_DIR REFERENCE_DIR}"
TIMEOUT="${TIMEOUT:-1800}"
VC_BIN="${VC_BIN:-$ROOT/external/fastlinkingnumbers/build/verifycurves}"
BUILD_DIR="${BUILD_DIR:-$HERE/build}"
OUT="${OUT:-$HERE/results.csv}"
LKB="$BUILD_DIR/lk_bench"
DISC="$BUILD_DIR/fln_discretize"
THREADS_OPT=()
[ -n "${THREADS:-}" ] && THREADS_OPT=(--threads "$THREADS")

for b in "$VC_BIN" "$LKB" "$DISC"; do
  [ -x "$b" ] || { echo "missing executable: $b" >&2; exit 1; }
done

# run with a time limit: tmo SECONDS cmd...  (exit 124 on timeout)
if command -v timeout >/dev/null 2>&1; then
  tmo() { local t="$1"; shift; timeout "$t" "$@"; }
elif command -v gtimeout >/dev/null 2>&1; then
  tmo() { local t="$1"; shift; gtimeout "$t" "$@"; }
else
  tmo() { local t="$1"; shift; perl -e 'alarm shift; exec @ARGV or exit 127' "$t" "$@"; }
fi

# value of KEY in a "TAG key=value key=value ..." line
kv() { echo "$1" | tr ' ' '\n' | sed -n "s/^$2=//p" | head -n 1; }

WORK="$(mktemp -d "${TMPDIR:-/tmp}/lkbench.XXXXXX")"
trap 'rm -f "$WORK"/*; rmdir "$WORK" 2>/dev/null' EXIT

echo "name,segments,curves,pairs,t_vc_bh,t_vc_ds,t_lk,match_ref,segments_in,t_fln_pre,t_lk_cand,t_lk_eval,noncert,match_vc_bh,match_vc_ds" > "$OUT"

shopt -s nullglob
for f in "$DATA"/*.bcc; do
  name="$(basename "$f" .bcc)"
  ref="$REFS/$name.txt"
  [ -f "$ref" ] || ref=""
  echo "== $name" >&2

  # ---- their code, both methods
  t_bh=""; t_ds=""; m_bh="NA"; m_ds="NA"
  for method in barneshut directsum; do
    log="$WORK/vc_$method.log"; cert="$WORK/vc_$method.txt"
    tmo "$TIMEOUT" "$VC_BIN" --input="$f" --output="$cert" --method="$method" > "$log" 2>&1
    rc=$?
    t=""; m="NA"
    if [ $rc -eq 0 ]; then
      t="$(sed -n 's/^Computation runtime: \([0-9.e+-]*\) ms.*/\1/p' "$log" | tail -n 1)"
      [ -n "$ref" ] && { if cmp -s "$cert" "$ref"; then m=1; else m=0; fi; }
    else
      echo "   verifycurves $method: exit $rc (124 = timeout), skipped" >&2
    fi
    if [ "$method" = barneshut ]; then t_bh="$t"; m_bh="$m"; else t_ds="$t"; m_ds="$m"; fi
    rm -f "$log" "$cert"
  done

  # ---- their search + discretization
  pl="$WORK/pl.bcc"; pairs="$WORK/pairs.txt"
  line="$(tmo "$TIMEOUT" "$DISC" "$f" "$pl" "$pairs" 2>"$WORK/disc.err" | grep '^FLN_DISCRETIZE')"
  if [ -z "$line" ]; then
    echo "   fln_discretize failed: $(tail -n 1 "$WORK/disc.err")" >&2
    echo "$name,,,,$t_bh,$t_ds,,NA,,,,,,$m_bh,$m_ds" >> "$OUT"
    continue
  fi
  curves="$(kv "$line" curves)"; seg_in="$(kv "$line" segments_in)"; seg_out="$(kv "$line" segments_out)"
  npairs="$(kv "$line" pairs)"
  tp="$(kv "$line" t_pls_ms)"; td="$(kv "$line" t_disc_ms)"; tq="$(kv "$line" t_pairs_ms)"
  t_pre="$(awk -v a="$tp" -v b="$td" -v c="$tq" 'BEGIN{printf "%.3f", a+b+c}')"

  # ---- our code on the same pairs
  cmp_opt=(); [ -n "$ref" ] && cmp_opt=(--compare "$ref")
  llog="$WORK/lk.log"
  tmo "$TIMEOUT" "$LKB" "$pl" --pairs "$pairs" ${cmp_opt[@]+"${cmp_opt[@]}"} ${THREADS_OPT[@]+"${THREADS_OPT[@]}"} > "$llog" 2>"$WORK/lk.err"
  rc=$?
  lline="$(grep '^LKBENCH' "$llog")"
  t_lk=""; t_eval=""; noncert=""; m_ref="NA"
  if [ -n "$lline" ]; then
    t_eval="$(kv "$lline" t_eval_ms)"; t_lk="$t_eval"; noncert="$(kv "$lline" noncert)"
    [ -n "$ref" ] && m_ref="$(kv "$lline" match_ref)"
  fi
  [ $rc -ne 0 ] && echo "   lk_bench exit $rc (3 = mismatch, 4 = not certified, 124 = timeout): $(head -n 3 "$WORK/lk.err" | tr '\n' ' ')" >&2

  # ---- our own candidate search (separate run, pairs from AABBs)
  t_cand=""
  if [ $rc -ne 124 ] && [ "${NO_CAND_RUN:-0}" != 1 ]; then
    cline="$(tmo "$TIMEOUT" "$LKB" "$pl" --search-only 2>/dev/null | grep '^LKBENCH')"
    if [ -n "$cline" ]; then
      t_cand="$(kv "$cline" t_cand_ms)"
      [ "$(kv "$cline" pairs)" != "$npairs" ] && echo "   note: own AABB search found $(kv "$cline" pairs) pairs, theirs $npairs (float rounding of the PL file)" >&2
    fi
  fi

  echo "$name,$seg_out,$curves,$npairs,$t_bh,$t_ds,$t_lk,$m_ref,$seg_in,$t_pre,$t_cand,$t_eval,$noncert,$m_bh,$m_ds" >> "$OUT"
  rm -f "$pl" "$pairs" "$llog"
done
echo "results in $OUT" >&2
