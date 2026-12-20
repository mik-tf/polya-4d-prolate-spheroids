#!/usr/bin/env bash
# Build every C99 certificate of the 4D/5D prolate Polya programme at -O0 and -O2 with the
# pinned floating point flags, check that no fused multiply add instruction was emitted, run
# the light certificates at both levels and require bit-identical output.
#
# Usage:  code/build_certs.sh <out_dir> [--quick | --all]
#   <out_dir>  scratch directory for binaries and outputs (created; never inside code/).
#   --quick    (default) build all 12 sources without -lm, verify libm=0 and FMA=0, and run
#              all 12 certifiers at -O0 and -O2 (fast/selftest modes for the heavy grids): ~2 min.
#   --all      every certificate the seam verifier ingests: the --quick set plus Prop 3.4
#              (polya_4d_prop34_osc_cert), the HF tail certificate for d = 4 (full mode and the
#              992 rational sub-strips of results/hf_sub_d4.json) and the 25 needle runs of
#              results/needle_hf_d4.json (polya_4d_needle_hf_cert, combined into needle_hf_d4.json
#              exactly as pinned). Hours with 8 threads.
#   --heavy    accepted as a synonym of --all.
# In --all mode every regenerated JSON is also compared, after parsing, with its pinned copy in
# results/ and the outcome is printed on a "repro" line.
#
# Flags (zero-libm, MT-401): -std=c99 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin
# Exit 0 only if every build succeeds without -lm, readelf -d shows 0 libm.so.6,
# every vfmadd/vfmsub/vfnmadd count is 0, every run exits 0 and every -O0 output equals
# its -O2 output byte for byte (sha256sum + cmp -s).
#
set -euo pipefail
OUT="${1:?usage: build_certs.sh <out_dir> [--quick | --all]}"
MODE="${2:---quick}"
case "$MODE" in
  --quick) ;;
  --all|--heavy) MODE="--all" ;;
  *) echo "unknown mode $MODE (use --quick or --all)"; exit 2 ;;
esac
SRC="$(cd "$(dirname "$0")" && pwd)"
RES="$(cd "$SRC/../results" && pwd)"
mkdir -p "$OUT"
CC="${CC:-gcc}"
FLAGS="-std=c99 -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin"
OMP_SRCS="polya_4d5d_compact_cert polya_4d5d_eps_c99 polya_4d5d_hf_cert polya_4d_lemma35_windows_cert \
polya_4d_lemma36_riccati_cert polya_4d_lemma37_angular_floor_cert polya_4d_needle_hf_cert \
polya_4d_prop34_osc_cert polya_4d_tv_cert"
ALL="polya_4d5d_compact_cert polya_4d5d_eps_c99 polya_4d5d_hf_cert polya_4d5d_pillars_cert \
polya_4d_defect_cert polya_4d_hf3_needle_cert polya_4d_lemma35_windows_cert \
polya_4d_lemma36_riccati_cert polya_4d_lemma37_angular_floor_cert polya_4d_needle_hf_cert \
polya_4d_prop34_osc_cert polya_4d_tv_cert"
fail=0
"$CC" --version | head -1
for s in $ALL; do
  extra=""
  case " $OMP_SRCS " in *" $s "*) extra="-fopenmp";; esac
  for O in O0 O2; do
    "$CC" $FLAGS -$O $extra -I"$SRC" "$SRC/$s.c" -o "$OUT/$s.$O"
    n=$(objdump -d "$OUT/$s.$O" | grep -cE 'vf(n)?m(add|sub)' || true)
    lm=$(readelf -d "$OUT/$s.$O" | grep -c 'libm\.so' || true)
    echo "build $s -$O FMA=$n libm=$lm"
    [ "$n" = "0" ] || fail=1
    [ "$lm" = "0" ] || fail=1
  done
done
# runs: name|args   (all run from OUT so relative output paths land there)
RUNS=(
  "polya_4d_lemma35_windows_cert|"
  "polya_4d_lemma36_riccati_cert|"
  "polya_4d_lemma37_angular_floor_cert|"
  "polya_4d5d_eps_c99|"
  "polya_4d_tv_cert|--selftest"
  "polya_4d_hf3_needle_cert|"
  "polya_4d_defect_cert|"
  "polya_4d5d_pillars_cert|4"
  "polya_4d5d_pillars_cert|5"
  "polya_4d5d_compact_cert|4 --selftest"
  "polya_4d_prop34_osc_cert|--selftest"
  "polya_4d5d_hf_cert|4 hf4_quick.json"
  "polya_4d_needle_hf_cert|needle_quick.json 4000 1 2 100 1 0x1.f4c1c4547033fp+0 0x1.7c3b11256c77ap-1"
)
# needle strips [1/den, 2/den], den = 100 2^j, j = 0..24; R_tail 4000, then 16000, then 46000
NEEDLE_I0="0x1.f4c1c4547033fp+0"; NEEDLE_I1="0x1.7c3b11256c77ap-1"
NEEDLE_FILES=""
if [ "$MODE" = "--all" ]; then
  RUNS+=("polya_4d_prop34_osc_cert|prop34.json")
  RUNS+=("polya_4d5d_hf_cert|4 hf4.json")
  RUNS+=("polya_4d5d_hf_cert|sub hf_sub_d4.json 320 0 31 32 38")
  for j in $(seq 0 24); do
    den=$((100 << j))
    if [ "$j" -lt 20 ]; then rt=4000; elif [ "$j" -eq 20 ]; then rt=16000; else rt=46000; fi
    f=$(printf 'needle_%02d.json' "$j")
    RUNS+=("polya_4d_needle_hf_cert|$f $rt 1 2 $den 16 $NEEDLE_I0 $NEEDLE_I1")
    NEEDLE_FILES="$NEEDLE_FILES $f"
  done
fi
cd "$OUT"
for r in "${RUNS[@]}"; do
  s="${r%%|*}"; a="${r#*|}"; tag="$s$(echo " $a" | tr ' ./' '___')"
  for O in O0 O2; do
    mkdir -p "run_$O"
    ( cd "run_$O" && OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}" "../$s.$O" $a > "$tag.out" 2> "$tag.err" ) \
      || { echo "run $tag -$O FAILED"; fail=1; }
  done
  h0=$(sha256sum "run_O0/$tag.out" | awk '{print $1}')
  h2=$(sha256sum "run_O2/$tag.out" | awk '{print $1}')
  if [ "$h0" = "$h2" ] && cmp -s "run_O0/$tag.out" "run_O2/$tag.out"; then
    echo "run $tag -O0 == -O2 stdout identical ($(wc -c < "run_O2/$tag.out") bytes, sha256=$h2)"
  else
    echo "run $tag O0!=O2 stdout DIFFERS"; fail=1
  fi
done
for f in run_O2/*.json; do
  [ -e "$f" ] || continue
  b=$(basename "$f")
  if cmp -s "run_O0/$b" "$f"; then echo "file $b O0==O2 identical"; else echo "file $b O0!=O2 DIFFERS"; fail=1; fi
done
if [ "$MODE" = "--all" ]; then
  # combine the 25 needle runs in the pinned layout, then compare with the pinned copies
  ( cd run_O2 && python3 -I - $NEEDLE_FILES <<'PYEOF'
import json, sys
runs = [json.load(open(f)) for f in sys.argv[1:]]
json.dump({"certificate": "polya_4d_needle_hf_cert_combined", "d": 4, "conditional": False,
           "written_assembly": "paper.md Sections 3 to 6 (Theorem 6.1)",
           "runs": runs}, open("needle_hf_d4.json", "w"), indent=1)
PYEOF
  ) || { echo "needle combine FAILED"; fail=1; }
  for pair in "prop34.json|polya_4d_prop34_osc_cert.json" "hf4.json|hf_cert_d4.json" \
              "hf_sub_d4.json|hf_sub_d4.json" "needle_hf_d4.json|needle_hf_d4.json"; do
    g="${pair%%|*}"; p="${pair#*|}"
    if python3 -I -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1])) == json.load(open(sys.argv[2])) else 1)' \
         "run_O2/$g" "$RES/$p" 2>/dev/null; then
      echo "repro $g == results/$p (parsed JSON identical)"
    else
      echo "repro $g != results/$p DIFFERS"; fail=1
    fi
  done
fi
[ "$fail" = "0" ] && echo "BUILD_CERTS ($MODE): ALL PASS" || echo "BUILD_CERTS ($MODE): FAIL"
exit "$fail"
