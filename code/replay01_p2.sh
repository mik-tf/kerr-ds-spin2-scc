#!/usr/bin/env bash
# Replay script for Theorem 1 (Mode Stability on 2D Open Neighborhoods around (a, Lambda) = (1/2, 3/50))
# Builds kds_spin2_cert.c at -O0 and -O2 with strict IEEE-754 flags (zero libm, zero FMA/hwsqrt/x87),
# audits binaries via ldd and objdump, runs all 7 2D-neighborhood branches + 8 sabotage/control tests,
# and verifies byte-identical -O0 == -O2 outputs.
set -euo pipefail

OUT="${1:-out/ms_p2}"
JOBS="${2:-4}"
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT"

FLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
gcc -O2 $FLAGS "$DIR/kds_spin2_cert.c" -o "$OUT/kds_p2_O2"
gcc -O0 $FLAGS "$DIR/kds_spin2_cert.c" -o "$OUT/kds_p2_O0"

echo "=== Binary audit (ldd + objdump) ==="
for b in "$OUT/kds_p2_O2" "$OUT/kds_p2_O0"; do
    ldd "$b"
    bad=$(objdump -d "$b" | awk '{print $3}' | grep -E '^(v?fm(add|sub|nmadd|nmsub)|v?sqrts[sd]|fld|fst|fadd|fdiv|fcom|fsqrt)' | wc -l)
    ldm=$(objdump -d "$b" | grep -c ldmxcsr)
    stm=$(objdump -d "$b" | grep -c stmxcsr)
    echo "$(basename "$b"): bad_mnemonics=$bad ldmxcsr=$ldm stmxcsr=$stm"
    test "$bad" -eq 0
done

run_pair() {
    local name="$1"; shift
    "$OUT/kds_p2_O2" "$@" > "$OUT/O2_${name}.txt" || true
    "$OUT/kds_p2_O0" "$@" > "$OUT/O0_${name}.txt" || true
    cmp "$OUT/O2_${name}.txt" "$OUT/O0_${name}.txt"
    h2=$(sha256sum "$OUT/O2_${name}.txt" | awk '{print $1}')
    h0=$(sha256sum "$OUT/O0_${name}.txt" | awk '{print $1}')
    test "$h2" = "$h0"
    echo "PASS O0==O2 (${h2}): ${name} -> $(grep -E 'RESULT|FAIL|lamtest|A =' "$OUT/O2_${name}.txt" | tail -n 1)"
}
export OUT
export -f run_pair

cat << 'EOF' | xargs -P "$JOBS" -L 1 bash -c 'run_pair "$@"' _
box2d_m1_l2 cert m=1 a=0.49999999,0.50000001 Lam=0.059999998,0.060000002
box2d_m2_l2 cert m=2 a=0.49999999,0.50000001 Lam=0.059999998,0.060000002
box2d_m1_l3 cert m=1 l=3 a=0.49999999,0.50000001 Lam=0.059999998,0.060000002
box2d_m2_l3 cert m=2 l=3 a=0.49999999,0.50000001 Lam=0.059999998,0.060000002
box2d_m3_l3 cert m=3 a=0.4999999995,0.5000000005 Lam=0.0599999999,0.0600000001
box2d_m4_l4 cert m=4 a=0.4999999995,0.5000000005 Lam=0.0599999999,0.0600000001
box2d_m5_l5 cert m=5 a=0.4999999999,0.5000000001 Lam=0.05999999998,0.06000000002
sab_m1 sab m=1 q=0.316213,-0.062528 hw=0.0000152587890625
sab_m2 sab m=2 q=0.369470,-0.061987 hw=0.0000152587890625
ctl_m1 ctl m=1 q=0.316213,-0.062528 hw=0.0000152587890625
ctl_m2 ctl m=2 q=0.369470,-0.061987 hw=0.0000152587890625
pole_m1 pole m=1
pole_m2 pole m=2
lamtest_m2 lamtest m=2
lamtest_m5 lamtest m=5
diag_m2 diag m=2 w=0.1,0.05 lam=2,0
EOF
echo "ALL THEOREM 1 PASS-2 JOBS COMPLETE AND BYTE-IDENTICAL (-O0 == -O2)."
