#!/usr/bin/env bash
# Replay script for Theorem 2B (2D Open Cartesian Rectangles in (a/M, Lambda M^2))
# Builds kds_spin2_scc_2d.c at -O0 and -O2 with strict IEEE-754 flags (zero libm, zero FMA/hwsqrt/x87),
# runs both 2D open rectangles + 3 2D sabotage controls, and verifies byte-identical -O0 == -O2 outputs.
set -euo pipefail

OUT="${1:-out/scc_2d}"
JOBS="${2:-2}"
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT"

FLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
gcc -O2 $FLAGS "$DIR/kds_spin2_scc_2d.c" -o "$OUT/scc2d_O2"
gcc -O0 $FLAGS "$DIR/kds_spin2_scc_2d.c" -o "$OUT/scc2d_O0"

echo "=== Binary audit (ldd + objdump) ==="
for b in "$OUT/scc2d_O2" "$OUT/scc2d_O0"; do
    ldd "$b"
    bad=$(objdump -d "$b" | awk '{print $3}' | grep -E '^(v?fm(add|sub|nmadd|nmsub)|v?sqrts[sd]|fld|fst|fadd|fdiv|fcom|fsqrt)' | wc -l)
    ldm=$(objdump -d "$b" | grep -c ldmxcsr)
    stm=$(objdump -d "$b" | grep -c stmxcsr)
    echo "$(basename "$b"): bad_mnemonics=$bad ldmxcsr=$ldm stmxcsr=$stm"
    test "$bad" -eq 0
done

run_2d() {
    local name="$1"; shift
    "$OUT/scc2d_O2" "$@" > "$OUT/O2_${name}.txt"
    "$OUT/scc2d_O0" "$@" > "$OUT/O0_${name}.txt"
    cmp "$OUT/O2_${name}.txt" "$OUT/O0_${name}.txt"
    h2=$(sha256sum "$OUT/O2_${name}.txt" | awk '{print $1}')
    h0=$(sha256sum "$OUT/O0_${name}.txt" | awk '{print $1}')
    test "$h2" = "$h0"
    echo "PASS 2D O0==O2 (${h2}): ${name} -> $(grep CERTIFIED "$OUT/O2_${name}.txt")"
}
run_2d_sab() {
    local name="$1"; shift
    set +e
    "$OUT/scc2d_O2" "$@" > "$OUT/O2_${name}.txt"; rc2=$?
    "$OUT/scc2d_O0" "$@" > "$OUT/O0_${name}.txt"; rc0=$?
    set -e
    test "$rc2" -ne 0 && test "$rc0" -ne 0
    cmp "$OUT/O2_${name}.txt" "$OUT/O0_${name}.txt"
    h2=$(sha256sum "$OUT/O2_${name}.txt" | awk '{print $1}')
    h0=$(sha256sum "$OUT/O0_${name}.txt" | awk '{print $1}')
    test "$h2" = "$h0"
    echo "PASS 2D SAB O0==O2 (${h2}): ${name} (rc=${rc2}) -> $(tail -n 1 "$OUT/O2_${name}.txt")"
}
export OUT
export -f run_2d run_2d_sab

cat << 'EOF' | xargs -P "$JOBS" -L 1 bash -c 'run_2d "$@"' _
2d_a026 x0=2.1796875    dx=0.00390625   h0=0.0200042724609375 dh=0.00006103515625   gam=15.8 seed=0.304766483866,-0.062624325778,1.804855800334,0.044803322951 nsub=2 msub=2 mrt=16 mrs=32 rf=2.5
2d_a050 x0=2.0654296875 dx=0.000244140625 h0=0.0200042724609375 dh=0.00000762939453125 gam=13.7 nsub=2 msub=2 mrt=24 mrs=48 rf=2.5
EOF

cat << 'EOF' | xargs -P "$JOBS" -L 1 bash -c 'run_2d_sab "$@"' _
sab2d_bmax x0=2.1796875 dx=0.00390625 h0=0.0200042724609375 dh=0.00006103515625 gam=15.8 seed=0.304766483866,-0.062624325778,1.804855800334,0.044803322951 nsub=2 msub=2 mrt=16 mrs=32 rf=2.5 bmax=0.004
sab2d_rf   x0=2.1796875 dx=0.00390625 h0=0.0200042724609375 dh=0.00006103515625 gam=15.8 seed=0.304766483866,-0.062624325778,1.804855800334,0.044803322951 nsub=2 msub=2 mrt=16 mrs=32 rf=0.5
sab2d_m3   x0=2.1796875 dx=0.00390625 h0=0.0200042724609375 dh=0.00006103515625 gam=15.8 seed=0.304766483866,-0.062624325778,1.804855800334,0.044803322951 nsub=2 msub=2 mrt=16 mrs=32 rf=2.5 m=3
EOF
echo "ALL THEOREM 2B 2D OPEN RECTANGLE JOBS AND SABOTAGES VERIFIED."
