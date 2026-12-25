#!/usr/bin/env bash
# Replay script for Theorem 2A (Wide Rotating Spin Interval a/M in [0.051487, 0.626423] at Lambda M^2 = 3/50)
# Builds kds_spin2_scc_cert.c at -O0 and -O2 with strict IEEE-754 flags (zero libm, zero FMA/hwsqrt/x87),
# runs all 20 contiguous segments + 6 sabotage controls, verifies byte-identical -O0 == -O2 outputs,
# and verifies all 19 exact hexadecimal forward joins (ratio_fwd < 1) via link_check.py.
set -euo pipefail

OUT="${1:-out/scc_p2}"
JOBS="${2:-8}"
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT"

FLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
gcc -O2 $FLAGS "$DIR/kds_spin2_scc_cert.c" -o "$OUT/scc_p2_O2"
gcc -O0 $FLAGS "$DIR/kds_spin2_scc_cert.c" -o "$OUT/scc_p2_O0"

echo "=== Binary audit (ldd + objdump) ==="
for b in "$OUT/scc_p2_O2" "$OUT/scc_p2_O0"; do
    ldd "$b"
    bad=$(objdump -d "$b" | awk '{print $3}' | grep -E '^(v?fm(add|sub|nmadd|nmsub)|v?sqrts[sd]|fld|fst|fadd|fdiv|fcom|fsqrt)' | wc -l)
    ldm=$(objdump -d "$b" | grep -c ldmxcsr)
    stm=$(objdump -d "$b" | grep -c stmxcsr)
    echo "$(basename "$b"): bad_mnemonics=$bad ldmxcsr=$ldm stmxcsr=$stm"
    test "$bad" -eq 0
done

run_seg() {
    local name="$1"; shift
    "$OUT/scc_p2_O2" "$@" > "$OUT/O2_${name}.txt"
    "$OUT/scc_p2_O0" "$@" > "$OUT/O0_${name}.txt"
    cmp "$OUT/O2_${name}.txt" "$OUT/O0_${name}.txt"
    h2=$(sha256sum "$OUT/O2_${name}.txt" | awk '{print $1}')
    h0=$(sha256sum "$OUT/O0_${name}.txt" | awk '{print $1}')
    test "$h2" = "$h0"
    echo "PASS O0==O2 (${h2}): ${name} -> $(grep CERTIFIED "$OUT/O2_${name}.txt")"
}
run_sab() {
    local name="$1"; shift
    set +e
    "$OUT/scc_p2_O2" "$@" > "$OUT/O2_${name}.txt"; rc2=$?
    "$OUT/scc_p2_O0" "$@" > "$OUT/O0_${name}.txt"; rc0=$?
    set -e
    test "$rc2" -ne 0 && test "$rc0" -ne 0
    cmp "$OUT/O2_${name}.txt" "$OUT/O0_${name}.txt"
    h2=$(sha256sum "$OUT/O2_${name}.txt" | awk '{print $1}')
    h0=$(sha256sum "$OUT/O0_${name}.txt" | awk '{print $1}')
    test "$h2" = "$h0"
    echo "PASS SAB O0==O2 (${h2}): ${name} (rc=${rc2}) -> $(tail -n 1 "$OUT/O2_${name}.txt")"
}
export OUT
export -f run_seg run_sab

cat << 'EOF' | xargs -P "$JOBS" -L 1 bash -c 'run_seg "$@"' _
s00  x0=2.216796875 x1=2.2109375  del=0.002  nu=16 seed=0.262617305773,-0.062945717481,1.964543460685,0.008706869858
s01  x0=2.2109375   x1=2.1953125  del=0.004  nu=16 seed=0.274357002851,-0.062842852834,1.920127865522,0.019269409293
s02  x0=2.1953125   x1=2.1796875  del=0.004  nu=16 seed=0.291948985981,-0.062712687652,1.853590334786,0.034345060652
s03  x0=2.1796875   x1=2.1640625  del=0.004  nu=16 seed=0.304766483866,-0.062624325778,1.804855800334,0.044803322951
s04  x0=2.1640625   x1=2.1484375  del=0.004  nu=16 seed=0.315685158820,-0.062546528031,1.763035108443,0.053380961024
s05  x0=2.1484375   x1=2.1328125  del=0.004  nu=16 seed=0.325520973908,-0.062470510952,1.725054865378,0.060854064928
s06  x0=2.1328125   x1=2.1171875  del=0.003  nu=16 seed=0.334644186958,-0.062392243816,1.689527268598,0.067573698226
s07  x0=2.1171875   x1=2.1015625  del=0.003  nu=16 seed=0.343260220369,-0.062309415464,1.655686025908,0.073733481124
s08  x0=2.1015625   x1=2.0859375  del=0.0025 nu=16 seed=0.351497242173,-0.062220500642,1.623055285485,0.079453112684
s09  x0=2.0859375   x1=2.0703125  del=0.002  nu=16 seed=0.359441731890,-0.062124385221,1.591315476376,0.084812317011
s10  x0=2.0703125   x1=2.0546875  del=0.002  nu=16 seed=0.367155432131,-0.062020189374,1.560239498022,0.089867033878
s11  x0=2.0546875   x1=2.0390625  del=0.0018 nu=16 seed=0.374684363252,-0.061907174353,1.529658857082,0.094658032931
s12  x0=2.0390625   x1=2.0234375  del=0.0015 nu=16 seed=0.382064018006,-0.061784689100,1.499444194543,0.099215878830
s13a x0=2.0234375   x1=2.015625   del=0.002  nu=32 seed=0.389322545354,-0.061652137624,1.469493375734,0.103563974213
s13b x0=2.015625    x1=2.0078125  del=0.002  nu=32 seed=0.392902672591,-0.061580547802,1.454608608035,0.105642245861
s14  x0=2.0078125   x1=1.9921875  del=0.0015 nu=32 seed=0.396482799828,-0.061508957981,1.439723840336,0.107720517509
s15a x0=1.9921875   x1=1.984375   del=0.0012 nu=32 seed=0.403563714434,-0.061354608094,1.410067488548,0.111699813222
s15b x0=1.984375    x1=1.9765625  del=0.0012 nu=32 seed=0.407072482965,-0.061271581952,1.395267317860,0.113606495575
s16a x0=1.9765625   x1=1.97265625 del=0.0010 nu=32 seed=0.410581251496,-0.061188555810,1.380467147172,0.115513177927
s16b x0=1.97265625  x1=1.96875    del=0.0010 nu=32 seed=0.412325925800,-0.061144765836,1.373069807749,0.116436847901
EOF

cat << 'EOF' | xargs -P "$JOBS" -L 1 bash -c 'run_sab "$@"' _
sab_bmax   x0=2.06640625 x1=2.0654296875 del=1.2e-9 bmax=0.018 seed=0.36904,-0.06199,1.5526,0.0911
sab_rf     x0=2.06640625 x1=2.0654296875 del=1.2e-9 rf=0.5     seed=0.36904,-0.06199,1.5526,0.0911
sab_seed   x0=2.06640625 x1=2.0654296875 del=0.0005 seed=0.45,-0.01,1.0,0.0
sab_m3     x0=2.06640625 x1=2.0654296875 del=0.0005 m=3 seed=0.36904,-0.06199,1.5526,0.0911
sab_m1     x0=2.06640625 x1=2.0654296875 del=0.0005 m=1 seed=0.36904,-0.06199,1.5526,0.0911
sab_subext x0=1.20 x1=1.19 del=0.0005 seed=0.36904,-0.06199,1.5526,0.0911
EOF

python3 "$DIR/link_check.py" "$OUT"/O2_{s00,s01,s02,s03,s04,s05,s06,s07,s08,s09,s10,s11,s12,s13a,s13b,s14,s15a,s15b,s16a,s16b}.txt | tee "$OUT/link_check.txt"
echo "ALL THEOREM 2A PASS-2 JOBS, 19 FORWARD JOINS, AND 6 SABOTAGES VERIFIED."
