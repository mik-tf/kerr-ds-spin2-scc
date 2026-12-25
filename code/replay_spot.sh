#!/usr/bin/env bash
# Fast spot-check certificate for paper-check: compiles kds_spin2_cert.c and kds_spin2_scc_cert.c
# at -O0 and -O2 with strict IEEE-754 flags (zero libm, zero FMA/hwsqrt/x87), runs box2d_m1_l2 or s03,
# checks -O0 == -O2 via sha256sum, and prints the certified output to stdout.
set -euo pipefail

KIND="${1:?usage: replay_spot.sh <box_m1_l2|s03> <out_dir>}"
OUT="${2:?usage: replay_spot.sh <box_m1_l2|s03> <out_dir>}"
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT"

FLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"

if [ "$KIND" = "box_m1_l2" ]; then
    gcc -O2 $FLAGS "$DIR/kds_spin2_cert.c" -o "$OUT/kds_p2_O2"
    gcc -O0 $FLAGS "$DIR/kds_spin2_cert.c" -o "$OUT/kds_p2_O0"
    "$OUT/kds_p2_O2" cert m=1 a=0.49999999,0.50000001 Lam=0.059999998,0.060000002 > "$OUT/O2.txt"
    "$OUT/kds_p2_O0" cert m=1 a=0.49999999,0.50000001 Lam=0.059999998,0.060000002 > "$OUT/O0.txt"
elif [ "$KIND" = "s03" ]; then
    gcc -O2 $FLAGS "$DIR/kds_spin2_scc_cert.c" -o "$OUT/scc_p2_O2"
    gcc -O0 $FLAGS "$DIR/kds_spin2_scc_cert.c" -o "$OUT/scc_p2_O0"
    "$OUT/scc_p2_O2" x0=2.1796875 x1=2.1640625 del=0.004 nu=16 seed=0.304766483866,-0.062624325778,1.804855800334,0.044803322951 > "$OUT/O2.txt"
    "$OUT/scc_p2_O0" x0=2.1796875 x1=2.1640625 del=0.004 nu=16 seed=0.304766483866,-0.062624325778,1.804855800334,0.044803322951 > "$OUT/O0.txt"
else
    echo "Unknown kind: $KIND" >&2
    exit 2
fi

h2=$(sha256sum "$OUT/O2.txt" | awk '{print $1}')
h0=$(sha256sum "$OUT/O0.txt" | awk '{print $1}')
test "$h2" = "$h0"
cat "$OUT/O2.txt"
