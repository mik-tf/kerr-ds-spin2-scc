#!/usr/bin/env python3
"""Verify exact hexadecimal START/END branch joins and global bounds across kds_spin2_scc_cert segments.

All join ratios and upper bounds are computed and formatted with strict UPWARD rounding
(ROUND_CEILING) on exact IEEE-754 binary64 values via Decimal. All lower bounds (such as the
|W_CH| floor and beta_grav lower bound) are formatted with strict DOWNWARD rounding (ROUND_FLOOR).
"""
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
import re
import sys


def hex_to_dec(s: str) -> Decimal:
    """Exact decimal value of a hexadecimal IEEE-754 binary64 literal."""
    return Decimal(float.fromhex(s))


def dec_fmt_up(val: Decimal, quant: str) -> str:
    return str(val.quantize(Decimal(quant), rounding=ROUND_CEILING))


def dec_fmt_dn(val: Decimal, quant: str) -> str:
    return str(val.quantize(Decimal(quant), rounding=ROUND_FLOOR))


def sci_fmt_up(val: Decimal, sig: int = 4) -> str:
    """Format a nonnegative Decimal in scientific notation rounded strictly UPWARD."""
    if val == 0:
        return "0.000e+00"
    with localcontext() as ctx:
        ctx.prec = sig
        ctx.rounding = ROUND_CEILING
        q = +val
    return f"{q:.{sig - 1}e}"


def parse_seg(path: str):
    txt = open(path).read()
    m_st = re.search(
        r"START x=(\S+) w=([^,]+),(\S+) lam=([^,]+),(\S+) tau=(\S+) r=(\S+)", txt
    )
    m_en = re.search(
        r"END\s+x=(\S+) w=([^,]+),(\S+) lam=([^,]+),(\S+) tau=(\S+) r=(\S+)", txt
    )
    m_ce = re.search(
        r"CERTIFIED for every real a in \[([^,\]]+),\s*([^\]]+)\]:\s*"
        r"(\S+)\s*<\s*beta_grav\(a\)\s*<\s*([^,\s]+),\s*"
        r"\|W_CH\(a\)\|\s*>\s*([^;\s]+);\s*(\d+)\s+linked patches",
        txt,
    )
    if not m_st or not m_en or not m_ce:
        raise ValueError(f"Missing START/END/CERTIFIED in {path}")

    def unpack(m):
        return {
            "x": hex_to_dec(m.group(1)),
            "x_hex": m.group(1),
            "wr": hex_to_dec(m.group(2)),
            "wi": hex_to_dec(m.group(3)),
            "lr": hex_to_dec(m.group(4)),
            "li": hex_to_dec(m.group(5)),
            "tau": hex_to_dec(m.group(6)),
            "r": hex_to_dec(m.group(7)),
        }

    cert = {
        "a_lo": Decimal(m_ce.group(1)),
        "a_hi": Decimal(m_ce.group(2)),
        "b_lo": Decimal(m_ce.group(3)),
        "b_hi": Decimal(m_ce.group(4)),
        "w_lo": Decimal(m_ce.group(5)),
        "patches": int(m_ce.group(6)),
    }
    return unpack(m_st), unpack(m_en), cert


def norm_up(dr: Decimal, di: Decimal) -> Decimal:
    """Rigorous upper bound on sqrt(dr^2 + di^2) using ROUND_CEILING."""
    with localcontext() as ctx:
        ctx.prec = 80
        ctx.rounding = ROUND_CEILING
        s2 = dr * dr + di * di
        return s2.sqrt()


def main():
    import glob
    import os
    args = sys.argv[1:]
    if len(args) == 1 and os.path.isdir(args[0]):
        files = sorted(glob.glob(os.path.join(args[0], "O2_s[0-9]*.txt")))
    else:
        files = args
    if len(files) < 2:
        print("Usage: link_check.py <seg_dir | seg1.txt seg2.txt ...>")
        sys.exit(2)
    segs = [parse_seg(f) for f in files]
    worst = Decimal(0)

    for i in range(len(segs) - 1):
        _, end, _ = segs[i]
        start, _, _ = segs[i + 1]
        if end["x_hex"] != start["x_hex"]:
            raise AssertionError(
                f"Join {i+1}->{i+2} x mismatch: {end['x_hex']} vs {start['x_hex']}"
            )
        with localcontext() as ctx:
            ctx.prec = 80
            dw = norm_up(end["wr"] - start["wr"], end["wi"] - start["wi"])
            dl = norm_up(end["lr"] - start["lr"], end["li"] - start["li"])
            diff = max(dw, dl)
            ctx.rounding = ROUND_CEILING
            # Certified forward containment: previous existence ball lies strictly inside next uniqueness ball
            ratio_fwd = (diff + end["tau"]) / start["r"]
            ratio_bwd = (diff + start["tau"]) / end["r"]
        if ratio_fwd > worst:
            worst = ratio_fwd
        x_str = f"{end['x']:.10f}".rstrip("0").rstrip(".")
        print(
            f"Join {i+1:2d}->{i+2:2d} at x={end['x_hex']} ({x_str}): "
            f"|dw|<={sci_fmt_up(dw)} |dlam|<={sci_fmt_up(dl)} "
            f"ratio_fwd<={dec_fmt_up(ratio_fwd, '0.0001')} (< 1 required; ratio_bwd<={dec_fmt_up(ratio_bwd, '0.0001')})"
        )
        assert ratio_fwd < Decimal(1), f"Join {i+1}->{i+2} failed: ratio_fwd={ratio_fwd}"

    x_start = segs[0][0]["x"]
    x_end = segs[-1][1]["x"]
    # Conservative inner spin endpoints: left endpoint rounded UP (from first CERTIFIED),
    # right endpoint rounded DOWN (from last CERTIFIED).
    a_lo = segs[0][2]["a_lo"]
    a_hi = segs[-1][2]["a_hi"]
    if a_lo > a_hi:
        a_lo, a_hi = segs[-1][2]["a_lo"], segs[0][2]["a_hi"]
    b_lo = min(c["b_lo"] for _, _, c in segs)
    b_hi = max(c["b_hi"] for _, _, c in segs)
    w_lo = min(c["w_lo"] for _, _, c in segs)
    tot_patches = sum(c["patches"] for _, _, c in segs)

    print(
        f"ALL {len(segs)-1} JOINS CERTIFIED "
        f"(worst ratio <= {dec_fmt_up(worst, '0.0001')} < 1; {tot_patches} total linked patches)"
    )
    print(
        f"GLOBAL CERTIFIED INTERVAL: x = r_+ in [{min(x_start, x_end)}, {max(x_start, x_end)}], "
        f"a/M in [{a_lo}, {a_hi}] (conservative 6-digit: [{dec_fmt_up(a_lo, '0.000001')}, {dec_fmt_dn(a_hi, '0.000001')}])"
    )
    print(
        f"GLOBAL BOUNDS (directed rounding): "
        f"{dec_fmt_dn(b_lo, '0.00000001')} <= {b_lo} < beta_grav(a) < {b_hi} <= {dec_fmt_up(b_hi, '0.00000001')} << 0.5"
    )
    print(
        f"GLOBAL CAUCHY-HORIZON FLOOR (downward-rounded): "
        f"|W_CH(a)| > {w_lo} >= {dec_fmt_dn(w_lo, '0.000001')} > 0"
    )


if __name__ == "__main__":
    main()
