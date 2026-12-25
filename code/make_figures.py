#!/usr/bin/env python3
"""Generate publication-grade figures for Paper #49 from archived certified results.

Usage: python3 make_figures.py
Outputs:
  figures/beta_w_scc.png
  figures/rects_2d.png
  figures/mode_stability_contour.png
"""
import glob
import math
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Wedge

here = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(here, "..", "figures")
res_dir = os.path.join(here, "..", "results")
os.makedirs(out_dir, exist_ok=True)

plt.rcParams.update({
    "font.size": 10.5,
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "cm",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 240,
})

BLUE = "#1f5fa8"
TEAL = "#137a63"
ORANGE = "#d9730d"
RED = "#b3261e"
GREY = "#5c626e"
LIGHT_BLUE = "#cfe0f3"
LIGHT_ORANGE = "#fce2c4"

PATCH_RX = re.compile(
    r"a=\[([\d.]+),([\d.]+)\]\s+beta in \[([\d.]+),([\d.]+)\]\s+\|W_CH\|>([\d.e+-]+)"
)


def load_scc_patches():
    files = sorted(glob.glob(os.path.join(res_dir, "scc_p2", "O2_s[0-9]*.txt")))
    segs = []
    for f in files:
        rows = np.array([[float(v) for v in m.groups()] for m in PATCH_RX.finditer(open(f).read())])
        segs.append(rows)
    allp = np.vstack(segs)
    allp = allp[np.argsort(allp[:, 0])]
    assert len(segs) == 20 and len(allp) == 80, (len(segs), len(allp))
    return segs, allp


def fig1_beta_and_w():
    segs, allp = load_scc_patches()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))

    # Left: beta_grav(a) vs 1/2 threshold
    for a0, a1, b0, b1, _ in allp:
        ax1.fill([a0, a1, a1, a0], [b0, b0, b1, b1], color=BLUE, ec=BLUE, lw=0.7, alpha=0.85)
    ax1.axhline(0.5, color=RED, ls="--", lw=1.4)
    ax1.text(0.06, 0.475, r"Threshold $\beta_{\mathrm{grav}} = 1/2$ (for $H^1_{\mathrm{loc}}$ blow-up)",
             color=RED, fontsize=9.5, va="top")
    ax1.set_xlim(0.03, 0.65)
    ax1.set_ylim(0.0, 0.54)
    ax1.set_xlabel(r"dimensionless spin $a/M$")
    ax1.set_ylabel(r"certified $\beta_{\mathrm{grav}}(a) = -\mathrm{Im}\,\omega(a)/\kappa_-(a)$")
    ax1.set_title(r"(a) Certified decay-to-surface-gravity ratio ($\Lambda M^2 = 3/50$)", fontsize=10.5)

    # Inset zooming on certified band [0, 0.038]
    ins = ax1.inset_axes([0.14, 0.30, 0.52, 0.41])
    for a0, a1, b0, b1, _ in allp:
        ins.fill([a0, a1, a1, a0], [b0, b0, b1, b1], color=BLUE, ec=BLUE, lw=0.7, alpha=0.85)
    ins.set_xlim(0.04, 0.64)
    ins.set_ylim(0.0, 0.038)
    ins.set_title(r"zoom: $\beta_{\mathrm{grav}} \in (0.000167, 0.03473)$", fontsize=8.8)
    ins.tick_params(labelsize=8.5)
    ins.spines["top"].set_visible(False)
    ins.spines["right"].set_visible(False)

    # Right: |W_CH(a)| lower bound across 20 segments (80 patches)
    for i, s in enumerate(segs):
        amid = 0.5 * (s[:, 0] + s[:, 1])
        ax2.plot(
            amid, s[:, 4],
            marker="o" if i % 2 == 0 else "s",
            ms=3.6, lw=0.0,
            color=BLUE if i % 2 == 0 else ORANGE,
            alpha=0.9,
        )
    ax2.axhline(0.01916657295, color=GREY, ls=":", lw=1.3)
    ax2.text(0.06, 0.0235, r"global floor $|W_{\mathrm{CH}}| > 0.019166$", color=GREY, fontsize=9.3)
    ax2.set_yscale("log")
    ax2.set_xlim(0.03, 0.65)
    ax2.set_ylim(0.01, 30.0)
    ax2.set_xlabel(r"dimensionless spin $a/M$")
    ax2.set_ylabel(r"certified lower bound $|W_{\mathrm{CH}}(a)|$")
    ax2.set_title(r"(b) Certified Cauchy-horizon Wronskian floor (80 patches)", fontsize=10.5)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "beta_w_scc.png"))
    plt.close(fig)


def fig2_rects_2d():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))

    specs = [
        (
            ax1,
            r"(a) Rectangle $\mathcal{R}_{0.26}$ ($c = 0.335$, $\beta_{\mathrm{grav}} < 0.00486$)",
            2.1796875, 0.00390625, 0.0200042724609375, 0.00006103515625, 15.8,
            (0.2444457008, 0.2693745076), (0.05982971214, 0.06019592263),
            0.00036621,
        ),
        (
            ax2,
            r"(b) Rectangle $\mathcal{R}_{0.50}$ ($c = 0.553$, $\beta_{\mathrm{grav}} < 0.01933$)",
            2.0654296875, 0.000244140625, 0.0200042724609375, 0.00000762939453125, 13.7,
            (0.4999051398, 0.5006345191), (0.05998992942, 0.06003570534),
            0.00004578,
        ),
    ]

    for ax, title, x0, dx, h0, dh, gam, (al, ar), (ll, lr), _ in specs:
        # Trace the 4 edges of the sheared image of [-1, 1]^2
        edge_pts = []
        for t, s in (
            [(1.0, sv) for sv in np.linspace(-1, 1, 40)]
            + [(tv, 1.0) for tv in np.linspace(1, -1, 40)]
            + [(-1.0, sv) for sv in np.linspace(1, -1, 40)]
            + [(tv, -1.0) for tv in np.linspace(-1, 1, 40)]
        ):
            x = x0 + dx * t + gam * dh * s
            h = h0 + dh * s
            a = math.sqrt(2.0 * x / (1.0 - h * x * x) - x * x)
            edge_pts.append((a, 3.0 * h))

        poly = Polygon(edge_pts, closed=True, facecolor=LIGHT_ORANGE, edgecolor=ORANGE, lw=1.4, alpha=0.55,
                       label="certified sheared patch")
        ax.add_patch(poly)
        rect = Rectangle((al, ll), ar - al, lr - ll, facecolor=LIGHT_BLUE, edgecolor=BLUE, lw=1.8, alpha=0.65,
                         label="inscribed Cartesian rectangle")
        ax.add_patch(rect)

        ax.axhline(0.06, color=GREY, ls="--", lw=1.1, label=r"$\Lambda M^2 = 3/50$")
        ax.set_xlabel(r"dimensionless spin $a/M$")
        ax.set_ylabel(r"cosmological parameter $\Lambda M^2$")
        ax.set_title(title, fontsize=10.2)

        aspan = ar - al
        lspan = lr - ll
        ax.set_xlim(al - 0.16 * aspan, ar + 0.16 * aspan)
        ax.set_ylim(ll - 0.18 * lspan, lr + 0.28 * lspan)
        ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        ax.ticklabel_format(axis="x", style="plain", useOffset=False)
        ax.legend(loc="upper right", frameon=False, fontsize=8.3)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "rects_2d.png"))
    plt.close(fig)


def fig3_mode_stability():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Parameters at (a, Lambda) = (0.5, 0.06) from verify_mpmath.txt
    wstar = 0.06220309917
    om_c = 0.01520874129
    kap_c = 0.08386386022
    wmin = 0.02202044

    # Left panel: m = 2 exact geometry in frequency plane (Re w, Im w)
    R2 = 0.1259765625
    rect2 = Rectangle((-R2, 0.0), 2.0 * R2, R2, facecolor=LIGHT_BLUE, edgecolor=BLUE, lw=1.8, alpha=0.35,
                      label=r"certified contour $\partial\mathcal{R}_2$ ($W=0$)")
    ax1.add_patch(rect2)
    ax1.plot([-R2, R2, R2, -R2, -R2], [0, 0, R2, R2, 0], color=BLUE, lw=1.8)

    wedge2 = Wedge((0.0, 0.0), 2.0 * wstar, 0.0, 180.0, facecolor=LIGHT_ORANGE, edgecolor=ORANGE,
                   ls="--", lw=1.4, alpha=0.45, label=r"Casals-TdC open half-disk $|{\omega}| < 2\omega_*$")
    ax1.add_patch(wedge2)
    ax1.plot([2.0 * wmin, 2.0 * wstar], [0.0, 0.0], color=RED, lw=3.2,
             label=r"real superradiant interval $2(\omega_{\min}, \omega_*)$")

    # delta_c points for m = 2
    dc2 = (2.0 * om_c, 0.0)
    dc1 = (2.0 * om_c, kap_c)
    dc0 = (2.0 * om_c, 2.0 * kap_c)
    ax1.plot(*dc2, "o", color=RED, ms=6.2, zorder=5)
    ax1.text(dc2[0] - 0.004, 0.011, r"$\delta_c = 2$ (boundary, renormalized)",
             fontsize=7.9, color=RED, ha="center")
    ax1.plot(*dc1, "o", color=TEAL, ms=6.2, zorder=5)
    ax1.text(dc1[0] - 0.005, dc1[1] - 0.008, r"$\delta_c = 1$ (inside, renormalized)",
             fontsize=7.9, color=TEAL, ha="right", va="top")
    ax1.plot(*dc0, "s", color=GREY, ms=5.5, zorder=5)
    ax1.text(dc0[0] + 0.006, dc0[1] - 0.002, r"$\delta_c = 0$ (outside $\mathcal{R}_2$)",
             fontsize=8.3, color=GREY, va="center")

    ax1.axhline(0.0, color="black", lw=0.7, alpha=0.5)
    ax1.axvline(0.0, color="black", lw=0.7, alpha=0.5)
    ax1.set_xlim(-0.145, 0.145)
    ax1.set_ylim(-0.015, 0.225)
    ax1.set_xlabel(r"$\mathrm{Re}\,\omega$")
    ax1.set_ylabel(r"$\mathrm{Im}\,\omega$")
    ax1.set_title(r"(a) $m=2$ UHP winding rectangle vs. Casals-TdC disk", fontsize=10.3)
    ax1.legend(loc="upper left", frameon=False, fontsize=7.9)

    # Right panel: m = 1..5 certified rectangles in scaled (Re w / m, Im w) plane + damped QNMs (mpmath)
    R_vals = [
        (1, 0.0634765625, "#1f5fa8", 86),
        (2, 0.1259765625, "#137a63", 477),
        (3, 0.1884765625, "#7b3fa0", 611),
        (4, 0.2500000000, "#d9730d", 1019),
        (5, 0.3125000000, "#b3261e", 2116),
    ]
    # Fundamental damped QNMs in Im w < 0 from 50-digit mpmath (verify_mpmath.txt)
    qnms = [
        (1, 0.316213106, -0.062528365),
        (2, 0.369469541, -0.061986686),
        (3, 0.585385458, -0.063273503),
        (4, 0.790291028, -0.063944033),
        (5, 0.990500213, -0.064302205),
    ]
    for m, Rm, col, _ in R_vals:
        ax2.fill([-Rm, Rm, Rm, -Rm], [0, 0, Rm, Rm], color=col, alpha=0.06)
        ax2.plot([-Rm, Rm, Rm, -Rm, -Rm], [0, 0, Rm, Rm, 0], color=col, lw=1.4,
                 label=rf"$m={m}$: $[-R_{m},R_{m}]\times[0,R_{m}]$ ($W=0$)")
    for m, wr, wi in qnms:
        col = next(c for mm, _, c, _ in R_vals if mm == m)
        ax2.plot(wr, wi, marker="*", ms=8.5, color=col, ls="none")
        if m == 1:
            ax2.text(wr - 0.018, wi - 0.018, rf"$m={m}$", fontsize=8.3, color=col, ha="right")
        elif m == 2:
            ax2.text(wr + 0.018, wi - 0.018, rf"$m={m}$", fontsize=8.3, color=col, ha="left")
        else:
            ax2.text(wr + 0.015, wi - 0.018, rf"$m={m}$", fontsize=8.3, color=col, ha="left")
    ax2.axhline(0.0, color="black", lw=0.8)
    ax2.axvline(0.0, color="black", lw=0.6, alpha=0.5)
    ax2.set_xlim(-0.35, 1.12)
    ax2.set_ylim(-0.115, 0.34)
    ax2.set_xlabel(r"$\mathrm{Re}\,\omega$")
    ax2.set_ylabel(r"$\mathrm{Im}\,\omega$")
    ax2.set_title(r"(b) Certified $m=1\ldots 5$ boxes ($W=0$) and damped QNMs", fontsize=10.3)
    ax2.text(0.45, -0.025, r"$\mathrm{Im}\,\omega < 0$ stars: 50-digit damped QNMs ($\ell=\max(m,2)$)",
             fontsize=8.1, color=GREY)
    ax2.legend(loc="upper right", frameon=False, fontsize=7.9)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "mode_stability_contour.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_beta_and_w()
    fig2_rects_2d()
    fig3_mode_stability()
    print("Generated 3 figures in", out_dir)
