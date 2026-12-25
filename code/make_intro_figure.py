#!/usr/bin/env python3
"""Generate intuitive figures for intro/intro.md from archived certified results.

Usage: python3 make_intro_figure.py
Outputs:
  intro/figures/beta_gravity.png
  intro/figures/edge.png
"""
import glob
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(here, "..", "intro", "figures")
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
RED = "#b3261e"
GREY = "#5c626e"

PATCH_RX = re.compile(
    r"a=\[([\d.]+),([\d.]+)\]\s+beta in \[([\d.]+),([\d.]+)\]\s+\|W_CH\|>([\d.e+-]+)"
)


def make_beta_intro():
    files = sorted(glob.glob(os.path.join(res_dir, "scc_p2", "O2_s[0-9]*.txt")))
    allp = np.vstack([
        np.array([[float(v) for v in m.groups()] for m in PATCH_RX.finditer(open(f).read())])
        for f in files
    ])
    allp = allp[np.argsort(allp[:, 0])]

    fig, ax = plt.subplots(figsize=(8.0, 4.3))
    for a0, a1, b0, b1, _ in allp:
        ax.fill([a0, a1, a1, a0], [b0, b0, b1, b1], color=BLUE, ec=BLUE, lw=0.7, alpha=0.88)
    ax.axhline(0.5, color=RED, ls="--", lw=1.4)
    ax.text(0.06, 0.485, "border: one half (above: smooth enough; below: infinite slope energy)",
            color=RED, fontsize=9.5, va="top")

    ins = ax.inset_axes([0.16, 0.29, 0.54, 0.43])
    for a0, a1, b0, b1, _ in allp:
        ins.fill([a0, a1, a1, a0], [b0, b0, b1, b1], color=BLUE, ec=BLUE, lw=0.7, alpha=0.88)
    ins.set_xlim(0.04, 0.64)
    ins.set_ylim(0.0, 0.038)
    ins.set_title("certified values stay below 0.035", fontsize=9.2)
    ins.tick_params(labelsize=8.5)
    ins.spines["top"].set_visible(False)
    ins.spines["right"].set_visible(False)

    ax.set_xlim(0.03, 0.65)
    ax.set_ylim(0.0, 0.55)
    ax.set_xlabel("black hole spin (a/M)")
    ax.set_ylabel("quotient (fading rate / surface gravity)")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "beta_gravity.png"))
    plt.close(fig)


def make_edge_intro():
    fig, (left, right) = plt.subplots(1, 2, figsize=(8.6, 3.6))
    y = np.linspace(0, 1, 4001) ** 3
    left.plot(y, y ** 0.75, color=BLUE, lw=2.0)
    left.plot(y, y ** 0.25, color=RED, lw=2.0, ls="--")
    left.text(0.50, 0.45, "quotient 0.75 (smooth slope)", color=BLUE, fontsize=9.5)
    left.text(0.08, 0.96, "quotient 0.25 (steep slope)", color=RED, fontsize=9.5)
    left.set_xlabel("distance to the inner horizon")
    left.set_ylabel("metric ripple size")
    left.set_xlim(0, 1)
    left.set_ylim(0, 1.06)

    d = np.logspace(-5, 0, 400)
    for b, c, s in ((0.75, BLUE, "-"), (0.25, RED, "--")):
        right.plot(d, b * b * (1.0 - d ** (2.0 * b - 1.0)) / (2.0 * b - 1.0), color=c, lw=2.0, ls=s)
    right.set_xscale("log")
    right.set_xlim(1, 1e-5)
    right.set_ylim(0, 20)
    right.text(1.5e-4, 12.2, "quotient 0.25 (grows without limit)", color=RED, ha="right", fontsize=9.1)
    right.text(1.5e-3, 2.2, "quotient 0.75 (stays finite)", color=BLUE, ha="left", fontsize=9.2)
    right.set_xlabel("distance to the inner horizon")
    right.set_ylabel("accumulated slope energy")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "edge.png"))
    plt.close(fig)


if __name__ == "__main__":
    make_beta_intro()
    make_edge_intro()
    print("Generated intro figures in", out_dir)
