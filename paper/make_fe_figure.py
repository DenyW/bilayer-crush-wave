"""Figure 7: mesoscale ranking of the two orders against the soft-layer fraction.

Left panel: Fi and Ft ratios (AB/BA) for the twelve completed matrix cases,
plotted against the soft-layer thickness fraction lambda.
Right panel: the same ratios against the mass ratio, to show that lambda, not
mu, orders the points.
"""
from __future__ import annotations

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAIRS = os.path.join(ROOT, "data", "processed", "fe_pairs.csv")
MATRIX = os.path.join(ROOT, "fe", "validation_matrix.csv")
OUT = os.path.join(ROOT, "figures")


def main():
    lam = {}
    with open(MATRIX, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            lam[r["case"]] = float(r["lambda_soft"])
    rows = list(csv.DictReader(open(PAIRS, encoding="utf-8")))
    data = []
    for r in rows:
        c = r["case"]
        if c not in lam:
            continue
        data.append((lam[c], float(r["mu"]), float(r["Fi_ratio"]),
                     float(r["Ft_ratio"]), c))
    data.sort()
    lams = np.array([d[0] for d in data])
    mus = np.array([d[1] for d in data])
    fi = np.array([d[2] for d in data])
    ft = np.array([d[3] for d in data])

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6), sharey=True)
    for ax, x, xlabel, title in (
            (axes[0], lams, r"soft-layer fraction $\lambda$", "(a) against $\\lambda$"),
            (axes[1], mus, r"mass ratio $\mu$", "(b) against $\\mu$")):
        ax.axhline(1.0, color="0.4", lw=0.9, ls="--")
        ax.plot(x, fi, "o", ms=6, color="#1f4e79", label=r"$F_i^{AB}/F_i^{BA}$")
        ax.plot(x, ft, "s", ms=6, mfc="none", color="#c00000",
                label=r"$F_t^{AB}/F_t^{BA}$")
        ax.set_xlabel(xlabel)
        ax.set_yscale("log")
        ax.set_title(title, fontsize=10)
        ax.grid(True, which="both", lw=0.3, alpha=0.4)
    axes[0].set_ylabel("peak-force ratio  AB / BA")
    axes[0].legend(frameon=False, fontsize=8)
    for ax in axes:
        for xx, yy, c in zip(x, fi, [d[4] for d in data]):
            ax.annotate(c, (xx, yy), fontsize=6, xytext=(3, 4),
                        textcoords="offset points", color="0.35")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"fig7_ranking.{ext}"), dpi=220)
    print("wrote figures/fig7_ranking.png / .pdf")


if __name__ == "__main__":
    main()
