"""Figure 8: filter sensitivity of the AB/BA peak ratio.

Each row is one design of the matrix, each column a filter level (raw, 1, 2 and
5 x fe, fe = ce/H for the foam-scale material).  The colour is log2 of the ratio,
so a sign change is visible as a crossing of the white unity contour: blue means
the soft-first order is lower, red means higher.
"""
from __future__ import annotations

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUMMARY = os.path.join(ROOT, "data", "processed", "fe_summary.csv")
MATRIX = os.path.join(ROOT, "fe", "validation_matrix.csv")
OUT = os.path.join(ROOT, "figures")
LEVELS = ("raw", "f1", "f2", "f5")
LABELS = ("raw", r"$1f_e$", r"$2f_e$", r"$5f_e$")


def main():
    lam = {}
    with open(MATRIX, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            lam[r["case"]] = float(r["lambda_soft"])
    rows = [r for r in csv.DictReader(open(SUMMARY, encoding="utf-8"))
            if r["case"].startswith("FE")]
    by = {}
    for r in rows:
        by.setdefault((r["case"], r["order"]), []).append(r)
    data = []
    for case in sorted({c for c, _ in by}, key=lambda c: (lam.get(c, 0), c)):
        ab, ba = by.get((case, "AB")), by.get((case, "BA"))
        if not ab or not ba:
            continue
        a, b = ab[-1], ba[-1]
        fi = [float(a[f"Fi_max_{k}"]) / float(b[f"Fi_max_{k}"]) for k in LEVELS]
        ft = [float(a[f"Ft_max_{k}"]) / float(b[f"Ft_max_{k}"]) for k in LEVELS]
        data.append((case, lam.get(case, np.nan), fi, ft))
    names = [d[0] for d in data]
    lamv = np.array([d[1] for d in data])
    fi = np.array([d[2] for d in data])
    ft = np.array([d[3] for d in data])

    norm = TwoSlopeNorm(vcenter=0.0, vmin=-1.2, vmax=1.2)
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 4.4), sharey=True)
    for ax, mat, title in ((axes[0], np.log2(fi), r"(a) impact face  $F_i$"),
                           (axes[1], np.log2(ft), r"(b) distal support  $F_t$")):
        im = ax.imshow(mat, cmap="RdBu_r", norm=norm, aspect="auto")
        ax.set_xticks(range(len(LEVELS)))
        ax.set_xticklabels(LABELS)
        ax.set_title(title, fontsize=10)
        ax.set_yticks(range(len(names)))
        ax.set_yticklabels([f"{n}  ($\\lambda$={l:.1f})" for n, l in zip(names, lamv)],
                           fontsize=8)
        # annotate the ratios themselves
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = 2 ** mat[i, j]
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7,
                        color="black" if abs(mat[i, j]) < 0.85 else "white")
        ax.set_xlabel("filter cut-off")
        for sp in ax.spines.values():
            sp.set_linewidth(0.5)
    cb = fig.colorbar(im, ax=axes, fraction=0.035, pad=0.02)
    cb.set_label(r"$\log_2(F^{AB}/F^{BA})$   (blue: soft-first lower)")
    fig.subplots_adjust(left=0.22, right=0.88, bottom=0.12, top=0.92, wspace=0.08)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"fig8_filter.{ext}"), dpi=220)
    print("wrote figures/fig8_filter.png / .pdf")
    # report the flips so the caption can be checked against the data
    for name, a, b in zip(names, fi, ft):
        s = lambda x: "+" if x > 1 else "-"
        if len({s(x) for x in a}) > 1 or len({s(x) for x in b}) > 1:
            print(f"  sign change in {name}: Fi {np.round(a,2)}  Ft {np.round(b,2)}")


if __name__ == "__main__":
    main()
