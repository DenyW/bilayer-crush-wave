"""Generate the data figures from S1 / closed forms.  No hand-drawn data."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from solver1d import core, event  # noqa: E402

OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7.5,
                     "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "axes.linewidth": 0.8, "figure.dpi": 160})


def fig2_arrest() -> None:
    U = core.uniform_stack()
    vu = U.layers[0].mat.Vstar
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axes[0]
    for mu, c in [(1.0, "C0"), (3.0, "C1")]:
        vr = np.linspace(0.2, 3.5, 300)
        xa = mu * (np.sqrt(1 + vr ** 2) - 1)
        ax.plot(vr, xa, color=c, lw=1.4, label=f"closed form, $\\mu={mu:g}$")
        pts = [0.5, 1.0, 1.5, 2.0, 3.0]
        vals = []
        for v in pts:
            r = event.simulate(U, mu * U.m_a, v * vu)
            vals.append(min(r.x1[-1] / U.H, 1.0) if not r.events["wall"] else 1.0)
        ax.plot(pts, vals, "o", ms=3.5, mfc="none", color=c)
    ax.axhline(1.0, color="0.4", ls=":", lw=0.9)
    ax.set_xlabel(r"$V_0/V_*$")
    ax.set_ylabel(r"$x_a/H$")
    ax.set_ylim(0, 2.0)
    ax.legend(frameon=False)
    ax.set_title("(a) homogeneous: closed form and S1")

    ab, _ = core.canonical_stack(0.3, 0.4)
    ax = axes[1]
    for mu, c in [(1.0, "C0"), (2.0, "C1")]:
        vr = np.linspace(0.3, 3.0, 40)
        xs = []
        for v in vr:
            r = event.simulate(ab, mu * ab.m_a, v * vu)
            xs.append(min((r.x1[-1] + r.x2[-1]) / ab.H, 1.0) if not r.events["wall"] else 1.0)
        ax.plot(vr, xs, color=c, lw=1.4, label=f"AB, $\\mu={mu:g}$")
    ax.axhline(0.3, color="0.4", ls=":", lw=0.9)
    ax.text(0.05, 0.315, "interface", fontsize=7, color="0.35")
    ax.axhline(1.0, color="0.4", ls=":", lw=0.9)
    ax.set_xlabel(r"$V_0/V_*$")
    ax.set_ylabel(r"$x_{end}/H$")
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False)
    ax.set_title(r"(b) AB ($\lambda_s=0.3$, $r=0.4$)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig2_arrest.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig3_thresholds() -> None:
    lam = np.linspace(0.08, 0.92, 80)
    fig, ax = plt.subplots(figsize=(3.6, 2.9))
    for rr, c in [(0.25, "C0"), (0.4, "C1"), (0.6, "C2")]:
        vals = []
        for l in lam:
            ab, _ = core.canonical_stack(l, rr)
            mu = 1.0
            vals.append(core.AB_wall_eta(ab, mu * ab.m_a) / core.full_compaction_eta(mu))
        ax.plot(lam, vals, color=c, lw=1.4, label=f"$r={rr:g}$")
    ax.axhline(1.0, color="0.3", ls="--", lw=0.9, label="uniform")
    ax.set_xlabel(r"$\lambda_s$ (soft-layer fraction)")
    ax.set_ylabel(r"$\eta_{wall}^{AB}/\eta_{wall}^{U}$")
    ax.set_ylim(0.6, 1.25)
    ax.legend(frameon=False, ncol=2)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig3_thresholds.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig4_histories() -> None:
    U = core.uniform_stack()
    vu = U.layers[0].mat.Vstar
    ab, _ = core.canonical_stack(0.3, 0.4)
    mu, vr = 1.0, 1.5
    V0 = vr * vu
    ru = event.simulate(U, mu * U.m_a, V0)
    ra = event.simulate(ab, mu * ab.m_a, V0)
    taU = core.arrest_time(mu * U.m_a, V0, U.layers[0].mat, U.A)
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    ax.plot(ru.t / taU, ru.Fi / (U.A * core.SIGMA_U), color="C0", lw=1.3, label=r"$F_i$, uniform")
    ax.plot(ru.t / taU, ru.Ft / (U.A * core.SIGMA_U), color="C0", lw=1.3, ls="--", label=r"$F_t$, uniform")
    ax.plot(ra.t / taU, ra.Fi / (U.A * core.SIGMA_U), color="C3", lw=1.5, label=r"$F_i$, AB")
    ax.plot(ra.t / taU, ra.Ft / (U.A * core.SIGMA_U), color="C3", lw=1.5, ls="--", label=r"$F_t$, AB")
    fi0 = ab.A * ab.layers[0].mat.sigma * (1 + V0 ** 2 / ab.layers[0].mat.Vstar ** 2)
    ax.plot([0], [fi0 / (U.A * core.SIGMA_U)], "k*", ms=7, label="BA: exact $F_i(0)$")
    ax.set_xlabel(r"$t/t_{a,U}$")
    ax.set_ylabel(r"$F/(A\sigma_U)$")
    ax.legend(frameon=False, ncol=2)
    ax.set_xlim(0, 1.05 * max(ru.t[-1], ra.t[-1]) / taU)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig4_histories.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig5_map() -> None:
    ab, _ = core.canonical_stack(0.5, 0.25)
    U = core.uniform_stack()
    vu = U.layers[0].mat.Vstar
    mus = np.array([0.5, 1.0, 2.0, 5.0, 10.0])
    etas = np.array([0.25, 0.5, 1.0, 2.0, 4.0])
    Fi = np.zeros((len(etas), len(mus)))
    Ft = np.zeros_like(Fi)
    for i, eta in enumerate(etas):
        for j, mu in enumerate(mus):
            V0 = vu * np.sqrt(2 * eta / mu)
            ru = event.simulate(U, mu * U.m_a, V0)
            ra = event.simulate(ab, mu * ab.m_a, V0)
            mask = ra.t <= (ra.events["t_wall"] + 1e-15) if ra.events["wall"] else np.ones_like(ra.t, bool)
            mask_u = ru.t <= (ru.events["t_wall"] + 1e-15) if ru.events["wall"] else np.ones_like(ru.t, bool)
            Fi[i, j] = np.max(ra.Fi[mask]) / np.max(ru.Fi[mask_u])
            Ft[i, j] = np.max(ra.Ft[mask]) / np.max(ru.Ft[mask_u])
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for ax, data, title in [(axes[0], Fi, r"$F_{i,\max}^{AB}/F_{i,\max}^{U}$"),
                            (axes[1], Ft, r"$F_{t,\max}^{AB}/F_{t,\max}^{U}$")]:
        im = ax.pcolormesh(mus, etas, data, shading="nearest", cmap="RdBu_r",
                           norm=TwoSlopeNorm(vmin=0.2, vcenter=1.0, vmax=3.2))
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(r"$\mu$")
        ax.set_ylabel(r"$\eta$")
        ax.set_title(title)
        fig.colorbar(im, ax=ax, shrink=0.85)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig5_map.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig6_feasible() -> None:
    lam = np.linspace(0.05, 0.95, 70)
    rr = np.linspace(0.15, 0.85, 60)
    L, R = np.meshgrid(lam, rr)
    Z = np.zeros_like(L)
    mu = 1.0
    for i in range(L.shape[0]):
        for j in range(L.shape[1]):
            try:
                ab, _ = core.canonical_stack(L[i, j], R[i, j])
            except ValueError:
                Z[i, j] = np.nan
                continue
            Z[i, j] = core.AB_wall_eta(ab, mu * ab.m_a) / core.full_compaction_eta(mu)
    Z = np.ma.masked_invalid(Z)
    fig, ax = plt.subplots(figsize=(4.1, 3.1))
    cs = ax.contourf(L, R, Z, levels=np.linspace(0.55, 1.25, 15), cmap="viridis")
    ax.contour(L, R, Z, levels=[1.0], colors="w", linewidths=1.0)
    ax.set_xlabel(r"$\lambda_s$")
    ax.set_ylabel(r"$r=\rho_s/\rho_h$")
    ax.set_title(r"$\eta_{wall}^{AB}/\eta_{wall}^{U}$, $\mu=1$")
    fig.colorbar(cs, ax=ax, shrink=0.9)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig6_feasible.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig1_schematic() -> None:
    fig, ax = plt.subplots(figsize=(4.2, 1.9))
    ax.add_patch(plt.Rectangle((0.02, 0.25), 0.12, 0.5, fc="0.75", ec="k"))
    ax.add_patch(plt.Rectangle((0.14, 0.25), 0.30, 0.5, fc="#cfe3f3", ec="k"))
    ax.add_patch(plt.Rectangle((0.44, 0.25), 0.44, 0.5, fc="#f3d9c9", ec="k"))
    ax.axvline(0.88, color="k", lw=2)
    ax.text(0.08, 0.5, "M", ha="center", va="center")
    ax.text(0.29, 0.5, "layer 1\n(soft)", ha="center", va="center", fontsize=8)
    ax.text(0.66, 0.5, "layer 2\n(hard)", ha="center", va="center", fontsize=8)
    ax.annotate("", xy=(0.14, 0.12), xytext=(0.02, 0.12),
                arrowprops=dict(arrowstyle="->", lw=1.2))
    ax.text(0.08, 0.05, r"$V_0$", ha="center")
    ax.annotate("", xy=(0.86, 0.86), xytext=(0.80, 0.86), arrowprops=dict(arrowstyle="->"))
    ax.text(0.83, 0.90, r"$F_t$", ha="center")
    ax.annotate("", xy=(0.13, 0.72), xytext=(0.19, 0.72), arrowprops=dict(arrowstyle="->"))
    ax.text(0.16, 0.77, r"$F_i$", ha="center")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1_schematic.{ext}", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig1_schematic()
    fig2_arrest()
    fig3_thresholds()
    fig4_histories()
    fig5_map()
    fig6_feasible()
    print("figures written to", OUT)

