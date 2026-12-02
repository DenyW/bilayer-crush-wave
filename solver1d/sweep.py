"""Parameter sweep for the AB order and the uniform reference.

BA rows are *initial-shock only*: the exact impact-face stress at t=0 and the
distal force before wall arrival.  No BA distal peak or wall velocity is
reported, because the double-shock model is not validated (see derivation.md
section 3.5).
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from solver1d import core, event  # noqa: E402

MUS = (0.5, 1.0, 2.0, 5.0, 10.0)
VRS = (0.5, 1.0, 1.5, 2.0, 3.0)
LAMS = (0.2, 0.3, 0.5, 0.7)
RS = (0.25, 1.0 / 3.0, 0.5)


def fnum(x):
    return "" if x is None or (isinstance(x, float) and not math.isfinite(x)) else f"{x:.12g}"


def shock_peaks(r):
    """Peaks before wall arrival (exclude the densification stage)."""
    if r.events.get("wall") and r.events.get("t_wall") is not None:
        mask = r.t <= r.events["t_wall"] + 1e-15
    else:
        mask = np.ones_like(r.t, dtype=bool)
    return float(np.max(r.Fi[mask])), float(np.max(r.Ft[mask]))


def main() -> None:
    U = core.uniform_stack()
    vu = U.layers[0].mat.Vstar
    rows = []
    uniform = {}
    for mu in MUS:
        M = mu * U.m_a
        for vr in VRS:
            V0 = vr * vu
            r = event.simulate(U, M, V0)
            eta = core.eta_of(mu, V0, vu)
            uniform[(mu, vr)] = r
            fsh, ftsh = shock_peaks(r)
            rows.append(dict(
                model="U-S1", order="U", mu=mu, V0_over_VstarU=vr, eta=eta,
                lambda_soft=1.0, r_soft_hard=1.0,
                rho1=U.layers[0].mat.rho, rho2=U.layers[0].mat.rho,
                sigma1=U.layers[0].mat.sigma, sigma2=U.layers[0].mat.sigma,
                epsd1=U.layers[0].mat.eps_d, epsd2=U.layers[0].mat.eps_d,
                Vstar1=vu, Vstar2=vu, H=U.H, A=U.A,
                Fi_max=r.Fi_max, Ft_max=r.Ft_max,
                Fi_max_shock=fsh, Ft_max_shock=ftsh,
                Fi_max_dens=r.events.get("Fi_peak_densification"),
                Ft_max_dens=r.events.get("Ft_peak_densification"),
                Fi_max_over_A=r.Fi_max / U.A, Ft_max_over_A=r.Ft_max / U.A,
                Fi_max_shock_over_A=fsh / U.A, Ft_max_shock_over_A=ftsh / U.A,
                Fi_max_over_uniform=1.0, Ft_max_over_uniform=1.0,
                Fi_max_shock_over_uniform=1.0, Ft_max_shock_over_uniform=1.0,
                t_Fi_max=float(r.t[int(np.argmax(r.Fi))]),
                t_Ft_max=float(r.t[int(np.argmax(r.Ft))]),
                x_end=r.x1[-1], x1_end=r.x1[-1], x2_end=0.0,
                event=("wall" if r.events["wall"] else "arrest"),
                VH=r.events["V_wall"], V_lock=r.events["V_lock"],
                eta_wall=1 + 1 / (2 * mu), Fi0=core.Fi_homogeneous(0.0, V0, M, U.layers[0].mat, U.A),
                energy_error=r.energy["closure"], note="homogeneous reference"))

    for lam in LAMS:
        for rr in RS:
            ab, ba = core.canonical_stack(lam, rr)
            for mu in MUS:
                M = mu * ab.m_a
                for vr in VRS:
                    V0 = vr * vu
                    eta = core.eta_of(mu, V0, vu)
                    ref = uniform[(mu, vr)]
                    ref_fsh, ref_ftsh = shock_peaks(ref)
                    r = event.simulate(ab, M, V0)
                    eta_wall = core.AB_wall_eta(ab, M, vu)
                    fsh, ftsh = shock_peaks(r)
                    rows.append(dict(
                        model="AB-S1", order="AB", mu=mu, V0_over_VstarU=vr, eta=eta,
                        lambda_soft=lam, r_soft_hard=rr,
                        rho1=ab.layers[0].mat.rho, rho2=ab.layers[1].mat.rho,
                        sigma1=ab.layers[0].mat.sigma, sigma2=ab.layers[1].mat.sigma,
                        epsd1=ab.layers[0].mat.eps_d, epsd2=ab.layers[1].mat.eps_d,
                        Vstar1=ab.layers[0].mat.Vstar, Vstar2=ab.layers[1].mat.Vstar,
                        H=ab.H, A=ab.A,
                        Fi_max=r.Fi_max, Ft_max=r.Ft_max,
                        Fi_max_shock=fsh, Ft_max_shock=ftsh,
                        Fi_max_dens=r.events.get("Fi_peak_densification"),
                        Ft_max_dens=r.events.get("Ft_peak_densification"),
                        Fi_max_over_A=r.Fi_max / ab.A, Ft_max_over_A=r.Ft_max / ab.A,
                        Fi_max_shock_over_A=fsh / ab.A, Ft_max_shock_over_A=ftsh / ab.A,
                        Fi_max_over_uniform=r.Fi_max / ref.Fi_max,
                        Ft_max_over_uniform=r.Ft_max / ref.Ft_max,
                        Fi_max_shock_over_uniform=fsh / max(ref_fsh, 1e-30),
                        Ft_max_shock_over_uniform=ftsh / max(ref_ftsh, 1e-30),
                        t_Fi_max=float(r.t[int(np.argmax(r.Fi))]),
                        t_Ft_max=float(r.t[int(np.argmax(r.Ft))]),
                        x_end=r.x1[-1] + r.x2[-1], x1_end=r.x1[-1], x2_end=r.x2[-1],
                        event=("wall" if r.events["wall"] else ("interface" if r.events["interface"] else "arrest")),
                        VH=r.events["V_wall"], V_lock=r.events["V_lock"],
                        eta_wall=eta_wall,
                        Fi0=ab.A * ab.layers[0].mat.sigma * (
                            1 + V0 ** 2 / ab.layers[0].mat.Vstar ** 2),
                        energy_error=r.energy["closure"],
                        note="single-front AB"))
                    # BA: exact initial shock only
                    fba = ba.A * ba.layers[0].mat.sigma * (
                        1 + V0 ** 2 / ba.layers[0].mat.Vstar ** 2)
                    ftba = ba.A * ba.layers[1].mat.sigma
                    rows.append(dict(
                        model="BA-initial", order="BA", mu=mu, V0_over_VstarU=vr, eta=eta,
                        lambda_soft=lam, r_soft_hard=rr,
                        rho1=ba.layers[0].mat.rho, rho2=ba.layers[1].mat.rho,
                        sigma1=ba.layers[0].mat.sigma, sigma2=ba.layers[1].mat.sigma,
                        epsd1=ba.layers[0].mat.eps_d, epsd2=ba.layers[1].mat.eps_d,
                        Vstar1=ba.layers[0].mat.Vstar, Vstar2=ba.layers[1].mat.Vstar,
                        H=ba.H, A=ba.A,
                        Fi_max=fba, Ft_max=ftba,
                        Fi_max_shock=fba, Ft_max_shock=ftba,
                        Fi_max_dens="", Ft_max_dens="",
                        Fi_max_over_A=fba / ba.A, Ft_max_over_A=ftba / ba.A,
                        Fi_max_shock_over_A=fba / ba.A, Ft_max_shock_over_A=ftba / ba.A,
                        Fi_max_over_uniform=fba / ref.Fi_max,
                        Ft_max_over_uniform=ftba / ref.Ft_max,
                        Fi_max_shock_over_uniform=fba / max(ref_fsh, 1e-30),
                        Ft_max_shock_over_uniform=ftba / max(ref_ftsh, 1e-30),
                        t_Fi_max=0.0, t_Ft_max=0.0,
                        x_end="", x1_end="", x2_end="",
                        event="initial-shock-only", VH="", V_lock="",
                        eta_wall="", Fi0=ba.A * ba.layers[0].mat.sigma * (
                            1 + V0 ** 2 / ba.layers[0].mat.Vstar ** 2),
                        energy_error="",
                        note="BA distal response open; Fi is exact t=0 shock"))

    out = ROOT / "data" / "processed" / "sweep_1d.csv"
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for row in rows:
            w.writerow({k: (fnum(v) if isinstance(v, float) else v) for k, v in row.items()})
    print(f"wrote {len(rows)} rows to {out}")

    # quick summary
    ab_rows = [r for r in rows if r["model"] == "AB-S1"]
    bad = [r for r in ab_rows if isinstance(r["energy_error"], float) and abs(r["energy_error"]) > 0.01]
    print(f"AB rows={len(ab_rows)} energy failures={len(bad)}")
    if bad:
        for b in bad[:5]:
            print("  ", b["mu"], b["V0_over_VstarU"], b["lambda_soft"], b["r_soft_hard"],
                  b["energy_error"])


if __name__ == "__main__":
    main()
