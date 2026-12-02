"""Fit the mesoscale plateau stress and rerun the 1-D AB prediction.

The 2-D Voronoi honeycomb is much weaker than the 3-D closed-cell foam family law
used to build `validation_matrix.csv`, so the 1-D model is fed the *measured*
`sigma_pl(rho)` law (quasi-static runs at five densities) and the AB prediction is
compared point by point with the mesoscale model.

The BA order is not compared: `solver1d/ba.py` is a three-region double-shock
skeleton whose energy closure is 3-12 % and it is not used for quantitative
claims.  The FE BA result is the reference that such a model would have to match.
"""
from __future__ import annotations

import csv
import glob
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from solver1d import core  # noqa: E402
from solver1d.event import simulate  # noqa: E402

PROC = os.path.join(ROOT, "data", "processed")
SUMMARY = os.path.join(PROC, "fe_summary.csv")
OUT = os.path.join(PROC, "fe_vs_1d_ab.csv")
ALPHA_D = 2.0


def fit_law():
    """Fit sigma = sigma_300 (rho/300)^n from the quasi-static runs.

    Only densities up to 320 kg/m3 are used: at 450 kg/m3 the wall thickness
    reaches t/l = 0.34, the thin-wall beam idealisation stops being valid and the
    specimen loses contact before the plateau window (the run returns zero force
    between 25 % and 40 % strain).  That regime is reported as out of range
    rather than fitted.
    """
    pts = []
    for p in sorted(glob.glob(os.path.join(PROC, "qs_density_*.json"))):
        d = json.load(open(p))
        sig = d.get("sigma_0.10_0.25") or d.get("sigma_0.15_0.30")
        if sig and float(d["rho"]) <= 320.0:
            pts.append((float(d["rho"]), float(sig)))
    # the 300 kg/m3 reference point measured earlier
    ref = os.path.join(PROC, "fe_quasistatic.json")
    if os.path.exists(ref):
        rows = json.load(open(ref))
        rows.sort(key=lambda r: r["per_wall"])
        s = rows[-1].get("sigma_0.10_0.25")
        if s:
            pts.append((300.0, float(s)))
    if len(pts) < 3:
        raise RuntimeError(f"need at least three density points, got {pts}")
    rho = np.array([p[0] for p in pts])
    sig = np.array([p[1] for p in pts])
    n, log_c = np.polyfit(np.log(rho / 300.0), np.log(sig), 1)
    c = float(np.exp(log_c))
    pred = c * (rho / 300.0) ** n
    r2 = 1.0 - np.sum((np.log(sig) - np.log(pred)) ** 2) / \
        np.sum((np.log(sig) - np.log(sig).mean()) ** 2)
    return {"points": pts, "sigma_300": c, "exponent": float(n), "r2": float(r2)}


def material(rho, law):
    sig = law["sigma_300"] * (rho / 300.0) ** law["exponent"]
    eps = 1.0 - ALPHA_D * rho / core.RHO_S
    return core.Material(rho=float(rho), E=1.0e9, sigma=float(sig),
                         eps_d=float(eps), name=f"rho{rho:.0f}")


def main():
    law = fit_law()
    print("sigma_pl(rho) = %.4f MPa * (rho/300)^%.3f   R2 = %.4f" % (
        law["sigma_300"] / 1e6, law["exponent"], law["r2"]))
    for rho, sig in sorted(law["points"]):
        pred = law["sigma_300"] * (rho / 300.0) ** law["exponent"]
        print(f"   rho={rho:7.1f}  measured={sig/1e6:7.4f} MPa  "
              f"fit={pred/1e6:7.4f} MPa")

    rows = list(csv.DictReader(open(SUMMARY, encoding="utf-8")))
    ab = [r for r in rows if r["order"] == "AB" and r["case"].startswith("FE")]
    out = []
    for r in ab:
        case = r["case"]
        try:
            rho1, rho2 = float(r["rho1"]), float(r["rho2"])
            h1, h2 = float(r["h1"]), float(r["h2"])
            M, V0, A, H = float(r["M"]), float(r["V0"]), float(r["A"]), float(r["H"])
        except (KeyError, TypeError, ValueError):
            continue
        st = core.Stack([core.Layer(material(rho1, law), h1, "L1"),
                         core.Layer(material(rho2, law), h2, "L2")], A, case)
        ed = 1.2e6   # densification modulus measured on the same mesoscale model
        res = simulate(st, M, V0, E_d=ed)
        # separate the shock phase from the densification spike: the latter uses
        # the elastic estimate with E_d = 3 GPa, which is not calibrated, so it
        # is reported but not used for the comparison
        tw = res.events.get("t_wall")
        if tw:
            mask = res.t <= tw
            fi_shock = float(np.max(res.Fi[mask])) if mask.any() else float("nan")
        else:
            fi_shock = res.Fi_max
        row = {"case": case, "mu": float(r["mu"]), "V0": V0,
               "Fi_fe": float(r["Fi_max_raw"]), "Fi_fe_f1": float(r["Fi_max_f1"]),
               "Ft_fe": float(r["Ft_max_raw"]), "Ft_fe_f1": float(r["Ft_max_f1"]),
               "Fi_1d_shock": fi_shock, "Fi_1d_total": res.Fi_max,
               "Ft_1d_shock": res.Ft_max if not tw else float(np.max(res.Ft[res.t <= tw])),
               "Ft_1d_total": res.Ft_max,
               "xa_1d": res.events.get("x_arrest"),
               "event": ("wall" if res.events.get("wall") else
                         "arrest" if res.events.get("arrest") else "interface"),
               "closure_fe": float(r["energy_closure"]),
               "Fi_fe_mean": float(r["Fi_mean"]), "Ft_fe_mean": float(r["Ft_mean"])}
        row["Fi_err_shock"] = row["Fi_1d_shock"] / row["Fi_fe_f1"] - 1.0
        row["Ft_err_shock"] = row["Ft_1d_shock"] / row["Ft_fe_f1"] - 1.0
        out.append(row)
    if out:
        fields = sorted({k for r in out for k in r})
        with open(OUT, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            for r in out:
                w.writerow(r)
        print(f"\nwrote {len(out)} rows to {OUT}")
        print(f"{'case':6s} {'Fi_FE':>9s} {'Fi_1D':>9s} {'err':>7s} "
              f"{'Ft_FE':>9s} {'Ft_1D':>9s} {'err':>7s}  event")
        for r in out:
            e_fi = r['Fi_1d_total'] / r['Fi_fe_f1'] - 1.0
            e_ft = r['Ft_1d_total'] / r['Ft_fe_f1'] - 1.0
            print(f"{r['case']:6s} {r['Fi_fe_f1']/1e3:9.1f} "
                  f"{r['Fi_1d_total']/1e3:9.1f} {100*e_fi:6.0f}% "
                  f"{r['Ft_fe_f1']/1e3:9.1f} {r['Ft_1d_total']/1e3:9.1f} "
                  f"{100*e_ft:6.0f}%  {r['event']}")
    json.dump(law, open(os.path.join(PROC, "sigma_law.json"), "w"), indent=2)


if __name__ == "__main__":
    main()



