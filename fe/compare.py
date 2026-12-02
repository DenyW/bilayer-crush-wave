"""1-D vs mesoscale comparison for one case.

The 1-D model is fed the plateau stress **measured** in the quasi-static run of
the same geometry (`fe/quasistatic.py`), not the 3-D foam family law: a 2-D
Voronoi honeycomb at rho = 300 kg/m3 is about four times weaker than the family
law fitted to closed-cell aluminium foam, and comparing the two would test the
material law rather than the wave model.

Reported per case: Fi peak, Ft peak, arrest depth, energy closure, hourglass.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fe.post import read_glstat, read_rwforc, summarise  # noqa: E402
from solver1d import core  # noqa: E402
from solver1d.event import simulate  # noqa: E402

QS_JSON = os.path.join(ROOT, "data", "processed", "fe_quasistatic.json")
SIGMA_KEYS = ("sigma_0.10_0.25", "sigma_0.15_0.30", "sigma_0.05_0.15")


def measured_sigma() -> tuple[float, float]:
    """Return (sigma_pl, eps_d) measured on the mesoscale model."""
    if not os.path.exists(QS_JSON):
        raise FileNotFoundError("run fe/quasistatic.py first")
    rows = json.load(open(QS_JSON))
    rows.sort(key=lambda r: r["per_wall"])
    finest = rows[-1]
    sig = next(finest[k] for k in SIGMA_KEYS if k in finest)
    eps_path = os.path.join(ROOT, "data", "processed", "fe_quasistatic_epsd.json")
    eps_d = 0.78
    if os.path.exists(eps_path):
        eps_d = json.load(open(eps_path))["eps_d"]
    return float(sig), float(eps_d)


def one_dim(sigma, eps_d, rho, A, H, M, V0, E_d=core.E_D):
    mat = core.Material(rho=rho, E=1.0e9, sigma=sigma, eps_d=eps_d, name="FE-cal")
    stack = core.Stack([core.Layer(mat, H, "U")], A, "U")
    res = simulate(stack, M, V0, E_d=E_d)
    return res


def main(case_dir, rho=300.0, A=0.01, H=0.1, M=0.3, V0=86.60254037844386):
    sigma, eps_d = measured_sigma()
    print(f"measured sigma_pl = {sigma/1e6:.3f} MPa, eps_d = {eps_d:.3f}")
    r1 = one_dim(sigma, eps_d, rho, A, H, M, V0)
    print(f"1D:  Fi_max = {r1.Fi_max/1e3:8.2f} kN  Ft_max = {r1.Ft_max/1e3:8.2f} kN  "
          f"arrest x = {r1.events['x_arrest'] if r1.events['x_arrest'] else float('nan'):.4f} m  "
          f"t_arrest = {r1.t[-1]*1e3:.3f} ms")
    fe = summarise(case_dir, fe_hz=np.sqrt(1e9 / 300.0) / H)
    print(f"FE:  Fi_max = {fe['Fi_max_raw']/1e3:8.2f} kN  Ft_max = {fe['Ft_max_raw']/1e3:8.2f} kN  "
          f"(filtered 5fe: {fe['Fi_max_f5']/1e3:.2f} / {fe['Ft_max_f5']/1e3:.2f})  "
          f"closure = {fe['energy_closure']:.2%}  hg = {fe['hourglass_final']:.1e}")
    out = {"sigma_pl": sigma, "eps_d": eps_d,
           "Fi_1d": r1.Fi_max, "Ft_1d": r1.Ft_max,
           "Fi_fe": fe["Fi_max_raw"], "Fi_fe_f5": fe["Fi_max_f5"],
           "Ft_fe": fe["Ft_max_raw"], "Ft_fe_f5": fe["Ft_max_f5"],
           "xa_1d": r1.events["x_arrest"], "closure": fe["energy_closure"],
           "hourglass": fe["hourglass_final"]}
    p = os.path.join(ROOT, "data", "processed", "fe_vs_1d.json")
    json.dump(out, open(p, "w"), indent=2)
    print("wrote", p)


if __name__ == "__main__":
    d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        ROOT, "fe", "runs", "B2", "U")
    main(d)
