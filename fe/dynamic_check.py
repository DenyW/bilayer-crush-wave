"""Dynamic check at matched dimensionless conditions.

Uses the plateau stress measured in `fe/quasistatic.py` to define V*, then runs
the mesoscale model at V0/V* = 1, mu = 1 (eta = 0.5, so the front should arrest
inside the specimen) for two mesh levels, and reports the force peaks, the
absorbed energy and the mesh sensitivity.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fe.model import CaseSpec, build  # noqa: E402
from fe.post import read_glstat, read_rwforc, summarise  # noqa: E402

EXE = r"C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe"


def run(tag, per_wall, mu=1.0, vratio=1.0, sigma=0.674e6, eps_d=0.78,
        rho=300.0, ncpu=8):
    vstar = float(np.sqrt(sigma * eps_d / rho))
    spec = CaseSpec(case=tag, order="U", wall_mode="beam", mu=mu,
                    vratio=vratio * vstar / 86.60254037844386,
                    per_wall=per_wall, gap=3e-4)
    d = os.path.join(ROOT, "fe", "runs", tag, "U")
    os.makedirs(d, exist_ok=True)
    info = build(spec, os.path.join(d, "main.k"))
    subprocess.run([EXE, "i=main.k", f"ncpu={ncpu}"], cwd=d, capture_output=True)
    fe = summarise(d, fe_hz=np.sqrt(1.0e9 / 300.0) / spec.H)
    w = read_rwforc(os.path.join(d, "rwforc"))
    t = w[1][:, 0]
    Fi = -w[1][:, 1]
    g = read_glstat(os.path.join(d, "glstat"))
    out = {"tag": tag, "per_wall": per_wall, "V0": spec.V0, "vstar": vstar,
           "elements": info["elements"], "Fi_max_kN": fe["Fi_max_raw"] / 1e3,
           "Fi_f5_kN": fe["Fi_max_f5"] / 1e3, "Ft_max_kN": fe["Ft_max_raw"] / 1e3,
           "Ft_f5_kN": fe["Ft_max_f5"] / 1e3,
           "KE0": fe["KE0"], "KE_final": fe["KE_final"], "IE": fe["IE_final"],
           "closure": fe["energy_closure"], "hourglass": fe["hourglass_final"],
           "t": t, "Fi": Fi}
    return out


def main():
    rows = [run("D_pw5", 5), run("D_pw8", 8)]
    for r in rows:
        print(f"per_wall={r['per_wall']} elements={r['elements']:6d} V0={r['V0']:.2f} "
              f"Fi={r['Fi_max_kN']:7.1f} kN (f5 {r['Fi_f5_kN']:6.1f})  "
              f"Ft={r['Ft_max_kN']:7.1f} kN (f5 {r['Ft_f5_kN']:6.1f})  "
              f"KE0={r['KE0']:.1f} J -> KE_end={r['KE_final']:.2f} J  IE={r['IE']:.1f} J  "
              f"closure={r['closure']:.2%} hg={r['hourglass']:.1e}")
    a, b = rows
    for k in ("Fi_max_kN", "Ft_max_kN", "Fi_f5_kN", "Ft_f5_kN"):
        d = abs(a[k] - b[k]) / max(a[k], b[k])
        print(f"mesh sensitivity {k}: {100*d:.1f} %")
    with open(os.path.join(ROOT, "data", "processed", "fe_dynamic_check.json"), "w") as f:
        json.dump([{k: v for k, v in r.items() if not isinstance(v, np.ndarray)}
                   for r in rows], f, indent=2)


if __name__ == "__main__":
    main()
