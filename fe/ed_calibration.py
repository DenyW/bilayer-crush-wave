"""Densification-modulus calibration with lateral confinement.

The unconfined quasi-static run loses contact after ~25 % strain because the
crushed material is expelled sideways.  Here two rigid walls confine the
specimen laterally and the wall compresses it to 85 % strain, which gives the
densification branch `sigma(eps)` from which `E_d` is fitted.

`E_d` enters the 1-D distal-peak estimate of `solver1d/core.densification_peak`
as a linear modulus, so the fit reports the *secant* modulus of the rising branch
over a stated strain window.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fe.model import CaseSpec, build  # noqa: E402
from fe.post import read_glstat, read_rwforc  # noqa: E402

EXE = r"C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe"
OUT = os.path.join(ROOT, "data", "processed", "ed_calibration.json")


def add_lateral_walls(deck_path: str, width: float) -> None:
    """Insert two vertical rigid walls at x = 0 and x = width."""
    txt = open(deck_path, encoding="ascii").read()
    extra = []
    # left wall: normal +x (tail at x=0, head at x=+1)
    extra.append("*RIGIDWALL_PLANAR\n")
    extra.append("".join(f"{v:10s}" for v in []) or "")
    extra.append("%10d%10d%10d%10.1f%10.1f%10.1f%10.2f\n" %
                 (0, 0, 0, 0.0, 0.0, 0.0, 1.00))
    extra.append("%10.3f%10.3f%10.3f%10.3f%10.3f%10.3f%10.2f%10.1f\n" %
                 (0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0))
    # right wall: normal -x (tail at x=width, head at x=width-1)
    extra.append("*RIGIDWALL_PLANAR\n")
    extra.append("%10d%10d%10d%10.1f%10.1f%10.1f%10.2f\n" %
                 (0, 0, 0, 0.0, 0.0, 0.0, 1.00))
    extra.append("%10.3f%10.3f%10.3f%10.3f%10.3f%10.3f%10.2f%10.1f\n" %
                 (width, 0.0, 0.0, width - 1.0, 0.0, 0.0, 0.0, 0.0))
    txt = txt.replace("*END\n", "".join(extra) + "*END\n")
    open(deck_path, "w", encoding="ascii", newline="\n").write(txt)


def run(tag="ED_cal", per_wall=5, v0=10.0, strain=0.85, rho=300.0, ncpu=8):
    spec = CaseSpec(case=tag, order="U", wall_mode="beam", rho_u=rho, mu=100.0,
                    vratio=v0 / 86.60254037844386,
                    end_time_override=strain * 0.1 / v0, gap=1e-6,
                    per_wall=per_wall)
    d = os.path.join(ROOT, "fe", "runs", tag, "U")
    os.makedirs(d, exist_ok=True)
    info = build(spec, os.path.join(d, "main.k"))
    add_lateral_walls(os.path.join(d, "main.k"), spec.W)
    t0 = time.time()
    subprocess.run([EXE, "i=main.k", f"ncpu={ncpu}"], cwd=d, capture_output=True)
    wall = time.time() - t0
    w = read_rwforc(os.path.join(d, "rwforc"))
    t = w[1][:, 0]
    Fi = -w[1][:, 1]
    eps = v0 * t / spec.H
    sig = Fi / spec.A
    g = read_glstat(os.path.join(d, "glstat"))
    ke0 = g["kinetic energy"][0]
    out = {"tag": tag, "rho": rho, "v0": v0, "elements": info["elements"],
           "wall_s": round(wall),
           "closure": float(abs(g["total energy"][-1] - ke0) / ke0),
           "hourglass": float(g["hourglass energy"][-1]),
           "eps": eps, "sigma": sig}
    m = (eps > 0.10) & (eps < 0.25)
    out["sigma_pl"] = float(np.mean(sig[m]))
    # densification branch: fit a line to sigma(eps) above the knee
    knee = None
    for lo, hi in ((0.30, 0.45), (0.45, 0.60), (0.60, 0.75)):
        mm = (eps > lo) & (eps < hi)
        if mm.sum() > 5:
            slope = np.polyfit(eps[mm], sig[mm], 1)[0]
            out[f"Ed_{int(lo*100)}_{int(hi*100)}"] = float(slope)
    return out


def main():
    r = run()
    print(f"elements={r['elements']} wall={r['wall_s']}s closure={r['closure']:.2%} "
          f"hourglass={r['hourglass']:.1e}")
    print(f"sigma_pl = {r['sigma_pl']/1e6:.4f} MPa")
    for k in sorted(r):
        if k.startswith("Ed_"):
            print(f"{k} = {r[k]/1e6:.1f} MPa")
    json.dump({k: v for k, v in r.items() if not isinstance(v, np.ndarray)},
              open(OUT, "w"), indent=2)
    # also keep the curve for the figure
    np.savetxt(os.path.join(ROOT, "data", "processed", "ed_curve.csv"),
               np.c_[r["eps"], r["sigma"]], delimiter=",", header="eps,sigma",
               comments="")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
