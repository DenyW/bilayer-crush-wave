"""Quasi-static calibration of the mesoscale honeycomb.

Compresses the uniform specimen with a very heavy, slow moving wall and reports
the plateau stress, the densification strain estimate and the energy closure for
each mesh level.  This is the calibration the 1-D model is fed with; the family
law of solver1d/core.py was fitted to 3-D closed-cell foam and is not the
strength of a 2-D Voronoi honeycomb at the same relative density.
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

from fe.model import CaseSpec, build, sigma_of  # noqa: E402
from fe.post import read_glstat, read_rwforc  # noqa: E402

EXE = r"C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe"


def run(tag: str, per_wall: int, v0=2.0, strain=0.45, mu=100.0, ncpu=8,
        rho=300.0) -> dict:
    spec = CaseSpec(case=tag, order="U", wall_mode="beam", rho_u=rho, mu=mu,
                    vratio=v0 / 86.60254037844386,
                    end_time_override=strain * 0.1 / v0, gap=1e-6,
                    per_wall=per_wall)
    d = os.path.join(ROOT, "fe", "runs", tag, "U")
    os.makedirs(d, exist_ok=True)
    info = build(spec, os.path.join(d, "main.k"))
    t0 = time.time()
    subprocess.run([EXE, "i=main.k", f"ncpu={ncpu}"], cwd=d, capture_output=True)
    wall = time.time() - t0
    w = read_rwforc(os.path.join(d, "rwforc"))
    t = w[1][:, 0]
    Fi = -w[1][:, 1]
    A = spec.A
    eps = v0 * t / spec.H           # nominal strain (constant-velocity wall)
    out = {"tag": tag, "per_wall": per_wall, "rho": rho, "t": t, "Fi": Fi,
           "eps": eps, "elements": info["elements"], "wall_s": round(wall),
           "t_plate": info["layers"][0]["t"]}
    for lo, hi in ((0.05, 0.15), (0.10, 0.25), (0.15, 0.30)):
        m = (eps >= lo) & (eps <= hi)
        if m.sum() > 3:
            out[f"sigma_{lo:.2f}_{hi:.2f}"] = float(np.mean(Fi[m]) / A)
    g = read_glstat(os.path.join(d, "glstat"))
    ke0 = g["kinetic energy"][0]
    out["energy_closure"] = float(abs(g["total energy"][-1] - ke0) / ke0)
    out["hourglass"] = float(g["hourglass energy"][-1])
    out["IE"] = float(g["internal energy"][-1])
    return out


def main():
    args = sys.argv[1:]
    if args and args[0] == "density":
        rho = float(args[1])
        r = run("QS_rho%03d" % int(round(rho)), 5, rho=rho)
        sig = r.get("sigma_0.10_0.25", float("nan"))
        print("rho=%7.1f sigma_0.10_0.25=%.4f MPa elements=%d wall=%ds "
              "closure=%.2f%%" % (rho, sig / 1e6, r["elements"], r["wall_s"],
                                  100 * r["energy_closure"]), flush=True)
        p = os.path.join(ROOT, "data", "processed", "qs_density_%03d.json"
                         % int(round(rho)))
        json.dump({k: v for k, v in r.items() if not isinstance(v, np.ndarray)},
                  open(p, "w"), indent=2)
        return
    levels = [int(a) for a in args] or [4, 6, 8]
    rows = []
    for pw in levels:
        r = run("QS_pw%d" % pw, pw)
        rows.append(r)
        keys = {k: round(v / 1e6, 3) for k, v in r.items() if k.startswith("sigma_")}
        print(f"per_wall={pw:2d} elements={r['elements']:6d} wall={r['wall_s']:4d}s "
              f"t={r['t_plate']*1e3:.4f}mm  sigma[MPa]={keys}  "
              f"closure={r['energy_closure']:.2%} hg={r['hourglass']:.1e}", flush=True)
    sig = [r.get("sigma_0.10_0.25") for r in rows if r.get("sigma_0.10_0.25")]
    if len(sig) >= 2:
        print(f"mesh sensitivity of sigma_pl: "
              f"{100*(max(sig)-min(sig))/np.mean(sig):.1f} % between levels")
    print(f"family law sigma(300 kg/m3) = {sigma_of(300)/1e6:.2f} MPa")
    with open(os.path.join(ROOT, "data", "processed", "fe_quasistatic.json"), "w") as f:
        json.dump([{k: v for k, v in r.items() if not isinstance(v, np.ndarray)}
                   for r in rows], f, indent=2)


if __name__ == "__main__":
    main()
