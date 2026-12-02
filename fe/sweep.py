"""Run the FE matrix defined in `fe/validation_matrix.csv`.

Each case is run for the AB order, the BA order and the equal-mass uniform
reference; the results are appended to `data/processed/fe_summary.csv` and the
raw ASCII databases stay in `data/raw/fe/<case>/<order>_<seed>/`.

Usage
    python fe/sweep.py --cases FE01 FE04 --orders AB BA U --seed 1
    python fe/sweep.py --all --seed 1 --jobs 2
"""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fe.model import CaseSpec, build, sigma_of, epsd_of, VSTAR_U  # noqa: E402
from fe.post import summarise  # noqa: E402

EXE = r"C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe"
MATRIX = os.path.join(ROOT, "fe", "validation_matrix.csv")
RAW = os.path.join(ROOT, "data", "raw", "fe")
PROC = os.path.join(ROOT, "data", "processed", "fe_summary.csv")


def read_matrix(path=MATRIX):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def one_case(row, order: str, seed: int, ncpu: int = 8, across: int = 2,
             per_wall: int = 5, dd_cell: float = 4.0e-3, run: bool = True) -> dict:
    css = {"FE": ""}
    case = row["case"]
    mu = float(row["mu"])
    vratio = float(row["V0_over_VstarU"])
    # geometry: lambda is the soft-layer thickness fraction
    lam = float(row["lambda_soft"])
    h_soft = float(row["h_soft"]) * 1e-3
    h_hard = float(row["h_hard"]) * 1e-3
    rho_soft = float(row["rho_soft"])
    rho_hard = float(row["rho_hard"])
    r = rho_soft / rho_hard
    dd = int(row.get("D_over_d", 20))
    spec = CaseSpec(case=case, order=order, seed=seed, mu=mu, vratio=vratio,
                    wall_mode="beam",
                    h_soft=h_soft, h_hard=h_hard, rho_soft=rho_soft,
                    rho_hard=rho_hard, dd=dd, dd_cell=dd_cell,
                    per_wall=per_wall, across=across, friction=float(row.get("friction", 0.2)))
    # bound the run time: the arrest and the wall-arrival peaks both occur well
    # inside 6 ms for this geometry
    spec.end_time_override = min(spec.end_time(), 6.0e-3)
    tag = f"{order}_s{seed}" + (f"_pw{per_wall}" if per_wall != 5 else "")
    outdir = os.path.join(RAW, case, tag)
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    info = build(spec, os.path.join(outdir, "main.k"))
    if not run:
        return {"case": case, "order": order, "seed": seed, "built": True, **info}
    log = subprocess.run([EXE, "i=main.k", f"ncpu={ncpu}"], cwd=outdir,
                         capture_output=True, text=True, errors="replace")
    ok = "termination time reached" in (log.stdout or "") or \
         "Normal termination" in (log.stdout or "")
    wall = time.time() - t0
    fe_hz = float(np.sqrt(1.0e9 / 300.0) / spec.H)
    res = summarise(outdir, fe_hz)
    res.update({"case": case, "order": order, "seed": seed, "ok": ok,
                "wall_s": round(wall, 1), "elements": info["elements"],
                "nodes": info["nodes"], "mu": mu, "V0_over_VstarU": vratio,
                "rho1": spec.layer_dens()[0], "rho2": spec.layer_dens()[1],
                "h1": spec.layer_h()[0], "h2": spec.layer_h()[1],
                "across": across, "per_wall": per_wall, "dd_cell": dd_cell,
                "friction": spec.friction, "M": spec.M, "V0": spec.V0,
                "A": spec.A, "H": spec.H, "mass_specimen": spec.ma})
    return res


def append_csv(rows, path=PROC):
    """Merge new rows into the summary CSV (never leaves ragged columns)."""
    if not rows:
        return
    old = []
    if os.path.exists(path):
        with open(path, newline="", encoding="utf-8") as f:
            old = list(csv.DictReader(f))
    merged = old + rows
    fields = sorted({k for r in merged for k in r})
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in merged:
            w.writerow({k: r.get(k, "") for k in fields})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", nargs="*", default=None)
    ap.add_argument("--orders", nargs="*", default=["AB", "BA", "U"])
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--ncpu", type=int, default=8)
    ap.add_argument("--across", type=int, default=1)
    ap.add_argument("--per-wall", type=int, default=5)
    ap.add_argument("--cell", type=float, default=4.0e-3)
    ap.add_argument("--no-run", action="store_true")
    ap.add_argument("--out", default=PROC)
    args = ap.parse_args()
    rows = read_matrix()
    if args.cases:
        rows = [r for r in rows if r["case"] in args.cases]
    out = []
    for r in rows:
        for order in args.orders:
            print(f"== {r['case']} {order} seed{args.seed}", flush=True)
            res = one_case(r, order, args.seed, ncpu=args.ncpu,
                           across=args.across, per_wall=args.per_wall,
                           dd_cell=args.cell, run=not args.no_run)
            out.append(res)
            print("   Fi_max={:.0f} kN  Ft_max={:.0f} kN  closure={:.2%}  "
                  "hg/IE={:.2%}".format(
                      res.get("Fi_max_raw", float('nan')) / 1e3,
                      res.get("Ft_max_raw", float('nan')) / 1e3,
                      res.get("energy_closure", float('nan')),
                      res.get("hourglass_frac_IE", float('nan'))), flush=True)
            append_csv([res], path=args.out)
    print(f"wrote {len(out)} rows to {args.out}")


if __name__ == "__main__":
    main()



