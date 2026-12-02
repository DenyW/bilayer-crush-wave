"""Validation V1/V4/V6 for the event-driven solver (S1).

Writes a machine-readable summary to data/processed/validation_s1.csv and a
short markdown report to theory/validation.md.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from solver1d import core, event  # noqa: E402

rows = []
errs = []


def rec(case, mu, vr, value, ref, rel, eclose, note=""):
    rows.append(dict(case=case, mu=mu, V0_over_VstarU=vr, value=value, reference=ref,
                     rel_error=rel, energy_closure=eclose, note=note))
    if rel is not None and rel > 1e-6:
        errs.append((case, mu, vr, rel))


def main() -> None:
    U = core.uniform_stack()
    vu = U.layers[0].mat.Vstar
    for mu in (0.5, 1.0, 2.0, 5.0, 10.0):
        M = mu * U.m_a
        for vr in (0.5, 1.0, 1.5, 2.0, 3.0):
            V0 = vr * vu
            r = event.simulate(U, M, V0)
            xa = core.arrest_depth(M, V0, U.layers[0].mat, U.A)
            ta = core.arrest_time(M, V0, U.layers[0].mat, U.A)
            if r.events["wall"]:
                # compare V_H from the homogeneous closed form at x=H
                vh2 = core.v2_homogeneous(U.H, M, V0, U.layers[0].mat, U.A)
                ref = math.sqrt(max(vh2, 0.0))
                val = r.events["V_wall"]
                rel = abs(val - ref) / max(ref, 1e-12)
                rec("V1-wall", mu, vr, val, ref, rel, r.energy["closure"])
            else:
                rel = abs(r.events["x_arrest"] - xa) / max(xa, 1e-12)
                rec("V1-arrest-depth", mu, vr, r.events["x_arrest"], xa, rel,
                    r.energy["closure"])
                rel_t = abs(r.t[-1] - ta) / max(ta, 1e-12)
                rec("V1-arrest-time", mu, vr, r.t[-1], ta, rel_t, r.energy["closure"])

    # AB closed-form checks
    for lam in (0.2, 0.3, 0.5, 0.7):
        for rr in (0.25, 1 / 3, 0.5):
            ab, _ = core.canonical_stack(lam, rr)
            for mu in (0.5, 1.0, 2.0, 5.0):
                M = mu * ab.m_a
                for vr in (0.5, 1.0, 1.5, 2.0, 3.0):
                    V0 = vr * vu
                    r = event.simulate(ab, M, V0)
                    if r.events["interface"]:
                        vL = core.AB_lock_velocity(ab, M, V0)
                        rel = abs(r.events["V_lock"] - vL) / max(vL, 1e-12)
                        rec("V4-lock-velocity", mu, vr, r.events["V_lock"], vL, rel,
                            r.energy["closure"], f"lam={lam},r={rr:.4f}")
                    if r.events["wall"]:
                        vh = core.AB_wall_velocity(ab, M, V0)
                        rel = abs(r.events["V_wall"] - vh) / max(vh, 1e-12)
                        rec("V4-wall-velocity", mu, vr, r.events["V_wall"], vh, rel,
                            r.energy["closure"], f"lam={lam},r={rr:.4f}")
                    if abs(r.energy["closure"]) > 0.01:
                        errs.append(("V6-energy", mu, vr, r.energy["closure"]))

    out = ROOT / "data" / "processed" / "validation_s1.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    max_rel = max((abs(x["rel_error"]) for x in rows if x["rel_error"] is not None),
                  default=0.0)
    max_e = max((abs(e[3]) for e in errs if e[0] == "V6-energy"), default=0.0)
    print(f"cases={len(rows)} max_rel_error={max_rel:.3e} max_energy_error={max_e:.3e}")
    if errs:
        print("FAILURES:")
        for e in errs[:20]:
            print(" ", e)
        raise SystemExit(1)
    print("V1 / V4 / V6 PASS")


if __name__ == "__main__":
    main()
