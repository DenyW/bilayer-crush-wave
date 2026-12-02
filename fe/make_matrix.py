"""Build the FE validation matrix from S1 predictions (no FE results).

The predicted values are targets for the mesoscale runs, not evidence.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from solver1d import core, event  # noqa: E402

CASES = [
    (1.0, 1.0, 0.3, 0.25), (1.0, 1.5, 0.3, 0.40), (1.0, 2.5, 0.3, 0.40),
    (2.0, 1.0, 0.5, 0.25), (2.0, 2.0, 0.5, 0.25), (2.0, 2.5, 0.5, 0.40),
    (5.0, 1.5, 0.2, 0.25), (5.0, 2.5, 0.2, 0.40), (10.0, 1.0, 0.7, 0.25),
    (10.0, 2.0, 0.7, 0.40), (1.0, 3.0, 0.7, 0.25), (2.0, 3.0, 0.2, 0.40),
    (0.5, 0.5, 0.5, 0.25), (0.5, 0.8, 0.7, 0.40),
]


def main() -> None:
    U = core.uniform_stack()
    vu = U.layers[0].mat.Vstar
    rows = []
    for i, (mu, vr, lam, rr) in enumerate(CASES, 1):
        ab, ba = core.canonical_stack(lam, rr)
        V0 = vr * vu
        M = mu * ab.m_a
        r_ab = event.simulate(ab, M, V0)
        r_u = event.simulate(U, mu * U.m_a, V0)
        mask = (r_ab.t <= r_ab.events["t_wall"] + 1e-15) if r_ab.events["wall"] else None
        fi_ab = (max(r_ab.Fi[mask]) if mask is not None else r_ab.Fi.max())
        ft_ab = (max(r_ab.Ft[mask]) if mask is not None else r_ab.Ft.max())
        if r_u.events["wall"]:
            mask_u = r_u.t <= r_u.events["t_wall"] + 1e-15
            fi_u = max(r_u.Fi[mask_u])
            ft_u = max(r_u.Ft[mask_u])
        else:
            fi_u = r_u.Fi.max()
            ft_u = r_u.Ft.max()
        fi0_ba = ba.A * ba.layers[0].mat.sigma * (1 + V0 ** 2 / ba.layers[0].mat.Vstar ** 2)
        rows.append(dict(
            case=f"FE{i:02d}", mu=mu, V0_over_VstarU=vr, lambda_soft=lam,
            r_soft_hard=rr, rho_soft=f"{ab.layers[0].mat.rho:.1f}",
            rho_hard=f"{ab.layers[1].mat.rho:.1f}",
            h_soft=f"{ab.layers[0].h*1e3:.1f}", h_hard=f"{ab.layers[1].h*1e3:.1f}",
            predicted_event_AB=("wall" if r_ab.events["wall"] else
                                ("interface-arrest" if r_ab.events["interface"] else "layer1-arrest")),
            predicted_Fi_AB_kN=f"{fi_ab/1e3:.2f}", predicted_Ft_AB_kN=f"{ft_ab/1e3:.2f}",
            predicted_Fi_BA0_kN=f"{fi0_ba/1e3:.2f}",
            predicted_Fi_U_shock_kN=f"{fi_u/1e3:.2f}",
            predicted_Ft_U_shock_kN=f"{ft_u/1e3:.2f}",
            runs="AB,BA,U x 3 seeds"))
    out = ROOT / "fe" / "validation_matrix.csv"
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(out.read_text())


if __name__ == "__main__":
    main()


