"""Checks for T4 (densification estimate), T5 (elastic precursor) and T6 (design space)."""
from __future__ import annotations

import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from solver1d import core  # noqa: E402


def check_t4() -> None:
    U = core.uniform_stack()
    mu = 1.0
    M = mu * U.m_a
    VH = 0.0
    sig0 = core.densification_peak(U, M, VH)
    assert abs(sig0 - U.layers[0].mat.sigma) < 1e-9
    VH = 50.0
    sig = core.densification_peak(U, M, VH)
    assert sig > sig0 and math.isfinite(sig)
    # the densification increment is linear in VH and in sqrt(E_d)
    s1 = core.densification_peak(U, M, VH, E_d=core.E_D)
    s2 = core.densification_peak(U, M, VH, E_d=4 * core.E_D)
    inc1 = s1 - U.layers[0].mat.sigma * (1 + VH ** 2 / U.layers[0].mat.Vstar ** 2)
    inc2 = s2 - U.layers[0].mat.sigma * (1 + VH ** 2 / U.layers[0].mat.Vstar ** 2)
    assert abs(inc2 / inc1 - 2.0) < 1e-12
    print(f"T4 densification estimate: PASS (VH=50 m/s -> {sig/1e6:.2f} MPa)")


def check_t5() -> None:
    U = core.uniform_stack()
    mat = U.layers[0].mat
    Z = mat.Z
    Vy = mat.sigma / Z
    assert abs(Vy - 5.475) < 0.05, Vy
    ratio = 2 * Z * 10.0 / mat.sigma
    assert abs(ratio - 3.65) < 0.1, ratio
    # H2: the "7x" claim used an unclipped value at 5 m/s and doubled twice
    print(f"T5 Vy={Vy:.2f} m/s, 2ZV0/sigma at 10 m/s = {ratio:.2f} (not 7) : PASS")
    # Pi_e pair, AB vs BA, must exchange under the layer swap
    ab, ba = core.canonical_stack(0.3, 0.4)
    V0 = 10.0
    def pie(stack):
        return tuple(2 * l.h / math.sqrt(l.mat.E / l.mat.rho) / (stack.H / V0)
                     for l in stack.layers)
    p_ab, p_ba = pie(ab), pie(ba)
    assert abs(p_ab[0] - p_ba[1]) < 1e-12 and abs(p_ab[1] - p_ba[0]) < 1e-12
    print(f"T5 Pi_e AB={p_ab[0]:.4f},{p_ab[1]:.4f}; BA={p_ba[0]:.4f},{p_ba[1]:.4f} : PASS")


def check_t6() -> None:
    beta = core.ALPHA_D * core.RHO_BAR / core.RHO_S
    # r=1 -> omega1=lambda and the specific capacity is the reference value
    for lam in (0.2, 0.5, 0.8):
        ab, ba = core.canonical_stack(lam, 1.0 - 1e-12)
        s1 = ab.layers[0].mat.rho / ab.rho_bar
        s2 = ab.layers[1].mat.rho / ab.rho_bar
        w1 = (lam * s1 ** 1.5 * (1 - beta * s1)) / (
            lam * s1 ** 1.5 * (1 - beta * s1) + (1 - lam) * s2 ** 1.5 * (1 - beta * s2))
        assert abs(w1 - lam) < 1e-9
        cap = ab.layers[0].mat.sigma * ab.layers[0].mat.eps_d / ab.layers[0].mat.rho
        ref = core.SIGMA_U * (1 - beta) / core.RHO_BAR
        assert abs(cap / ref - 1) < 1e-9
    # density scaling of specific capacity: exponent 1/2 at small beta
    rho = 200.0
    m = core.family_material(rho)
    cap = m.sigma * m.eps_d / m.rho
    s = rho / core.RHO_BAR
    pred = core.SIGMA_U * s ** 0.5 * (1 - beta * s) / core.RHO_BAR
    assert abs(cap - pred) < 1e-6
    # H3: at 150 and 450 kg/m3 the ratio is not unity
    c1 = core.family_material(150).sigma * core.family_material(150).eps_d / 150
    c2 = core.family_material(450).sigma * core.family_material(450).eps_d / 450
    assert abs(c2 / c1 - 1) > 0.2, c2 / c1
    print(f"T6 equal-mass mapping and capacity scaling: PASS "
          f"(capacity ratio 450/150 = {c2/c1:.3f}, not 1)")


if __name__ == "__main__":
    check_t4()
    check_t5()
    check_t6()
    print("ALL T4/T5/T6 CHECKS PASSED")
