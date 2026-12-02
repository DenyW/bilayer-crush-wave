"""SymPy / SciPy verification of T1 (homogeneous) and T2 (AB layer-by-layer).

Run with the bundled Python.  Exits non-zero on the first failed assertion.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import sympy as sp
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from solver1d import core  # noqa: E402


def check_homogeneous_ode() -> None:
    M, V0, rho, A, sigma, eps, x = sp.symbols("M V0 rho A sigma eps x", positive=True)
    Vs2 = eps * sigma / rho
    y = 1 + rho * A * x / M
    W = (V0 ** 2 + Vs2) / y ** 2 - Vs2
    lhs = sp.Rational(1, 2) * (M + rho * A * x) * sp.diff(W, x) + rho * A * W + A * sigma * eps
    assert sp.simplify(lhs) == 0, sp.simplify(lhs)

    # arrest depth
    xa = sp.solve(sp.Eq(W, 0), x)
    xa = [s for s in xa if s.is_real]
    target = M / (rho * A) * (sp.sqrt(1 + V0 ** 2 / Vs2) - 1)
    assert any(sp.simplify(s - target) == 0 for s in xa), xa
    print("T1 ODE solution and arrest depth: PASS")


def check_arrest_time() -> None:
    # numeric quadrature of dt = eps*dx/V against M*V0/(A*sigma)
    M, V0, rho, A, sigma, eps = 0.3, 10.0, 300.0, 0.01, 3.0e6, 0.7777777778
    mat = core.Material(rho, 1e9, sigma, eps)
    xa = core.arrest_depth(M, V0, mat, A)
    f = lambda x: eps / math.sqrt(max(core.v2_homogeneous(x, M, V0, mat, A), 1e-30))
    t_num, err = quad(f, 0.0, xa * (1 - 1e-12), limit=400)
    t_closed = core.arrest_time(M, V0, mat, A)
    rel = abs(t_num - t_closed) / t_closed
    assert rel < 1e-6, (t_num, t_closed, rel)
    print(f"T1 arrest time: PASS (rel err {rel:.2e})")


def check_full_compaction() -> None:
    mu, eta = sp.symbols("mu eta", positive=True)
    # xa/H = mu*(sqrt(1+2*eta/mu)-1); xa=H -> eta = 1+1/(2mu)
    expr = sp.Eq(mu * (sp.sqrt(1 + 2 * eta / mu) - 1), 1)
    sol = sp.solve(expr, eta)
    assert sp.simplify(sol[0] - (1 + 1 / (2 * mu))) == 0
    print("T1 full-compaction threshold: PASS")


def check_AB_wall_threshold() -> None:
    # random-but-fixed family stacks: the closed-form q must be the root of VH(V0)=0
    for lam_s, r in [(0.2, 0.25), (0.3, 1 / 3), (0.5, 0.5), (0.7, 0.25), (0.4, 0.2)]:
        ab, _ = core.canonical_stack(lam_s, r, H=0.1, A=0.01)
        mu = 1.7
        M = mu * ab.m_a
        vu = core.family_material(core.RHO_BAR).Vstar
        q = core.AB_wall_condition_q(ab, mu, vu)
        V0q = vu * math.sqrt(q)
        vh = core.AB_wall_velocity(ab, M, V0q)
        assert math.isfinite(vh) and abs(vh) < 1e-6 * V0q + 1e-9, (lam_s, r, V0q, vh)
        # and one step below/above brackets the event
        lo = core.AB_wall_velocity(ab, M, 0.99 * V0q)
        hi = core.AB_wall_velocity(ab, M, 1.01 * V0q)
        assert math.isnan(lo) and math.isfinite(hi) and hi > 0.0
    print("T2 AB wall threshold (closed form == root of VH): PASS")


def check_AB_r1_limit() -> None:
    # at r=1 the bilayer must reproduce the homogeneous threshold
    for mu in (0.5, 1.0, 2.0, 10.0):
        stack = core.Stack([core.Layer(core.family_material(core.RHO_BAR), 0.037, "a"),
                            core.Layer(core.family_material(core.RHO_BAR), 0.063, "b")], 0.01)
        # r=1 but lambda differs; f1=lam, f2=1-lam
        q = core.AB_wall_condition_q(stack, mu)
        assert abs(q - (2 / mu + 1 / mu ** 2)) < 1e-12, (mu, q)
        eta = core.AB_wall_eta(stack, mu * stack.m_a)
        assert abs(eta - (1 + 1 / (2 * mu))) < 1e-12, (mu, eta)
    print("T2 r=1 homogeneous limit: PASS")


def check_lock_velocity() -> None:
    # V_L from the closed form vs the homogeneous V(x=h1)
    ab, _ = core.canonical_stack(0.3, 0.4, H=0.1, A=0.01)
    M = 0.71 * ab.m_a
    V0 = 1.3 * core.family_material(core.RHO_BAR).Vstar
    l1 = ab.layers[0]
    v_num = math.sqrt(max(core.v2_homogeneous(l1.h, M, V0, l1.mat, ab.A), 0.0))
    v_cl = core.AB_lock_velocity(ab, M, V0)
    assert abs(v_num - v_cl) < 1e-12, (v_num, v_cl)
    print("T2 lock-up velocity: PASS")


if __name__ == "__main__":
    check_homogeneous_ode()
    check_arrest_time()
    check_full_compaction()
    check_AB_wall_threshold()
    check_AB_r1_limit()
    check_lock_velocity()
    print("ALL T1/T2 CHECKS PASSED")
