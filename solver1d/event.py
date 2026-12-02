"""S1: event-driven semi-analytical solver for the homogeneous and AB stacks.

The state is (x, V, E_shock).  ``x`` is the consumed length, ``E_shock`` the
kinetic part of the shock dissipation,

    dE_shock/dt = (1/2) A rho V^3 / eps_d ,

which closes the energy budget exactly for the R-PP-L momentum equation.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math

import numpy as np
from scipy.integrate import solve_ivp

from . import core


@dataclass
class SimResult:
    t: np.ndarray
    x1: np.ndarray
    x2: np.ndarray
    V: np.ndarray
    Fi: np.ndarray
    Ft: np.ndarray
    events: dict
    energy: dict
    stack: core.Stack
    M: float
    V0: float

    @property
    def Fi_max(self) -> float:
        return float(np.max(self.Fi)) if len(self.Fi) else float("nan")

    @property
    def Ft_max(self) -> float:
        return float(np.max(self.Ft)) if len(self.Ft) else float("nan")


def _sample(sol, t0: float, t1: float, n: int):
    if t1 <= t0:
        return np.array([t0]), sol.sol(t0).reshape(-1, 1)
    tt = np.linspace(t0, t1, n)
    yy = sol.sol(tt)
    return tt, yy


def _stage_rhs(mat: core.Material, A: float, M_eff: float, m_prev: float):
    """RHS for one layer with entry mass M_eff = M + m_prev."""
    rho, sigma, eps = mat.rho, mat.sigma, mat.eps_d

    def rhs(_t, y):
        x, V, Esh = y
        denom = M_eff + rho * A * x
        dV = -(A * sigma + A * rho * V * V / eps) / denom
        dx = V / eps
        dEsh = 0.5 * A * rho * V ** 3 / eps
        return [dx, dV, dEsh]

    return rhs


def _run_stage(mat, A, M_eff, x0, V0, tmax, x_stop, n_samples=500):
    rhs = _stage_rhs(mat, A, M_eff, 0.0)
    y0 = [x0, V0, 0.0]

    def ev_stop(_t, y):
        return y[0] - x_stop

    ev_stop.terminal = True
    ev_stop.direction = 1

    def ev_arrest(_t, y):
        return y[1]

    ev_arrest.terminal = True
    ev_arrest.direction = -1

    sol = solve_ivp(rhs, (0.0, tmax), y0, method="RK45", rtol=1e-10, atol=1e-12,
                    events=[ev_stop, ev_arrest], dense_output=True, max_step=tmax / 20)
    if sol.status == -1:
        raise RuntimeError(f"stage integration failed: {sol.message}")
    tend = sol.t[-1]
    tt, yy = _sample(sol, 0.0, tend, n_samples)
    hit_stop = len(sol.t_events[0]) > 0 and abs(sol.t_events[0][0] - tend) < 1e-12 * max(tend, 1e-30)
    hit_arrest = len(sol.t_events[1]) > 0 and abs(sol.t_events[1][0] - tend) < 1e-12 * max(tend, 1e-30)
    return tt, yy, tend, hit_stop, hit_arrest


def simulate(stack: core.Stack, M: float, V0: float, E_d: float = core.E_D,
             n_samples: int = 500) -> SimResult:
    if len(stack.layers) not in (1, 2):
        raise ValueError("only one- and two-layer stacks are supported by S1")
    if len(stack.layers) == 2 and stack.layers[0].mat.sigma > stack.layers[1].mat.sigma:
        raise ValueError("BA order requires the double-shock solver (solver1d.ba)")

    A = stack.A
    l1 = stack.layers[0]
    m1_full = l1.mat.rho * A * l1.h
    ts, xs1, xs2, Vs, Fis, Fts, Eshs = [], [], [], [], [], [], []

    t0 = 0.0
    tmax = 20.0 * max(l1.mat.eps_d * l1.h / max(V0, 1e-9),
                      M * V0 / (A * l1.mat.sigma))
    tt, yy, t1, hit_stop, hit_arrest = _run_stage(
        l1.mat, A, M, 0.0, V0, tmax, l1.h, n_samples)
    x1 = yy[0]
    x2 = np.zeros_like(x1)
    V = yy[1]
    Esh = yy[2] + Eshs[-1] if Eshs else yy[2]
    Fi = M * A * (l1.mat.sigma + l1.mat.rho * V ** 2 / l1.mat.eps_d) / (M + l1.mat.rho * A * x1)
    Ft = np.full_like(V, A * l1.mat.sigma)
    ts.append(tt + t0); xs1.append(x1); xs2.append(x2); Vs.append(V)
    Fis.append(Fi); Fts.append(Ft); Eshs.append(Esh)

    events = {"interface": False, "wall": False, "arrest": bool(hit_arrest),
              "t_interface": None, "t_wall": None, "V_lock": float(V[-1]),
              "V_wall": float("nan"), "x_arrest": float(x1[-1]) if hit_arrest else None}
    final_V = float(V[-1])
    final_x1 = float(x1[-1])
    final_x2 = 0.0

    wall_arrival = False
    wall_layer = None
    t_wall_abs = None
    VH = float("nan")

    if len(stack.layers) == 2 and hit_stop and not hit_arrest:
        events["interface"] = True
        events["t_interface"] = float(t1)
        events["V_lock"] = float(V[-1])
        l2 = stack.layers[1]
        M_eff = M + m1_full
        tmax2 = 20.0 * max(l2.mat.eps_d * l2.h / max(final_V, 1e-9),
                           M_eff * final_V / (A * l2.mat.sigma))
        tt2, yy2, t2, hit_wall, hit_arr2 = _run_stage(
            l2.mat, A, M_eff, 0.0, final_V, tmax2, l2.h, n_samples)
        x2 = yy2[0]
        V2 = yy2[1]
        Esh2 = yy2[2] + Eshs[-1][-1]
        Fi2 = M * A * (l2.mat.sigma + l2.mat.rho * V2 ** 2 / l2.mat.eps_d) / (
            M_eff + l2.mat.rho * A * x2)
        Ft2 = np.full_like(V2, A * l2.mat.sigma)
        # duplicate the interface instant to render the force jump
        ts.append(np.concatenate([[0.0], tt2 + t1]))
        xs1.append(np.full(len(tt2) + 1, l1.h))
        xs2.append(np.concatenate([[0.0], x2]))
        Vs.append(np.concatenate([[final_V], V2]))
        Fis.append(np.concatenate([[Fi2[0]], Fi2]))
        Fts.append(np.concatenate([[Ft2[0]], Ft2]))
        Eshs.append(np.concatenate([[Eshs[-1][-1]], Esh2]))
        final_V = float(V2[-1]); final_x1 = l1.h; final_x2 = float(x2[-1])
        events["V_wall"] = final_V if hit_wall else float("nan")
        if hit_wall and not hit_arr2:
            wall_arrival = True
            wall_layer = l2
            t_wall_abs = float(t1 + t2)
            VH = final_V
        elif hit_arr2:
            events["arrest"] = True
            events["x_arrest"] = final_x2
    elif len(stack.layers) == 1 and hit_stop and not hit_arrest:
        wall_arrival = True
        wall_layer = l1
        t_wall_abs = float(t1)
        VH = final_V
        final_x1 = l1.h

    if wall_arrival:
        events["wall"] = True
        events["t_wall"] = t_wall_abs
        events["V_wall"] = VH
        # densification phase: rigid locked column on an elastic spring
        eps_eff = sum(l.mat.eps_d * l.h for l in stack.layers) / stack.H
        Ld = max((1.0 - eps_eff) * stack.H, 1e-6)
        K = E_d * A / Ld
        m_tot = M + stack.m_a
        omega = math.sqrt(K / m_tot)
        dur = 0.5 * math.pi / omega
        tt3 = np.linspace(0.0, dur, max(20, n_samples // 3))
        u = VH / omega * np.sin(omega * tt3)
        Ft3 = A * wall_layer.mat.sigma * (
            1.0 + VH ** 2 / wall_layer.mat.Vstar ** 2) + K * u
        Fi3 = Ft3
        ts.append(tt3 + t_wall_abs + 1e-15)
        xs1.append(np.full_like(tt3, final_x1))
        xs2.append(np.full_like(tt3, final_x2))
        Vs.append(VH * np.cos(omega * tt3))
        Fis.append(Fi3); Fts.append(Ft3)
        Eshs.append(np.full_like(tt3, Eshs[-1][-1]))
        final_V = 0.0
        events["Ft_peak_densification"] = float(np.max(Ft3))
        events["Fi_peak_densification"] = float(np.max(Fi3))

    t = np.concatenate(ts)
    x1a = np.concatenate(xs1)
    x2a = np.concatenate(xs2)
    Va = np.concatenate(Vs)
    Fia = np.concatenate(Fis)
    Fta = np.concatenate(Fts)
    Esha = np.concatenate(Eshs)

    # energy budget at the final state
    m_cons = l1.mat.rho * A * final_x1 + (
        stack.layers[1].mat.rho * A * final_x2 if len(stack.layers) == 2 else 0.0)
    E0 = 0.5 * M * V0 ** 2
    E_plast = A * l1.mat.sigma * l1.mat.eps_d * final_x1
    if len(stack.layers) == 2:
        E_plast += A * stack.layers[1].mat.sigma * stack.layers[1].mat.eps_d * final_x2
    E_kin = 0.5 * (M + m_cons) * final_V ** 2
    E_spring = 0.0
    if events.get("wall"):
        E_spring = 0.5 * (M + stack.m_a) * events["V_wall"] ** 2
        E_kin = 0.0
    E_tot = E_plast + Esha[-1] + E_kin + E_spring
    energy = {"E0": E0, "plastic": E_plast, "shock": float(Esha[-1]),
              "kinetic": E_kin, "spring": E_spring, "total": E_tot,
              "closure": (E_tot - E0) / E0}

    return SimResult(t=t, x1=x1a, x2=x2a, V=Va, Fi=Fia, Ft=Fta,
                     events=events, energy=energy, stack=stack, M=M, V0=V0)
