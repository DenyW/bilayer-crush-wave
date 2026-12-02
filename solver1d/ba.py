"""S1-BA: three-region double-shock model for the hard-first (BA) order.

Regions
-------
A  crushed layer 1 (mass m1, velocity V1, includes the impactor)
B  intact layer 1 (mass mm, velocity Vm) between front 1 and the interface
C  crushed layer 2 (mass m2, velocity Vm; ideal bond at the interface)
D  virgin layer 2 (at rest, transmits sigma_pl2 to the wall)

The model is integrated numerically; no closed form is claimed.  It reduces to
the single-front solution when the two layers have equal properties.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp

from . import core
from .event import SimResult, _run_stage


def simulate_ba(stack: core.Stack, M: float, V0: float, E_d: float = core.E_D,
                n_samples: int = 500) -> SimResult:
    if len(stack.layers) != 2:
        raise ValueError("BA model requires two layers")
    l1, l2 = stack.layers
    if l1.mat.sigma <= l2.mat.sigma:
        raise ValueError("BA requires sigma1 > sigma2")
    A = stack.A
    rho1, s1, e1 = l1.mat.rho, l1.mat.sigma, l1.mat.eps_d
    rho2, s2, e2 = l2.mat.rho, l2.mat.sigma, l2.mat.eps_d
    h1, h2 = l1.h, l2.h

    def rhs(_t, y):
        x1, x2, V1, Vm, Esh = y
        m1 = rho1 * A * x1
        mm = max(rho1 * A * (h1 - x1), 1e-12)
        m2 = rho2 * A * max(x2 - h1, 0.0)
        ms = mm + m2
        c1 = (V1 - (1.0 - e1) * Vm) / e1
        c2 = Vm / e2
        Vmdot = A * ((s1 - s2) + rho1 * Vm ** 2 - rho2 * Vm ** 2 / e2) / ms
        V1dot = (-A * s2 - rho1 * A * c1 * (V1 - Vm)
                 - A * rho2 * Vm ** 2 / e2 - ms * Vmdot) / (M + m1)
        dEsh = 0.5 * A * rho1 * (V1 - Vm) ** 2 * c1 + 0.5 * A * rho2 * Vm ** 2 * c2
        return [c1, c2, V1dot, Vmdot, dEsh]

    def ev_interface(_t, y):
        return y[0] - h1
    ev_interface.terminal = True
    ev_interface.direction = 1

    def ev_wall(_t, y):
        return y[1] - h2
    ev_wall.terminal = True
    ev_wall.direction = 1

    def ev_arrest(_t, y):
        return y[2]
    ev_arrest.terminal = True
    ev_arrest.direction = -1

    tmax = 30.0 * max(e1 * h1 / max(V0, 1e-9), M * V0 / (A * s1))
    sol = solve_ivp(rhs, (0.0, tmax), [0.0, h1, V0, 0.0, 0.0], method="RK45",
                    rtol=1e-10, atol=1e-12,
                    events=[ev_interface, ev_wall, ev_arrest],
                    dense_output=True, max_step=tmax / 20)
    if sol.status == -1:
        raise RuntimeError(sol.message)
    tend = sol.t[-1]
    tt = np.linspace(0.0, tend, n_samples)
    yy = sol.sol(tt)
    x1, x2, V1, Vm, Esh = yy
    m1 = rho1 * A * x1
    ms = rho1 * A * (h1 - x1) + rho2 * A * np.maximum(x2 - h1, 0.0)
    # Fi = -M dV1/dt, recovered from the local accelerations
    Fi = np.empty_like(tt)
    for i in range(len(tt)):
        d = rhs(tt[i], yy[:, i])
        Fi[i] = -M * d[2]
    Ft = np.full_like(tt, A * s2)

    hit_if = len(sol.t_events[0]) > 0
    hit_wall = len(sol.t_events[1]) > 0
    hit_arr = len(sol.t_events[2]) > 0
    events = {"interface": bool(hit_if), "wall": bool(hit_wall), "arrest": bool(hit_arr),
              "t_interface": float(sol.t_events[0][0]) if hit_if else None,
              "t_wall": float(sol.t_events[1][0]) if hit_wall else None,
              "V_lock": float(V1[-1]), "V_wall": float("nan"),
              "x_arrest": float(x1[-1]) if hit_arr else None,
              "merge_loss": 0.0, "V_merge": float("nan")}

    E_merge = 0.0
    final_V = float(V1[-1])
    final_x1 = float(x1[-1])
    final_x2 = float(x2[-1])
    E_spring = 0.0

    if hit_if and not hit_wall and not hit_arr:
        # merge the crushed hard and soft regions, then continue the soft front
        iend = len(tt) - 1
        m1f = rho1 * A * h1
        m2f = rho2 * A * max(x2[iend] - h1, 0.0)
        V1f, Vmf = V1[iend], Vm[iend]
        Vmrg = (m1f * V1f + m2f * Vmf) / (m1f + m2f) if (m1f + m2f) > 0 else V1f
        E_merge = 0.5 * m1f * m2f / (m1f + m2f) * (V1f - Vmf) ** 2 if (m1f + m2f) > 0 else 0.0
        events["merge_loss"] = float(E_merge)
        events["V_merge"] = float(Vmrg)
        remaining = h2 - (x2[iend] - h1)
        M_eff = M + m1f + m2f
        if remaining > 1e-9 and Vmrg > 0:
            tmax2 = 20.0 * max(e2 * remaining / max(Vmrg, 1e-9),
                               M_eff * Vmrg / (A * s2))
            tt2, yy2, t2, hit_w2, hit_arr2 = _run_stage(
                l2.mat, A, M_eff, 0.0, Vmrg, tmax2, remaining, n_samples)
            x2b = yy2[0]
            V2 = yy2[1]
            Esh2 = yy2[2] + Esh[-1]
            Fi2 = M * A * (s2 + rho2 * V2 ** 2 / e2) / (M_eff + rho2 * A * x2b)
            Ft2 = np.full_like(V2, A * s2)
            ts = np.concatenate([tt, tt2 + tend])
            x1a = np.concatenate([x1, np.full_like(tt2, h1)])
            x2a = np.concatenate([x2, h1 + (x2[iend] - h1) + x2b])
            Va = np.concatenate([V1, V2])
            Fia = np.concatenate([Fi, Fi2])
            Fta = np.concatenate([Ft, Ft2])
            Esha = np.concatenate([Esh, Esh2])
            final_V = float(V2[-1])
            final_x2 = float(h1 + (x2[iend] - h1) + x2b[-1])
            events["V_wall"] = final_V if hit_w2 else float("nan")
            if hit_w2 and not hit_arr2:
                events["wall"] = True
                events["t_wall"] = float(tend + t2)
                # densification spring
                eps_eff = (e1 * h1 + e2 * h2) / stack.H
                Ld = max((1.0 - eps_eff) * stack.H, 1e-6)
                K = E_d * A / Ld
                m_tot = M + stack.m_a
                omega = math.sqrt(K / m_tot)
                dur = 0.5 * math.pi / omega
                tt3 = np.linspace(0.0, dur, max(20, n_samples // 3))
                u = final_V / omega * np.sin(omega * tt3)
                Ft3 = A * s2 * (1.0 + final_V ** 2 / l2.mat.Vstar ** 2) + K * u
                ts = np.concatenate([ts, tt3 + tend + t2 + 1e-15])
                x1a = np.concatenate([x1a, np.full_like(tt3, h1)])
                x2a = np.concatenate([x2a, np.full_like(tt3, h2)])
                Va = np.concatenate([Va, final_V * np.cos(omega * tt3)])
                Fia = np.concatenate([Fia, Ft3])
                Fta = np.concatenate([Fta, Ft3])
                Esha = np.concatenate([Esha, np.full_like(tt3, Esha[-1])])
                E_spring = 0.5 * m_tot * final_V ** 2
                final_V = 0.0
                events["Ft_peak_densification"] = float(np.max(Ft3))
            elif hit_arr2:
                events["arrest"] = True
                events["x_arrest"] = final_x2
        else:
            ts, x1a, x2a, Va, Fia, Fta, Esha = tt, x1, x2, V1, Fi, Ft, Esh
    else:
        ts, x1a, x2a, Va, Fia, Fta, Esha = tt, x1, x2, V1, Fi, Ft, Esh

    # energy budget
    E0 = 0.5 * M * V0 ** 2
    E_plast = A * s1 * e1 * min(final_x1, h1) + A * s2 * e2 * max(final_x2 - h1, 0.0)
    m_cons = rho1 * A * min(final_x1, h1) + rho2 * A * max(final_x2 - h1, 0.0)
    E_kin = 0.5 * (M + m_cons) * final_V ** 2
    E_tot = E_plast + Esha[-1] + E_kin + E_spring + E_merge
    energy = {"E0": E0, "plastic": E_plast, "shock": float(Esha[-1]),
              "kinetic": E_kin, "spring": E_spring, "merge": E_merge,
              "total": E_tot, "closure": (E_tot - E0) / E0}
    return SimResult(t=ts, x1=x1a, x2=x2a, V=Va, Fi=Fia, Ft=Fta,
                     events=events, energy=energy, stack=stack, M=M, V0=V0)
