"""S2: one-dimensional Lagrangian finite-difference continuum solver.

Explicit, staggered in time, with von Neumann-Richtmeyer artificial viscosity
and a radial-return elastic / perfectly-plastic / densifying constitutive law.
It is *not* a mass-spring chain: stress is carried by elements and the shock is
captured through the artificial viscosity, as required by Harrigan et al. (2010).
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.signal import butter, filtfilt

from . import core


@dataclass
class LResult:
    t: np.ndarray
    Fi: np.ndarray
    Ft: np.ndarray
    x_front: np.ndarray
    V_imp: np.ndarray
    energy: dict
    eps_history: np.ndarray
    x_nodes_history: np.ndarray
    t_history: np.ndarray
    stack: core.Stack
    M: float
    V0: float


def _grid(stack: core.Stack, N: int):
    counts = []
    left = N
    for i, l in enumerate(stack.layers):
        if i == len(stack.layers) - 1:
            n = left
        else:
            n = max(4, int(round(N * l.h / stack.H)))
            n = min(n, left - 4 * (len(stack.layers) - i - 1))
        counts.append(n)
        left -= n
    if left != 0:
        raise RuntimeError("grid allocation failed")
    dx0 = np.concatenate([np.full(n, l.h / n) for n, l in zip(counts, stack.layers)])
    rho = np.concatenate([np.full(n, l.mat.rho) for n, l in zip(counts, stack.layers)])
    E = np.concatenate([np.full(n, l.mat.E) for n, l in zip(counts, stack.layers)])
    sig = np.concatenate([np.full(n, l.mat.sigma) for n, l in zip(counts, stack.layers)])
    epsd = np.concatenate([np.full(n, l.mat.eps_d) for n, l in zip(counts, stack.layers)])
    return dx0, rho, E, sig, epsd, counts


def _update_stress(E, sig_y, epsd, Ed, eps, eps_p):
    """Vectorised radial return.  Compression positive."""
    trial = E * (eps - eps_p)
    sy = sig_y + Ed * np.maximum(eps_p - epsd, 0.0)
    elastic = trial <= sy
    out_sig = trial.copy()
    out_ep = eps_p.copy()
    pl = ~elastic
    if np.any(pl):
        ep0 = eps_p[pl]
        e = eps[pl]
        sy0 = sig_y[pl]
        ed = epsd[pl]
        Ee = E[pl]
        Edd = Ed[pl]
        # transition from plateau to densification
        trans = ep0 < ed
        # Case A: still on the plateau
        mask_plateau = trans & (e <= ed + sy0 / Ee)
        if np.any(mask_plateau):
            out_sig[np.where(pl)[0][mask_plateau]] = sy0[mask_plateau]
            out_ep[np.where(pl)[0][mask_plateau]] = e[mask_plateau] - sy0[mask_plateau] / Ee[mask_plateau]
        # Case B: densification (either already past eps_d, or crossing it)
        mask_dense = ~mask_plateau
        if np.any(mask_dense):
            s = (sy0[mask_dense] + Edd[mask_dense] * (e[mask_dense] - ed[mask_dense])) / (
                1.0 + Edd[mask_dense] / Ee[mask_dense])
            out_sig[np.where(pl)[0][mask_dense]] = s
            out_ep[np.where(pl)[0][mask_dense]] = e[mask_dense] - s / Ee[mask_dense]
    return out_sig, out_ep


def lowpass(t: np.ndarray, y: np.ndarray, fc: float, order: int = 4) -> np.ndarray:
    if fc <= 0 or len(t) < 20:
        return y.copy()
    dt = np.median(np.diff(t))
    fs = 1.0 / dt
    wn = min(0.99, 2.0 * fc / fs)
    b, a = butter(order, wn, btype="low")
    return filtfilt(b, a, y)


def simulate_lagrangian(stack: core.Stack, M: float, V0: float, N: int = 240,
                        cfl: float = 0.2, a1: float = 0.1, a2: float = 1.0,
                        Ed: float = core.E_D, t_end: float | None = None,
                        record_every: int = 20, track_every: int = 20,
                        debug: bool = False, boundary: str = "mass") -> LResult:
    A = stack.A
    dx0, rho, E, sigy, epsd, counts = _grid(stack, N)
    ne = len(dx0)
    x = np.concatenate([[0.0], np.cumsum(dx0)])
    m_e = rho * A * dx0
    m_node = np.empty(ne + 1)
    m_node[1:-1] = 0.5 * (m_e[:-1] + m_e[1:])
    m_node[0] = 0.5 * m_e[0]
    m_node[-1] = 0.5 * m_e[-1]
    M_eff = M + m_node[0]

    v = np.zeros(ne + 1)
    v[0] = V0
    V_M = V0
    X_M = x[0]
    contact = True
    eps_p = np.zeros(ne)
    u = np.zeros(ne)

    # initial acceleration (all zero except the first element shock)
    def accelerations(xn, vn, eps_pn):
        l = xn[1:] - xn[:-1]
        eps = 1.0 - l / dx0
        epsdot = -(vn[1:] - vn[:-1]) / dx0
        sg, _ = _update_stress(E, sigy, epsd, np.full(ne, Ed), eps, eps_pn)
        c0 = np.sqrt(E / rho)
        q = np.where(epsdot < 0.0,
                     rho * (a1 * c0 * dx0 * np.abs(epsdot) + a2 * (dx0 * epsdot) ** 2),
                     0.0)
        f = A * (sg + q)
        acc = np.zeros(ne + 1)
        acc[1:-1] = (f[:-1] - f[1:]) / m_node[1:-1]
        if contact:
            acc[0] = -f[0] / M_eff
        else:
            acc[0] = -f[0] / m_node[0]
        acc[-1] = 0.0
        return acc, f, eps, epsdot, sg, q

    c_wave = np.sqrt((E + Ed) / rho)
    cfl_dt = cfl * np.min(dx0 / c_wave)
    acc, f, eps, epsdot, sg, q = accelerations(x, v, eps_p)
    v_half = v.copy()
    x_wall = float(np.sum(dx0))

    t = 0.0
    ts, Fis, Fts, xfs, VMs = [], [], [], [], []
    t_hist, eps_hist, x_hist = [], [], []
    step = 0
    E0 = 0.5 * (M + m_node[0]) * V0 ** 2
    max_steps = 2_000_000

    while step < max_steps:
        dt = cfl * np.min(np.maximum(x[1:] - x[:-1], 1e-9 * dx0) / c_wave)
        # kick
        v_half = v_half + dt * acc
        # drift
        x = x + dt * v_half
        if boundary == "velocity":
            x[0] = V0 * (t + dt)
            v_half[0] = V0
        # wall node is fixed in space
        x[-1] = x_wall
        # impactor position
        if contact:
            X_M = x[0]
        else:
            X_M += V_M * dt
        # constitutive at the new geometry
        l = np.maximum(x[1:] - x[:-1], 1e-9 * dx0)
        eps = 1.0 - l / dx0
        epsdot = -(v_half[1:] - v_half[:-1]) / dx0
        sg, eps_p_new = _update_stress(E, sigy, epsd, np.full(ne, Ed), eps, eps_p)
        c0 = np.sqrt(E / rho)
        q = np.where(epsdot < 0.0,
                     rho * (a1 * c0 * dx0 * np.abs(epsdot) + a2 * (dx0 * epsdot) ** 2),
                     0.0)
        f = A * (sg + q)
        acc_new = np.zeros(ne + 1)
        acc_new[1:-1] = (f[:-1] - f[1:]) / m_node[1:-1]
        if boundary == "velocity":
            acc_new[0] = 0.0
        elif contact:
            acc_new[0] = -f[0] / M_eff
        else:
            acc_new[0] = -f[0] / m_node[0]
        acc_new[-1] = 0.0
        # internal energy (physical stress + viscous dissipation)
        u = u + (sg + q) * epsdot * dt / rho
        eps_p = eps_p_new
        acc = acc_new
        t += dt
        step += 1
        V_M = v_half[0] if contact else V_M

        if step % record_every == 0:
            ts.append(t)
            Fis.append(f[0] if boundary == "velocity" else (M * f[0] / M_eff if contact else 0.0))
            Fts.append(f[-1])
            mask = eps > 0.5 * epsd
            xf = x[np.where(mask)[0][-1] + 1] if np.any(mask) else 0.0
            xfs.append(xf)
            VMs.append(x[0])
        if step % track_every == 0:
            t_hist.append(t)
            eps_hist.append(eps.copy())
            x_hist.append(x.copy())
        if debug and step % 200 == 0:
            print(f"step {step:6d} t {t:.3e} eps[{eps.min():+.3f},{eps.max():.3f}] "
                  f"sig_max {sg.max()/1e6:.2f} MPa q_max {q.max()/1e6:.3f} MPa "
                  f"v_max {np.abs(v_half).max():.2f} f0 {f[0]/1e3:.2f} kN")
        if not np.isfinite(f).all():
            print(f"NONFINITE at step {step} t={t}")
            break

        if t_end is not None and t >= t_end:
            break
        if step > 100 and np.max(np.abs(v_half)) < 1e-6 * V0 and np.max(np.abs(epsdot)) < 1e-3:
            break

    t_arr = np.array(ts)
    Fi = np.array(Fis)
    Ft = np.array(Fts)
    xf = np.array(xfs)
    VM = np.array(VMs)
    KEf = 0.5 * M * (V_M ** 2) + 0.5 * np.sum(m_node * v_half ** 2)
    IEf = np.sum(m_e * u)
    energy = {"E0": E0, "kinetic": KEf, "internal": IEf,
              "total": KEf + IEf, "closure": (KEf + IEf - E0) / E0}
    return LResult(t=t_arr, Fi=Fi, Ft=Ft, x_front=xf, V_imp=VM, energy=energy,
                   eps_history=np.array(eps_hist), x_nodes_history=np.array(x_hist),
                   t_history=np.array(t_hist), stack=stack, M=M, V0=V0)
