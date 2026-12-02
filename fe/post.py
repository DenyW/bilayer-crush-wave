"""Post-processing of the LS-DYNA ASCII databases.

Reads `glstat`, `rwforc`, `matsum` and (optionally) `elout` from one run
directory and returns

* the two end-force histories `Fi(t)` (moving wall) and `Ft(t)` (fixed wall),
* raw and zero-phase-filtered peaks at 1, 2, 5 and 10 x fe, fe = ce/H,
* the energy balance and its closure error,
* the hourglass fraction of the internal energy.

Sign convention: compression positive.  The moving wall pushes down (-y) and
the fixed wall reacts upward (+y); both are reported as positive magnitudes.
"""
from __future__ import annotations

import os
import re

import numpy as np
from scipy.signal import butter, filtfilt


def read_glstat(path: str) -> dict:
    """Parse the key/value blocks of the ASCII glstat file."""
    pat = re.compile(r"^\s*([A-Za-z][A-Za-z0-9 /()._#-]*?)\s*\.{2,}\s*([-\d.Ee+]+)")
    rows = []
    cur = {}
    for line in open(path, encoding="latin-1"):
        m = pat.match(line)
        if not m:
            continue
        key = m.group(1).strip().lower()
        try:
            val = float(m.group(2))
        except ValueError:
            continue
        if key.startswith("time") and "step" not in key and "per zone" not in key:
            if cur:
                rows.append(cur)
            cur = {"t": val}
        else:
            cur[key] = val
    if cur:
        rows.append(cur)
    keys = sorted({k for r in rows for k in r})
    return {k: np.array([r.get(k, np.nan) for r in rows]) for k in keys}


def read_rwforc(path: str):
    """Return {wall_id: (t, fx, fy, fz)} from the ASCII rwforc file."""
    per = {}
    for line in open(path, encoding="latin-1"):
        parts = line.split()
        if len(parts) < 5:
            continue
        try:
            tt = float(parts[0])
            wid = int(float(parts[1]))
            fn, fx, fy, fz = (float(parts[2]), float(parts[3]), float(parts[4]), float(parts[5]))
        except ValueError:
            continue
        per.setdefault(wid, []).append((tt, fn, fx, fy, fz))
    return {k: np.array(v) for k, v in per.items()}


def read_matsum_mass(path: str) -> dict:
    """Total mass per material from the last matsum block."""
    mass = {}
    mat = None
    for line in open(path, encoding="latin-1"):
        m = re.match(r"\s*mat\.#=\s*(\d+)", line)
        if m:
            mat = int(m.group(1))
            continue
        m = re.match(r".*mass\s*=\s*([\d.E+-]+)", line)
        if m and mat is not None:
            mass[mat] = float(m.group(1))
    return mass


def lowpass(t, y, f_cut, order=4):
    """Zero-phase Butterworth low-pass; returns y unchanged if f_cut <= 0."""
    if f_cut <= 0 or len(t) < 12:
        return y
    dt = float(np.median(np.diff(t)))
    fs = 1.0 / dt
    wn = min(f_cut / (fs / 2.0), 0.99)
    b, a = butter(order, wn, btype="low")
    return filtfilt(b, a, y)


def summarise(run_dir: str, fe_hz: float, frictions=()) -> dict:
    g = read_glstat(os.path.join(run_dir, "glstat"))
    walls = read_rwforc(os.path.join(run_dir, "rwforc"))
    res = {"run_dir": run_dir, "n_frames": len(g.get("t", []))}
    if "kinetic energy" in g:
        ke0 = g["kinetic energy"][0]
        res["KE0"] = float(ke0)
        res["KE_final"] = float(g["kinetic energy"][-1])
        res["IE_final"] = float(g["internal energy"][-1])
        res["hourglass_final"] = float(g["hourglass energy"][-1])
        tot = g["total energy"][-1]
        res["energy_closure"] = float(abs(tot - ke0) / ke0)
        res["hourglass_frac_IE"] = (res["hourglass_final"] / res["IE_final"]
                                    if res["IE_final"] else np.nan)
        res["t_end"] = float(g["t"][-1])
    if 1 in walls and 2 in walls:
        # the two walls are written independently and may carry a different
        # number of samples, so each series keeps its own time base
        tw1, Fi = walls[1][:, 0], -walls[1][:, 1]
        tw2, Ft = walls[2][:, 0], walls[2][:, 1]
        res["Fi_max_raw"] = float(np.nanmax(Fi))
        res["Ft_max_raw"] = float(np.nanmax(Ft))
        res["Fi_mean"] = float(np.trapezoid(Fi, tw1) / (tw1[-1] - tw1[0]))
        res["Ft_mean"] = float(np.trapezoid(Ft, tw2) / (tw2[-1] - tw2[0]))
        res["impulse_Fi"] = float(np.trapezoid(Fi, tw1))
        res["impulse_Ft"] = float(np.trapezoid(Ft, tw2))
        for mult in (1, 2, 5, 10):
            fc = mult * fe_hz
            res[f"Fi_max_f{mult}"] = float(np.nanmax(lowpass(tw1, Fi, fc)))
            res[f"Ft_max_f{mult}"] = float(np.nanmax(lowpass(tw2, Ft, fc)))
        res["t_Fi_max"] = float(tw1[int(np.nanargmax(Fi))])
        res["t_Ft_max"] = float(tw2[int(np.nanargmax(Ft))])
        res["M_V0"] = float(np.nan)
    else:
        res["Fi_max_raw"] = np.nan
        res["Ft_max_raw"] = np.nan
    return res



