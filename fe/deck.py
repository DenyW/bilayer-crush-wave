"""LS-DYNA keyword writer for the mesoscale bilayer honeycomb model.

The deck is generated from the same material family and dimensionless groups as
the 1-D solver, so the two models describe the same physical stack:

    ma   = rho_bar * A * H          (A = W * B)
    M    = mu * ma                  (rigid impactor)
    V0   = (V0/V*_U) * V*_U

Units: SI (m, kg, s, Pa).  Layer 1 is the impact side (top, y = H).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from fe.geom import (mesh_network, seeds_jitter, seeds_lattice, voronoi_walls)

# --------------------------------------------------------------------------
# reference material system (identical to solver1d/core.py)
# --------------------------------------------------------------------------
RHO_BAR = 300.0
SIGMA_U = 3.0e6
RHO_S = 2700.0
E_S = 70.0e9
NU_S = 0.33
SIGMA_Y = 250.0e6
ETAN = 1.0e9
ALPHA_D = 2.0
C1 = 1.0                     # E/Es = (rho/rho_bar)^2 * C1  -> E_U = 1 GPa at 300
VSTAR_U = math.sqrt(0.75 * SIGMA_U / RHO_BAR)


def E_of(rho: float) -> float:
    """Young's modulus of the family law (E = 1 GPa at rho_bar)."""
    return 1.0e9 * (rho / RHO_BAR) ** 2


def sigma_of(rho: float) -> float:
    return SIGMA_U * (rho / RHO_BAR) ** 1.5


def epsd_of(rho: float) -> float:
    return 1.0 - ALPHA_D * rho / RHO_S


def fmt(v) -> str:
    """Right-align a value in a 10-character LS-DYNA field."""
    if isinstance(v, (int, np.integer)) and not isinstance(v, bool):
        return f"{int(v):10d}"
    if isinstance(v, str):
        return f"{v:>10s}"
    v = float(v)
    if v == 0.0:
        return f"{0.0:10.1f}"
    for p in (6, 5, 4, 3, 2, 1):
        s = f"{v:.{p}f}" if abs(v) < 1e6 else f"{v:.{p}E}"
        if len(s) <= 10:
            return f"{s:>10s}"
    s = f"{v:.3E}"
    while len(s) > 10 and s.count(".") and True:
        s = f"{v:.2E}"
        break
    return f"{s:>10s}"


def card(*vals) -> str:
    return "".join(fmt(v) for v in vals).rstrip() + "\n"


@dataclass
class CaseSpec:
    case: str
    order: str                # "AB", "BA" or "U"
    seed: int = 1
    dd: int = 20              # specimen width / cell size
    per_wall: int = 5         # elements per wall (mesh level)
    friction: float = 0.2
    jitter: float = 0.35
    lloyd: int = 2
    regular: bool = False     # True -> perfect hexagonal control
    rate: bool = False        # strain-rate sensitive wall material
    dd_cell: float = 4.0e-3   # cell size in m
    mu: float = 1.0
    vratio: float = 1.0       # V0 / V*_U
    h_soft: float = 0.05
    h_hard: float = 0.05
    rho_soft: float = 120.0
    rho_hard: float = 480.0
    A: float = 0.01
    gap: float = 4.0e-4
    t_plate: float = 2.0e-3
    end_factor: float = 3.0
    dt_out: float | None = None

    @property
    def H(self) -> float:
        return self.h_soft + self.h_hard

    @property
    def W(self) -> float:
        return self.dd * self.dd_cell

    @property
    def B(self) -> float:
        return self.A / self.W

    @property
    def ma(self) -> float:
        return RHO_BAR * self.A * self.H

    @property
    def M(self) -> float:
        return self.mu * self.ma

    @property
    def V0(self) -> float:
        return self.vratio * VSTAR_U

    def layer_dens(self) -> tuple[float, float]:
        if self.order == "AB":
            return self.rho_soft, self.rho_hard
        if self.order == "BA":
            return self.rho_hard, self.rho_soft
        return RHO_BAR, RHO_BAR

    def layer_h(self) -> tuple[float, float]:
        if self.order == "AB":
            return self.h_soft, self.h_hard
        if self.order == "BA":
            return self.h_hard, self.h_soft
        return self.H, 0.0

    def end_time(self) -> float:
        rho1 = self.layer_dens()[0]
        t_arrest = self.M * self.V0 / (self.A * sigma_of(rho1))
        t_pass = 0.8 * self.H / self.V0
        return self.end_factor * max(t_arrest, t_pass, 1e-4)


def build_deck(spec: CaseSpec, path: str) -> dict:
    """Assemble and write one .k deck.  Returns a summary dict."""
    rng = np.random.default_rng(1000 + spec.seed)
    W, H = spec.W, spec.H
    d = spec.dd_cell
    zc = 0.0

    nodes: list[tuple[float, float, float]] = []
    index: dict[tuple[int, int, int], int] = {}

    def node(x: float, y: float, z: float = 0.0) -> int:
        key = (round(x * 1e9), round(y * 1e9), round(z * 1e9))
        if key in index:
            return index[key]
        nodes.append((x, y, z))
        index[key] = len(nodes)
        return len(nodes)

    shells: list[tuple[int, tuple[int, ...]]] = []   # (pid, connectivity)
    parts: list[dict] = []
    sections: list[dict] = []
    materials: list[str] = []
    nsets: list[tuple[int, list[int]]] = []
    esets: list[tuple[int, list[int]]] = []

    # ---------------- specimen layers -----------------------------------
    y0 = 0.0
    layer_info = []
    pid = 1
    for k, (h, rho) in enumerate(zip(spec.layer_h(), spec.layer_dens())):
        if h <= 0:
            continue
        if spec.regular:
            seeds = seeds_lattice(W, h, d)
        else:
            seeds = seeds_jitter(W, h, d, rng, jitter=spec.jitter, lloyd=spec.lloyd)
            # keep the seeds inside the layer (jitter can push them out)
            seeds[:, 0] = np.clip(seeds[:, 0], 0.0, W)
            seeds[:, 1] = np.clip(seeds[:, 1], 0.0, h)
        net = voronoi_walls(W, h, seeds, d)
        t = rho * W * h / (RHO_S * net.total_length)
        nxy, edges = mesh_network(net, elem_size=d / spec.per_wall, min_per_wall=3)
        # snap y to the layer boundaries so that the interface is shared
        nxy[:, 1] = np.clip(nxy[:, 1], 0.0, h)
        tol = 1e-9
        nxy[np.abs(nxy[:, 1]) < 1e-6, 1] = 0.0
        nxy[np.abs(nxy[:, 1] - h) < 1e-6, 1] = h
        ids = [node(float(x), float(y + y0)) for x, y in nxy]
        eids = []
        for a, b in edges:
            shells.append((pid, (ids[a], ids[b], ids[b])))
        # element ids are assigned later in order; keep count
        first_eid = len(shells) - len(edges) + 1
        eids = list(range(first_eid, first_eid + len(edges)))
        parts.append(dict(pid=pid, secid=pid, mid=pid,
                          title=f"layer{k+1} rho={rho:.1f} t={t*1e3:.3f}mm"))
        sections.append(dict(secid=pid, t=t, type="shell"))
        materials.append(_mat_plas(pid, _realised(rho, t, net.total_length, W, h), rate=spec.rate))
        layer_info.append(dict(pid=pid, rho=rho, t=t, h=h, y0=y0, walls=len(net.walls),
                               elements=eids, nodes=ids))
        y0 += h
        pid += 1

    spec_nodes = [n for info in layer_info for n in info["nodes"]]

    # ---------------- rigid plates --------------------------------------
    t_p = spec.t_plate
    pid_imp, pid_sup = 90, 91
    # impactor: plate whose lower face sits at y = H + gap
    y_imp = H + spec.gap + t_p / 2
    imp_nodes = [
        node(0.0, y_imp, zc - spec.B / 2), node(W, y_imp, zc - spec.B / 2),
        node(W, y_imp, zc + spec.B / 2), node(0.0, y_imp, zc + spec.B / 2),
    ]
    shells.append((pid_imp, tuple(imp_nodes)))
    vol_imp = W * spec.B * t_p
    rho_imp = spec.M / vol_imp
    parts.append(dict(pid=pid_imp, secid=pid_imp, mid=pid_imp, title="impactor"))
    sections.append(dict(secid=pid_imp, t=t_p, type="shell"))
    materials.append(_mat_rigid(pid_imp, rho_imp))

    # support: plate whose upper face sits at y = 0
    y_sup = -t_p / 2
    sup_nodes = [
        node(0.0, y_sup, zc - spec.B / 2), node(W, y_sup, zc - spec.B / 2),
        node(W, y_sup, zc + spec.B / 2), node(0.0, y_sup, zc + spec.B / 2),
    ]
    shells.append((pid_sup, tuple(sup_nodes)))
    parts.append(dict(pid=pid_sup, secid=pid_sup, mid=pid_sup, title="support"))
    sections.append(dict(secid=pid_sup, t=t_p, type="shell"))
    materials.append(_mat_rigid(pid_sup, 7800.0, fixed=True))

    # ---------------- sets ----------------------------------------------
    spec_pids = [info["pid"] for info in layer_info]
    nsets.append((1, spec_nodes))          # specimen nodes (out-of-plane SPC)
    nsets.append((2, imp_nodes))           # impactor nodes
    nsets.append((3, sup_nodes))           # support nodes
    esets.append((1, [e for info in layer_info for e in info["elements"]]))
    psets = [(1, spec_pids), (4, [pid_imp]), (5, [pid_sup])]

    # centre-line elements for the x-t diagram
    centre = []
    for info in layer_info:
        for eid in info["elements"]:
            pid_, (a, b, _c) = shells[eid - 1]
            xm = 0.5 * (nodes[a - 1][0] + nodes[b - 1][0])
            ym = 0.5 * (nodes[a - 1][1] + nodes[b - 1][1])
            if abs(xm - W / 2) < 1.2 * d:
                centre.append((eid, ym))
    centre.sort(key=lambda p: p[1])
    centre = centre[:: max(1, len(centre) // 80)][:80]
    esets.append((2, [e for e, _ in centre]))

    # ---------------- write ---------------------------------------------
    out = []
    w = out.append
    endt = spec.end_time()
    dt = spec.dt_out or endt / 200.0
    w("*KEYWORD\n")
    w("*TITLE\n")
    w(f"{spec.case} {spec.order} seed{spec.seed} D/d={spec.dd} "
      f"rho1={spec.layer_dens()[0]:.1f} rho2={spec.layer_dens()[1]:.1f}\n")
    for blk, vals in (
            ("*CONTROL_TERMINATION", (endt, 0, 0.0, 0.0, 0.0)),
            ("*CONTROL_TIMESTEP", (0.0, 0.9, 0, 0.0, 0.0, 0, 0, 0)),
            ("*CONTROL_ENERGY", (2, 2, 2, 2)),
            ("*CONTROL_CONTACT", (0.1, 1.0, 2, 1, 1, 2, 1, 0)),
            ("*CONTROL_OUTPUT", (0, 0, 0, 0, 0, 0, 0, 0)),
            ("*DATABASE_GLSTAT", (dt, 0, 0, 0)),
            ("*DATABASE_MATSUM", (dt, 0, 0, 0)),
            ("*DATABASE_RCFORC", (dt, 0, 0, 0)),
            ("*DATABASE_SLEOUT", (dt, 0, 0, 0)),
            ("*DATABASE_ELOUT", (dt, 0, 0, 0)),
            ("*DATABASE_BINARY_D3PLOT", (endt / 40.0, 0, 0, 0, 0))):
        w(blk + "\n")
        w(card(*vals))
    w("*NODE\n")
    for i, (x, y, z) in enumerate(nodes, start=1):
        w(card(i, x, y, z))
    w("*ELEMENT_SHELL\n")
    for eid, (ppid, conn) in enumerate(shells, start=1):
        if len(conn) == 4:
            w(card(eid, ppid, conn[0], conn[1], conn[2], conn[3]))
        else:
            w(card(eid, ppid, conn[0], conn[1], conn[2]))
    for p in parts:
        w("*PART\n")
        w(f"{p['title']}\n")
        w(card(p["pid"], p["secid"], p["mid"], 0, 0, 0, 0, 0))
    for sec in sections:
        w("*SECTION_SHELL\n")
        w(card(sec["secid"], 2, 5.0 / 6.0, 5, 2, 0, 0, 0))
        w(card(sec["t"], sec["t"], sec["t"], sec["t"]))
    for m in materials:
        w(m)
    for sid, members in nsets:
        w("*SET_NODE_LIST\n")
        w(card(sid, 0, 0, 0, 0, 0))
        for k in range(0, len(members), 8):
            w(card(*members[k:k + 8]))
    for sid, members in esets:
        w("*SET_SHELL_LIST\n")
        w(card(sid, 0, 0, 0))
        for k in range(0, len(members), 8):
            w(card(*members[k:k + 8]))
    for sid, members in psets:
        w("*SET_PART_LIST\n")
        w(card(sid, 0, 0, 0, 0, 0, 0, 0))
        for k in range(0, len(members), 8):
            w(card(*members[k:k + 8]))

    # initial velocity on the impactor
    w("*INITIAL_VELOCITY\n")
    w(card(2, 0, 0, 0, 0))
    w(card(0.0, -spec.V0, 0.0, 0.0, 0.0, 0.0))
    # out-of-plane constraint for the specimen (plane-strain kinematics)
    w("*BOUNDARY_SPC_SET\n")
    w(card(1, 0, 0, 0, 1, 1, 1, 0))
    # support plate fully fixed
    w("*BOUNDARY_SPC_SET\n")
    w(card(3, 0, 1, 1, 1, 1, 1, 1))

    # contacts
    fs = spec.friction
    w("*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE\n")
    w("* impaction face contact: specimen (slave) vs impactor (master)\n")
    w(card(1, 4, 2, 2, 0, 0, 0, 0))          # ssid=node set? -> part sets
    w(card(fs, fs, 0.0, 0.0, 0.0, 0, 0.0, 0.0))
    w(card(0, 0, 0, 0, 0, 0, 0, 0))
    w(card(2, 0.1, 0, 0, 2, 3, 0, 100))
    w("*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE\n")
    w("* distal support contact\n")
    w(card(1, 5, 2, 2, 0, 0, 0, 0))
    w(card(fs, fs, 0.0, 0.0, 0.0, 0, 0.0, 0.0))
    w(card(0, 0, 0, 0, 0, 0, 0, 0))
    w(card(2, 0.1, 0, 0, 2, 3, 0, 100))
    w("*CONTACT_AUTOMATIC_SINGLE_SURFACE\n")
    w("* specimen self-contact\n")
    w(card(1, 0, 2, 0, 0, 0, 0, 0))
    w(card(fs, fs, 0.0, 0.0, 0.0, 0, 0.0, 0.0))
    w(card(0, 0, 0, 0, 0, 0, 0, 0))
    w(card(2, 0.1, 0, 0, 2, 3, 0, 100))
    w("*END\n")

    with open(path, "w", encoding="ascii", newline="\n") as f:
        f.write("".join(out))

    # part sets are needed by the contacts: ids 4 (impactor) and 5 (support)
    # (written as part sets with the same id for simplicity)
    summary = dict(case=spec.case, order=spec.order, seed=spec.seed, dd=spec.dd,
                   per_wall=spec.per_wall, W=spec.W, B=spec.B, H=spec.H, A=spec.A,
                   M=spec.M, V0=spec.V0, ma=spec.ma, end_time=endt,
                   nodes=len(nodes), elements=len(shells),
                   layers=[{k: v for k, v in info.items() if k not in ("elements", "nodes")}
                           for info in layer_info])
    return summary


def _realised(rho_target, t, total_len, W, h) -> float:
    return RHO_S * t * total_len / (W * h)


def _mat_plas(mid: int, rho_real: float, rate: bool) -> str:
    s = ["*MAT_PLASTIC_KINEMATIC\n"]
    src, srp = (40.0, 5.0) if rate else (0.0, 0.0)
    s.append(card(mid, rho_real, E_S, NU_S, SIGMA_Y, ETAN, 0.0, src, srp, 0.0, 0.0))
    return "".join(s)


def _mat_rigid(mid: int, rho: float, fixed: bool = False) -> str:
    s = ["*MAT_RIGID\n"]
    s.append(card(mid, rho, 210.0e9, 0.3, 0.0, 0.0, 0.0))
    if fixed:
        s.append(card(1.0, 7, 7))
    else:
        s.append(card(1.0, 5, 7))     # constrained x,z translation; all rotations
    return "".join(s)
