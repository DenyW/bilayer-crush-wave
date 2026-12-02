"""Build the mesoscale LS-DYNA model for one case.

Wall representation
-------------------
A 2-D honeycomb wall is a plate of thickness ``t`` (in-plane) and depth ``B``
(out-of-plane).  It is discretised as a strip of 4-node shells whose *in-plane
width* is also ``t`` and whose *shell thickness* is ``t``.  To recover the true
wall, the wall material is scaled by ``B/t``:

    E* = E B/t ,  sigma_y* = sigma_y B/t ,  rho* = rho B/t ,  nu unchanged

so that the membrane stiffness ``E* t^2 = E B t``, the bending stiffness
``E* t^4/12 = E B t^3/12`` and the mass ``rho* t^2 L = rho B t L`` all match the
real wall exactly.  The wave speed and the strain state are unchanged, and the
contact thickness seen by the solver is the physical ``t`` rather than ``B``
(which is what a shell of thickness ``B`` would wrongly report).

Strips are trimmed by ``t/2`` at both ends so that the strips meeting at a
vertex do not overlap.  The wall thickness is then solved from the *area*
closure so that the realised specimen mass equals ``rho_target W h`` exactly.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from fe.geom import mesh_network, seeds_jitter, seeds_lattice, voronoi_walls

# --------------------------------------------------------------------------
# reference material system (identical to solver1d/core.py)
# --------------------------------------------------------------------------
RHO_BAR = 300.0
SIGMA_U = 3.0e6
RHO_S = 2700.0
E_S = 70.0e9
NU_S = 0.33
SIGMA_Y = 250.0e6
ALPHA_D = 2.0
VSTAR_U = math.sqrt(0.75 * SIGMA_U / RHO_BAR)


def E_of(rho: float) -> float:
    return 1.0e9 * (rho / RHO_BAR) ** 2


def sigma_of(rho: float) -> float:
    return SIGMA_U * (rho / RHO_BAR) ** 1.5


def epsd_of(rho: float) -> float:
    return 1.0 - ALPHA_D * rho / RHO_S


def fmt(v) -> str:
    if isinstance(v, (int, np.integer)) and not isinstance(v, bool):
        return f"{int(v):10d}"
    if isinstance(v, str):
        return f"{v:>10s}"
    v = float(v)
    if v == 0.0:
        return f"{0.0:10.1f}"
    # keep at least one blank column between fields: a value that fills all 10
    # columns is read as a continuation of the previous number by some parsers
    for spec in ("{:.6G}", "{:.5G}", "{:.4G}", "{:.3G}", "{:.2E}", "{:.1E}"):
        s = spec.format(v)
        if len(s) <= 9:
            return s.rjust(10)
    return spec.format(v)[:9].rjust(10)


def card(*vals) -> str:
    """One LS-DYNA card line.

    The first field is capped at 9 characters so that the line always starts
    with a blank: LS-DYNA's keyword reader treats a data line that starts in
    column 1 as a (malformed) keyword command.
    """
    if not vals:
        return "\n"
    first = fmt(vals[0])
    if len(first.strip()) >= 10:
        for spec in ("{:.5G}", "{:.4G}", "{:.3G}", "{:.2E}", "{:.1E}"):
            s = spec.format(float(vals[0]))
            if len(s) <= 9:
                first = s.rjust(10)
                break
    out = first + "".join(fmt(v) for v in vals[1:])
    return out + "\n"


@dataclass
class CaseSpec:
    case: str
    order: str                # "AB", "BA" or "U"
    seed: int = 1
    dd: int = 20
    per_wall: int = 5
    across: int = 1           # elements across the wall thickness
    friction: float = 0.2
    jitter: float = 0.35
    lloyd: int = 2
    regular: bool = False
    rate: bool = False
    dd_cell: float = 4.0e-3
    mu: float = 1.0
    vratio: float = 1.0
    h_soft: float = 0.05
    h_hard: float = 0.05
    rho_soft: float = 120.0
    rho_hard: float = 480.0
    A: float = 0.01
    gap: float = 3.0e-4
    t_plate: float = 2.0e-3
    end_factor: float = 2.5
    wall_mode: str = "rigidwall"   # "rigidwall" (default), "beam" or "plate"
    rho_u: float | None = None       # uniform-layer density override
    split_parts: bool = True         # split wall network into two parts (contact)
    elform: int = 2                  # shell element formulation (2 = BT, 16 = fully integrated)
    end_time_override: float | None = None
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

    def layer_dens(self):
        if self.order == "AB":
            return self.rho_soft, self.rho_hard
        if self.order == "BA":
            return self.rho_hard, self.rho_soft
        r = self.rho_u if self.rho_u else RHO_BAR
        return r, r

    def layer_h(self):
        if self.order == "AB":
            return self.h_soft, self.h_hard
        if self.order == "BA":
            return self.h_hard, self.h_soft
        return self.H, 0.0

    def end_time(self) -> float:
        if self.end_time_override:
            return float(self.end_time_override)
        rho1 = self.layer_dens()[0]
        t_arrest = self.M * self.V0 / (self.A * sigma_of(rho1))
        t_pass = 0.8 * self.H / self.V0
        return self.end_factor * max(t_arrest, t_pass, 2e-4)


class Builder:
    def __init__(self, spec: CaseSpec):
        self.s = spec
        self.nodes: list[tuple[float, float, float]] = []
        self.index: dict[tuple[int, int, int], int] = {}
        self.shells: list[tuple[int, tuple[int, ...]]] = []
        self.beams: list[tuple[int, tuple[int, ...]]] = []
        self._orient: int | None = None
        self.parts: list[dict] = []
        self.sections: list[dict] = []
        self.materials: list[tuple[int, str]] = []
        self.nsets: list[tuple[int, list[int]]] = []
        self.esets: list[tuple[int, list[int]]] = []
        self.psets: list[tuple[int, list[int]]] = []
        self.layer_t: list[float] = []

    # -- primitives --------------------------------------------------------
    def node(self, x, y, z=0.0) -> int:
        key = (round(x * 1e9), round(y * 1e9), round(z * 1e9))
        if key in self.index:
            return self.index[key]
        self.nodes.append((x, y, z))
        self.index[key] = len(self.nodes)
        return len(self.nodes)

    def quad(self, pid, a, b, c, d) -> int:
        self.shells.append((pid, (a, b, c, d)))
        return len(self.shells)

    def beam(self, pid, n1, n2, orient) -> int:
        self.beams.append((pid, (n1, n2, orient)))
        return len(self.beams)

    def orient_node(self) -> int:
        """A single node off the model plane, used as beam orientation node."""
        if self._orient is None:
            self._orient = self.node(self.s.W / 2, 0.0, 10.0 * self.s.B)
        return self._orient

    # -- specimen layer ----------------------------------------------------
    def add_layer(self, pid: int, rho: float, h: float, y0: float, rng):
        s = self.s
        if s.regular:
            seeds = seeds_lattice(s.W, h, s.dd_cell)
        else:
            seeds = seeds_jitter(s.W, h, s.dd_cell, rng, jitter=s.jitter, lloyd=s.lloyd)
            seeds[:, 0] = np.clip(seeds[:, 0], 0.0, s.W)
            seeds[:, 1] = np.clip(seeds[:, 1], 0.0, h)
        net = voronoi_walls(s.W, h, seeds, s.dd_cell)
        # drop junction debris: very short walls would control the time step
        keep = net.length >= 0.30 * s.dd_cell
        net.walls = [w for w, k in zip(net.walls, keep) if k]
        net.length = net.length[keep]
        L = net.walls
        lengths = net.length
        B = s.B
        # solve t from the trimmed-strip area closure:
        #   area = sum_i (L_i - t) * t = rho_target * W * h / rho_s
        target = rho * s.W * h / RHO_S
        beam_mode = (s.wall_mode == "beam")
        t = target / lengths.sum()
        for _ in range(6):
            if beam_mode:
                area = (t * lengths).sum()      # beams keep the full wall length
            else:
                area = (t * (lengths - t)).sum()  # strips are trimmed at both ends
            t *= target / max(area, 1e-18)
        if beam_mode:
            area = (t * lengths).sum()
        else:
            area = (t * (lengths - t)).sum()
        n = max(2, int(round(s.per_wall)))
        across = max(1, int(s.across))
        eids = []
        layer_nodes = set()
        shortest = 1e9
        beam = s.wall_mode == "beam"
        pid_b = (pid + 50) if s.split_parts else pid
        for iwall, ((ia, ib), Li) in enumerate(zip(L, lengths)):
            pa, pb = net.xy[ia], net.xy[ib]
            e = pb - pa
            u = e / np.linalg.norm(e)
            nrm = np.array([-u[1], u[0]])
            if s.wall_mode == "beam":
                # beams must share the Voronoi vertices, otherwise the network
                # falls apart into unconnected wall segments
                a0, a1 = pa, pb
            else:
                a0 = pa + u * (t / 2.0)
                a1 = pb - u * (t / 2.0)
            length = float(np.dot(a1 - a0, u))
            if length <= 1e-9:
                continue
            nseg = max(2, int(np.ceil(length / (s.dd_cell / s.per_wall))))
            shortest = min(shortest, length / nseg)
            if beam:
                prev = None
                for k in range(nseg + 1):
                    q = a0 + (a1 - a0) * (k / nseg)
                    cur = self.node(q[0], q[1] + y0)
                    layer_nodes.add(cur)
                    if prev is not None:
                        p_use = pid if (iwall % 2 == 0) else pid_b
                        eids.append(self.beam(p_use, prev, cur, self.orient_node()))
                    prev = cur
                continue
            prev = None
            for k in range(nseg + 1):
                q = a0 + (a1 - a0) * (k / nseg)
                row = []
                for j in range(across + 1):
                    off = -t / 2.0 + t * j / across
                    nid = self.node(q[0] + nrm[0] * off,
                                    q[1] + y0 + nrm[1] * off)
                    layer_nodes.add(nid)
                    row.append(nid)
                if prev is not None:
                    p_use = pid if (iwall % 2 == 0) else pid_b
                    for j in range(across):
                        eids.append(self.quad(p_use, prev[j], prev[j + 1],
                                              row[j + 1], row[j]))
                prev = row
        for p_add in ([pid, pid_b] if s.split_parts else [pid]):
            self.parts.append(dict(pid=p_add, secid=pid, mid=p_add,
                                   title=f"L{p_add} rho={rho:.1f} t={t*1e3:.4f}mm n={len(eids)}"))
            self.materials.append((p_add, _mat_plas(p_add, RHO_S * B / t, B / t, s.rate)))
        self.sections.append(dict(secid=pid, t=t, B=B,
                                   kind="beam" if s.wall_mode == "beam" else "shell"))
        self.layer_t.append(t)
        return dict(pid=pid, rho=rho, t=t, h=h, y0=y0, walls=len(L),
                    area=float(area), elements=eids, min_elem=shortest,
                    nodes=sorted(layer_nodes))

    # -- rigid plates ------------------------------------------------------
    def add_plate(self, pid, y_face, above: bool, thickness, rho_eff, fixed: bool):
        """Rigid plate meshed as a grid so that its contact segments are
        comparable in size with the specimen walls."""
        s = self.s
        y = y_face + thickness / 2 if above else y_face - thickness / 2
        z1, z2 = -s.B / 2, s.B / 2
        nx = max(8, s.dd)
        nz = max(8, int(round(nx * s.B / s.W)))
        grid = []
        for i in range(nx + 1):
            row = []
            for k in range(nz + 1):
                row.append(self.node(s.W * i / nx, y, z1 + (z2 - z1) * k / nz))
            grid.append(row)
        eids = []
        for i in range(nx):
            for k in range(nz):
                eids.append(self.quad(pid, grid[i][k], grid[i + 1][k],
                                      grid[i + 1][k + 1], grid[i][k + 1]))
        self.parts.append(dict(pid=pid, secid=pid, mid=pid,
                               title="impactor" if above else "support"))
        self.sections.append(dict(secid=pid, t=thickness, B=s.B, rigid=True))
        self.materials.append((pid, _mat_rigid(pid, rho_eff, fixed)))
        nodes = [n for row in grid for n in row]
        return nodes, eids

    # -- write -------------------------------------------------------------
    def write(self, path: str) -> dict:
        s = self.s
        endt = s.end_time()
        dt = s.dt_out or endt / 400.0
        out = []
        w = out.append
        w("*KEYWORD\n*TITLE\n")
        w(f"{s.case} {s.order} seed{s.seed} D/d={s.dd} "
          f"rho1={s.layer_dens()[0]:.1f} rho2={s.layer_dens()[1]:.1f}\n")
        blocks = [
            ("*CONTROL_TERMINATION", (endt, 0, 0.0, 0.0, 0.0)),
            ("*CONTROL_TIMESTEP", (0.0, 0.9, 0, 0.0, 0.0, 0, 0, 0)),
            ("*CONTROL_ENERGY", (2, 2, 2, 2)),
            ("*DATABASE_GLSTAT", (dt,)),
            ("*DATABASE_MATSUM", (dt,)),
            ("*DATABASE_RCFORC", (dt,)),
            ("*DATABASE_RWFORC", (dt,)),
            ("*DATABASE_SLEOUT", (dt,)),
            ("*DATABASE_ELOUT", (dt,)),
            ("*DATABASE_BINARY_D3PLOT", (endt / 40.0, 0, 0, 0, 0)),
        ]
        for blk, vals in blocks:
            w(blk + "\n")
            w(card(*vals))
        w("*NODE\n")
        for i, (x, y, z) in enumerate(self.nodes, start=1):
            # LS-DYNA *NODE uses I8 for the id and E16 for each coordinate
            w(f"{i:8d}{x:16.6E}{y:16.6E}{z:16.6E}\n")
        if self.shells:
            w("*ELEMENT_SHELL\n")
            for eid, (pp, conn) in enumerate(self.shells, start=1):
                w(f"{eid:8d}{pp:8d}{conn[0]:8d}{conn[1]:8d}{conn[2]:8d}{conn[3]:8d}\n")
        if self.beams:
            w("*ELEMENT_BEAM\n")
            for eid, (pp, conn) in enumerate(self.beams, start=1):
                w(f"{eid:8d}{pp:8d}{conn[0]:8d}{conn[1]:8d}{conn[2]:8d}"
                  f"{0:8d}{0:8d}{0:8d}{0:8d}{0:8d}\n")
        for p in self.parts:
            w("*PART\n")
            w(f"{p['title']}\n")
            w(card(p["pid"], p["secid"], p["mid"], 0, 0, 0, 0, 0))
        for sec in self.sections:
            if sec.get("kind") == "beam":
                w("*SECTION_BEAM\n")
                w(card(sec["secid"], 1, 0.0, 0.0, 0.0, 0.0, 0.0, 0))
                w(card(sec["t"], sec["t"], sec["t"], sec["t"]))
            else:
                w("*SECTION_SHELL\n")
                w(card(sec["secid"], s.elform, 5.0 / 6.0, 5, 2, 0, 0, 0))
                w(card(sec["t"], sec["t"], sec["t"], sec["t"]))
        for _mid, text in self.materials:
            w(text)
        for sid, members in self.nsets:
            w("*SET_NODE_LIST\n")
            w(card(sid, 0, 0, 0, 0, 0))
            for k in range(0, len(members), 8):
                w(card(*members[k:k + 8]))
        for sid, members in self.esets:
            w("*SET_SHELL_LIST\n")
            w(card(sid, 0, 0, 0))
            for k in range(0, len(members), 8):
                w(card(*members[k:k + 8]))
        for sid, members in self.psets:
            w("*SET_PART_LIST\n")
            w(card(sid, 0, 0, 0, 0, 0, 0, 0))
            for k in range(0, len(members), 8):
                w(card(*members[k:k + 8]))
        # initial velocity on the impactor nodes
        if s.wall_mode not in ("rigidwall", "beam", "shell"):
            w("*INITIAL_VELOCITY\n")
            w(card(2, 0, 0, 0, 0))
            w(card(0.0, -s.V0, 0.0, 0.0, 0.0, 0.0))
        # specimen: plane-strain kinematics (no out-of-plane motion)
        w("*BOUNDARY_SPC_SET\n")
        w(card(1, 0, 0, 0, 1, 1, 1, 0))
        if s.wall_mode in ("rigidwall", "beam", "shell"):
            # moving wall above (normal points down), fixed wall below
            y_top = s.H + s.gap
            w("*RIGIDWALL_PLANAR_MOVING\n")
            w(card(0, 0, 0, 0.0, 0.0, 0.0, 1.0))
            w(card(0.0, y_top, 0.0, 0.0, y_top - 1.0, 0.0, s.friction, 0.0))
            w(card(s.M, s.V0))
            w("*RIGIDWALL_PLANAR\n")
            w(card(0, 0, 0, 0.0, 0.0, 0.0, 1.0))
            w(card(0.0, 0.0, 0.0, 0.0, 1.0, 0.0, s.friction, 0.0))
        else:
            fs = s.friction
            for ssid, msid, comment in ((1, 4, "impact face"),
                                        (1, 5, "distal support")):
                w("*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE\n")
                w(f"$# {comment}\n")
                w(card(ssid, msid, 2, 2, 0, 0, 0, 0))
                w(card(fs, fs, 0.0, 0.0, 0.0, 0, 0.0, 0.0))
                w(card(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0))
                w(card(1, 0.3, 0, 0, 2, 3, 0, 100))
        fs = s.friction
        # NOTE: the *CONTACT_AUTOMATIC_* family produces no force in this
        # installation (verified with a two-plate probe: kinetic energy constant,
        # sliding energy zero), while *CONTACT_SINGLE_SURFACE does work.
        for k in range(len(self.layer_t)):
            # walls are split between part pid and pid+50 because self-contact
            # inside a single part does not develop force in this installation;
            # contact between two different parts does
            w("*CONTACT_SURFACE_TO_SURFACE\n")
            w(f"$# wall-wall contact of layer {k+1}\n")
            w(card(11 + k, 21 + k, 2, 2, 0, 0, 1, 1))
            w(card(fs, fs, 0.0, 0.0, 0.0, 0, 0.0, 0.0))
            w(card(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0))
        w("*END\n")
        with open(path, "w", encoding="ascii", newline="\n") as f:
            f.write("".join(out))
        return dict(case=s.case, order=s.order, seed=s.seed, dd=s.dd,
                    per_wall=s.per_wall, W=s.W, B=s.B, H=s.H, A=s.A, M=s.M,
                    V0=s.V0, ma=s.ma, end_time=endt, nodes=len(self.nodes),
                    elements=len(self.shells) + len(self.beams))


def _mat_plas(mid: int, rho_eff: float, scale: float, rate: bool) -> str:
    src, srp = (40.0, 5.0) if rate else (0.0, 0.0)
    s = "*MAT_PLASTIC_KINEMATIC\n"
    # card 1: MID RO E PR SIGY ETAN BETA ; card 2: SRC SRP FS
    s += card(mid, rho_eff, E_S * scale, NU_S, SIGMA_Y * scale, 1.0e9 * scale, 0.0)
    s += card(src, srp, 0.0)
    return s


def _mat_rigid(mid: int, rho: float, fixed: bool) -> str:
    s = "*MAT_RIGID\n"
    s += card(mid, rho, 210.0e9, 0.3, 0.0, 0.0, 0.0)
    s += card(0.0, 0, 0)   # constraints come from *BOUNDARY_SPC instead
    s += card(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)   # card 3: local coordinate system
    return s


def build(spec: CaseSpec, path: str) -> dict:
    rng = np.random.default_rng(7000 + spec.seed)
    b = Builder(spec)
    y0 = 0.0
    layer_ids = []
    pid = 1
    for h, rho in zip(spec.layer_h(), spec.layer_dens()):
        if h <= 0:
            continue
        info = b.add_layer(pid, rho, h, y0, rng)
        layer_ids.append(info)
        y0 += h
        pid += 1
    spec_nodes = sorted({n for info in layer_ids for n in info["nodes"]})
    spec_pids = [info["pid"] for info in layer_ids]

    # impactor and support: planar rigid walls (node-to-plane contact, which
    # also works when the specimen presents shell *edges* to the wall)
    if spec.wall_mode in ("rigidwall", "beam", "shell"):
        b.nsets.append((1, spec_nodes))
        b.psets.append((1, spec_pids))
        for k, info in enumerate(layer_ids):
            b.psets.append((11 + k, [info["pid"]]))
            if spec.split_parts:
                b.psets.append((21 + k, [info["pid"] + 50]))
    else:
        vol = spec.W * spec.B * spec.t_plate
        imp_nodes, _ = b.add_plate(90, spec.H + spec.gap, above=True,
                                   thickness=spec.t_plate,
                                   rho_eff=spec.M / vol, fixed=False)
        sup_nodes, _ = b.add_plate(91, 0.0, above=False, thickness=spec.t_plate,
                                   rho_eff=7800.0, fixed=True)
        b.nsets.append((1, spec_nodes))
        b.nsets.append((2, imp_nodes))
        b.nsets.append((3, sup_nodes))
        b.psets.extend([(1, spec_pids), (4, [90]), (5, [91])])
        for k, info in enumerate(layer_ids):
            b.psets.append((11 + k, [info["pid"]]))
            if spec.split_parts:
                b.psets.append((21 + k, [info["pid"] + 50]))
    # element output set: elements along the centre line, ordered by height
    centre = []
    for eid, (pp, conn) in enumerate(b.shells, start=1):
        if pp not in spec_pids:
            continue
        xs = [b.nodes[n - 1][0] for n in conn]
        ys = [b.nodes[n - 1][1] for n in conn]
        if abs(np.mean(xs) - spec.W / 2) < 1.5 * spec.dd_cell:
            centre.append((eid, float(np.mean(ys))))
    centre.sort(key=lambda p: p[1])
    centre = centre[:: max(1, len(centre) // 100)][:100]
    b.esets.append((2, [e for e, _ in centre]))
    summary = b.write(path)
    summary["layers"] = [{k: v for k, v in info.items() if k != "elements"}
                         for info in layer_ids]
    summary["n_centre_elems"] = len(centre)
    summary["realised_rho"] = [RHO_S * info["area"] / (spec.W * info["h"])
                               for info in layer_ids]
    return summary


def _nodes_of(b: Builder, info) -> list[int]:
    ids = set()
    for eid in info["elements"]:
        ids.update(b.shells[eid - 1][1])
    return list(ids)











def rigidwall_blocks(spec, M, V0, gaps=3.0e-4):
    """Two planar rigid walls: moving impactor above, fixed support below."""
    y_top = spec.H + gaps
    out = []
    out.append("*RIGIDWALL_PLANAR\n")
    out.append(card(0, 0, 0))
    out.append(card(0.0, y_top, 0.0, 0.0, y_top + 1.0, 0.0, spec.friction))
    out.append(card(M, 0.0, -V0, 0.0))
    out.append("*RIGIDWALL_PLANAR\n")
    out.append(card(0, 0, 0))
    out.append(card(0.0, 0.0, 0.0, 0.0, -1.0, 0.0, spec.friction))
    return "".join(out)











