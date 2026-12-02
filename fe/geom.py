"""Mesoscale geometry for the bilayer absorber: 2D Voronoi honeycomb.

Two generators share one code path:

* ``lattice`` seeds on a perfect triangular lattice reproduce a regular
  hexagonal honeycomb (the control);
* jittered seeds + Lloyd relaxation reproduce the irregular Voronoi honeycomb
  of Zheng et al. (2005) with a controlled regularity.

Both are clipped to the specimen box, so the lateral faces are free and the
interface between the two layers is a straight line.  Cells cut by a boundary
keep their boundary wall, which is what a machined coupon does.

The specimen is described in SI units: width ``W`` in x, height in y, and an
out-of-plane thickness ``B`` used only to convert the 2D relative density to
the 3D one and to set the rigid-plate mass.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import Voronoi


@dataclass
class Network:
    """Planar wall network: nodes and edges (walls)."""

    xy: np.ndarray                 # (n,2) node coordinates
    walls: list[tuple[int, int]]   # node index pairs
    length: np.ndarray             # wall lengths

    @property
    def total_length(self) -> float:
        return float(self.length.sum())


def _dedupe(points: np.ndarray, tol: float = 1e-9) -> tuple[np.ndarray, np.ndarray]:
    """Merge points closer than ``tol``; return unique points and an index map."""
    if len(points) == 0:
        return points, np.zeros(0, dtype=int)
    # grid hashing on rounded coordinates
    key = np.round(points / tol).astype(np.int64)
    _, first, inverse = np.unique(key, axis=0, return_index=True, return_inverse=True)
    return points[first], inverse


def _clip_segment(p0, p1, lo, hi):
    """Liang-Barsky clip of a segment against an axis-aligned box."""
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x0 - lo[0]), (dx, hi[0] - x0),
                 (-dy, y0 - lo[1]), (dy, hi[1] - y0)):
        if abs(p) < 1e-18:
            if q < 0:
                return None
            continue
        r = q / p
        if p < 0:
            if r > t1:
                return None
            t0 = max(t0, r)
        else:
            if r < t0:
                return None
            t1 = min(t1, r)
    if t1 - t0 < 1e-12:
        return None
    return (x0 + t0 * dx, y0 + t0 * dy), (x0 + t1 * dx, y0 + t1 * dy)


def seeds_lattice(width: float, height: float, d: float, phase: float = 0.0):
    """Perfect triangular lattice with nearest-neighbour spacing ``d``."""
    dy = d * np.sqrt(3.0) / 2.0
    ny = int(np.ceil(height / dy)) + 2
    nx = int(np.ceil(width / d)) + 2
    pts = []
    for j in range(-1, ny):
        for i in range(-1, nx):
            x = (i + 0.5 * (j % 2)) * d + phase
            y = j * dy
            pts.append((x, y))
    return np.array(pts)


def seeds_jitter(width: float, height: float, d: float, rng: np.random.Generator,
                 jitter: float = 0.35, lloyd: int = 2):
    """Jittered triangular lattice, optionally Lloyd-relaxed (Zheng et al. 2005)."""
    base = seeds_lattice(width, height, d)
    pts = base + rng.uniform(-jitter * d, jitter * d, base.shape)
    for _ in range(lloyd):
        pts = _lloyd_step(pts, width, height, d)
    return pts


def _lloyd_step(pts, width, height, d, pad: float | None = None):
    pad = pad or 2.0 * d
    # mirror seeds across the box walls so that boundary cells are closed
    mirrored = []
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            if sx == 0 and sy == 0:
                continue
            q = pts.copy()
            if sx:
                q[:, 0] = 2 * (0 if sx < 0 else width) - q[:, 0]
            if sy:
                q[:, 1] = 2 * (0 if sy < 0 else height) - q[:, 1]
            mirrored.append(q)
    allp = np.vstack([pts] + mirrored) if mirrored else pts
    vor = Voronoi(allp)
    new = pts.copy()
    for k in range(len(pts)):
        reg = vor.regions[vor.point_region[k]]
        if not reg or -1 in reg:
            continue
        poly = vor.vertices[reg]
        # clip centroid to the box interior
        cx, cy = poly[:, 0].mean(), poly[:, 1].mean()
        if 0.0 < cx < width and 0.0 < cy < height:
            new[k] = (cx, cy)
    return new


def voronoi_walls(width: float, height: float, seeds: np.ndarray,
                  d: float, min_wall: float = 0.12, tol: float = 1e-9) -> Network:
    """Voronoi ridges of ``seeds`` clipped to [0,width] x [0,height]."""
    pad = 2.0 * d
    pts = [seeds]
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            if sx == 0 and sy == 0:
                continue
            q = seeds.copy()
            if sx:
                q[:, 0] = 2 * (0 if sx < 0 else width) - q[:, 0]
            if sy:
                q[:, 1] = 2 * (0 if sy < 0 else height) - q[:, 1]
            pts.append(q)
    allp = np.vstack(pts)
    vor = Voronoi(allp)
    lo = (0.0, 0.0)
    hi = (width, height)
    segs = []
    for (a, b), (va, vb) in zip(vor.ridge_points, vor.ridge_vertices):
        if va < 0 or vb < 0:
            continue
        p0, p1 = vor.vertices[va], vor.vertices[vb]
        mid = 0.5 * (p0 + p1)
        if not (lo[0] - pad < mid[0] < hi[0] + pad and lo[1] - pad < mid[1] < hi[1] + pad):
            continue
        clipped = _clip_segment(p0, p1, lo, hi)
        if clipped is None:
            continue
        q0, q1 = clipped
        if np.hypot(q1[0] - q0[0], q1[1] - q0[1]) < min_wall * d:
            continue
        segs.append((q0, q1))
    if not segs:
        raise RuntimeError("no walls generated")
    flat = np.array([p for s in segs for p in s])
    uniq, inverse = _dedupe(flat, tol=tol)
    walls = [(int(inverse[2 * k]), int(inverse[2 * k + 1])) for k in range(len(segs))]
    walls = [(a, b) for a, b in walls if a != b]
    # drop duplicates (a,b) vs (b,a)
    seen = set()
    uniq_walls = []
    for a, b in walls:
        key = (a, b) if a < b else (b, a)
        if key in seen:
            continue
        seen.add(key)
        uniq_walls.append((a, b))
    length = np.array([np.hypot(*(uniq[b] - uniq[a])) for a, b in uniq_walls])
    return Network(uniq, uniq_walls, length)


def wall_thickness(radius: float, rho_target: float, rho_s: float,
                   width: float, height: float, total_len: float) -> float:
    """Wall thickness t from the 2D relative density of a periodic network.

    For a periodic 2D network of wall total length ``L`` per cell of area
    ``A = width*height``, the relative density is ``t*L/A`` (walls shared by two
    cells).  ``radius`` is unused but kept for signature stability.
    """
    return rho_target * width * height / (rho_s * total_len)


def mesh_network(net: Network, elem_size: float, min_per_wall: int = 3):
    """Subdivide each wall into segments of about ``elem_size``."""
    nodes = [p for p in net.xy]
    elems = []
    for (a, b), L in zip(net.walls, net.length):
        n = max(min_per_wall, int(np.ceil(L / elem_size)))
        pa, pb = net.xy[a], net.xy[b]
        prev = a
        for k in range(1, n + 1):
            if k == n:
                cur = b
            else:
                p = pa + (pb - pa) * (k / n)
                nodes.append(p)
                cur = len(nodes) - 1
            elems.append((prev, cur))
            prev = cur
    return np.array(nodes), elems


@dataclass
class Specimen:
    """Two stacked layers with their own network, thickness and material."""

    W: float
    H: float
    B: float
    layers: list[dict] = field(default_factory=list)

    @property
    def A(self) -> float:
        return self.W * self.B
