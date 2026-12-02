"""Quick visual + density check of the geometry generators (no solver)."""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, ".")

from fe.geom import (mesh_network, seeds_jitter, seeds_lattice, voronoi_walls)


def draw(ax, net, title):
    for a, b in net.walls:
        p, q = net.xy[a], net.xy[b]
        ax.plot([p[0], q[0]], [p[1], q[1]], "k-", lw=0.6)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9)
    ax.set_xlim(-2, 64)
    ax.set_ylim(-2, 64)


W, H, d = 60e-3, 60e-3, 6e-3
rng = np.random.default_rng(1)
fig, axes = plt.subplots(1, 3, figsize=(12, 4))
for ax, (kind, seeds) in zip(axes, [
        ("lattice (regular hexagon)", seeds_lattice(W, H, d)),
        ("jitter 0.35, 2 Lloyd", seeds_jitter(W, H, d, rng, jitter=0.35, lloyd=2)),
        ("jitter 0.60, 0 Lloyd", seeds_jitter(W, H, d, rng, jitter=0.60, lloyd=0))]):
    net = voronoi_walls(W, H, seeds, d)
    draw(ax, net, f"{kind}\n{len(net.walls)} walls, L={net.total_length*1e3:.0f} mm")
    print(f"{kind:32s} walls={len(net.walls):5d} total_len={net.total_length:.4f} m")

# density check: rho/rho_s = t*L/(W*H)
net = voronoi_walls(W, H, seeds_lattice(W, H, d), d)
for rho in (300.0,):
    t = rho * W * H / (2700.0 * net.total_length)
    print(f"regular lattice: t={t*1e3:.3f} mm for rho={rho} kg/m3")
    print(f"  theoretical hexagon 2/sqrt(3)*t/l with l=d/2: "
          f"{2/np.sqrt(3)*t/(d/2)*2700:.1f} kg/m3")

nodes, elems = mesh_network(net, elem_size=d / 5)
print(f"mesh: {len(nodes)} nodes, {len(elems)} elements")
plt.tight_layout()
plt.savefig("figures/check_geometry.png", dpi=110)
print("saved figures/check_geometry.png")
