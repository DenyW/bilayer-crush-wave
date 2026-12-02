from __future__ import annotations
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from solver1d import core, event

U = core.uniform_stack()
vu = U.layers[0].mat.Vstar
print("V*U", vu, "m_a", U.m_a)
for vr in (0.5, 1.0, 3.0):
    V0 = vr * vu
    r = event.simulate(U, U.m_a, V0)
    print(f"\nuniform V0/V*={vr}: events={r.events}")
    print(f"  Fi_max={r.Fi_max/1e6:.3f} MPa Ft_max={r.Ft_max/1e6:.3f} MPa "
          f"x_end={r.x1[-1]*1e3:.3f} mm")
    print(f"  energy={r.energy}")
    xa = core.arrest_depth(U.m_a, V0, U.layers[0].mat, U.A)
    print(f"  xa closed={xa*1e3:.3f} mm  t={r.t[-1]*1e3:.4f} ms")

ab, ba = core.canonical_stack(0.3, 0.4, H=0.1, A=0.01)
print("\nAB layers", [(l.mat.rho, l.mat.sigma, l.h) for l in ab.layers])
for vr in (0.8, 1.5, 3.0):
    V0 = vr * vu
    r = event.simulate(ab, 1.0 * ab.m_a, V0)
    print(f"\nAB V0/V*={vr}: events={r.events}")
    print(f"  Fi_max={r.Fi_max/1e6:.3f} Ft_max={r.Ft_max/1e6:.3f} MPa")
    print(f"  energy={r.energy}")
