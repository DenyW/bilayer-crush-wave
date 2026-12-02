"""Generate one deck and optionally run it; print cost diagnostics."""
import json
import math
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from fe.model import CaseSpec, build

EXE = r"C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe"


def estimate(spec, info):
    """Estimated stable time step and cycle count."""
    layer = info["layers"][0]
    t = layer["t"]
    c = math.sqrt(1.0e9 * (300.0 / 300.0) ** 2 / 300.0)  # wave speed of the foam-scale law
    # the shell wave speed is set by E*/rho* which equals E/rho of the wall material
    c_wall = math.sqrt(70.0e9 / 2700.0)
    dt = min(t, layer.get("min_elem", t)) / c_wall
    return dt, spec.end_time() / dt


def main(case="T2", order="U", run=True, ncpu=8, **kw):
    spec = CaseSpec(case=case, order=order, **kw)
    outdir = os.path.join("fe", "runs", case, order)
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    info = build(spec, os.path.join(outdir, "main.k"))
    dt, cycles = estimate(spec, info)
    print(json.dumps(info, indent=2, default=float))
    print(f"build {time.time()-t0:.1f}s  est dt={dt:.3e}s  cycles={cycles:.0f}")
    if not run:
        return info
    t0 = time.time()
    r = subprocess.run([EXE, "i=main.k", f"ncpu={ncpu}"], cwd=outdir,
                       capture_output=True, text=True, errors="replace")
    wall = time.time() - t0
    tail = [l for l in (r.stdout or "").splitlines()
            if "termination" in l.lower() or "error" in l.lower()][-6:]
    print("\n".join(tail))
    print(f"wall {wall:.0f}s for {cycles:.0f} cycles "
          f"({cycles/wall:.0f} cycles/s)")
    print("files:", sorted(os.listdir(outdir)))
    return info


if __name__ == "__main__":
    args = sys.argv[1:]
    case = args[0] if args else "T2"
    order = args[1] if len(args) > 1 else "U"
    run = (args[2].lower() != "norun") if len(args) > 2 else True
    main(case, order, run=run)
