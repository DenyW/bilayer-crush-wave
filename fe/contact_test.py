"""Check whether beam self-contact engages, for three contact options.

Runs the confined quasi-static compression for a short strain window and reports
the sliding-interface energy, which is the direct evidence that the walls touch.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fe.ed_calibration import add_lateral_walls  # noqa: E402
from fe.model import CaseSpec, build  # noqa: E402
from fe.post import read_glstat  # noqa: E402

EXE = r"C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe"

BLOCKS = {
    "single_surface": (
        "*CONTACT_AUTOMATIC_SINGLE_SURFACE\n"
        "        11         0         2         0         0         0         0         0\n"
        "       0.2       0.2       0.0       0.0       0.0         0       0.0       0.0\n"
        "         1         1         1         1         1         1         1         1\n"
        "         1       0.3         0         0         2         3         0       100\n"),
    "general": (
        "*CONTACT_AUTOMATIC_GENERAL\n"
        "         0         0         0         0         0         0         0         0\n"
        "       0.2       0.2       0.0       0.0       0.0         0       0.0       0.0\n"
        "         1         1         1         1         1         1         1         1\n"
        "         1       0.3         0         0         2         3         0       100\n"),
    "single_surface_soft2": (
        "*CONTACT_AUTOMATIC_SINGLE_SURFACE\n"
        "        11         0         2         0         0         0         0         0\n"
        "       0.2       0.2       0.0       0.0       0.0         0       0.0       0.0\n"
        "         1         1         1         1         1         1         1         1\n"
        "         2       0.1         0         0         2        45         0       100\n"),
}


def build_case(tag: str, strain: float = 0.60, v0: float = 10.0) -> str:
    spec = CaseSpec(case=tag, order="U", wall_mode="beam", rho_u=300.0, mu=100.0,
                    vratio=v0 / 86.60254037844386,
                    end_time_override=strain * 0.1 / v0, gap=1e-6)
    d = os.path.join(ROOT, "fe", "runs", tag, "U")
    os.makedirs(d, exist_ok=True)
    build(spec, os.path.join(d, "main.k"))
    add_lateral_walls(os.path.join(d, "main.k"), spec.W)
    return d


def patch_contact(deck: str, block: str, part_set: int = 11) -> None:
    txt = open(deck, encoding="ascii").read()
    txt = re.sub(r"\*CONTACT_AUTOMATIC_SINGLE_SURFACE\n(?:[^*\n][^\n]*\n)+",
                 block, txt, count=1)
    open(deck, "w", encoding="ascii", newline="\n").write(txt)


def main():
    for name, block in BLOCKS.items():
        d = build_case(f"CT_{name}")
        patch_contact(os.path.join(d, "main.k"), block)
        subprocess.run([EXE, "i=main.k", "ncpu=8"], cwd=d, capture_output=True)
        g = read_glstat(os.path.join(d, "glstat"))
        sl = float(np.nansum(g.get("sliding interface energy", [0])))
        ie = float(g["internal energy"][-1])
        print(f"{name:22s} sliding = {sl:10.2f} J   internal = {ie:10.1f} J",
              flush=True)


if __name__ == "__main__":
    main()
