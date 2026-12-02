"""Resume the FE matrix, skipping run directories that already finished.

Runs up to `--jobs` LS-DYNA processes concurrently (each with `--ncpu` threads)
and writes the summary rows from a single process, so the CSV never races.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fe.sweep import PROC, RAW, one_case, read_matrix  # noqa: E402

NUM_FIELDS = ("Fi_max_raw", "Ft_max_raw", "energy_closure")


def finished(case: str, order: str, seed: int) -> bool:
    """A run is complete only if glstat reached the deck's termination time.

    d3plot and glstat are both created at t = 0, so file existence is not
    enough: a crashed run leaves partial output behind.
    """
    d = os.path.join(RAW, case, f"{order}_s{seed}")
    g = os.path.join(d, "glstat")
    k = os.path.join(d, "main.k")
    if not (os.path.exists(g) and os.path.exists(k)):
        return False
    import re
    txt = open(k, encoding="ascii").read()
    m = re.search(r"\*CONTROL_TERMINATION\n\s*([\d.eE+-]+)", txt)
    if not m:
        return False
    tend = float(m.group(1))
    from fe.post import read_glstat
    try:
        gg = read_glstat(g)
    except Exception:
        return False
    if "t" not in gg or not len(gg["t"]):
        return False
    return gg["t"][-1] >= 0.99 * tend


def append(rows, path=PROC):
    old = []
    if os.path.exists(path):
        with open(path, newline="", encoding="utf-8") as f:
            old = list(csv.DictReader(f))
    merged = old + rows
    fields = sorted({k for r in merged for k in r})
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in merged:
            w.writerow({k: r.get(k, "") for k in fields})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--ncpu", type=int, default=5)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--per-wall", type=int, default=5)
    args = ap.parse_args()
    matrix = read_matrix()
    todo = []
    for row in matrix:
        for order in ("AB", "BA", "U"):
            if not finished(row["case"], order, args.seed):
                todo.append((row, order))
    print(f"{len(todo)} runs to do", flush=True)
    done = 0
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(one_case, row, order, args.seed, args.ncpu, 1,
                          args.per_wall, 4.0e-3, True): (row["case"], order)
                for row, order in todo}
        for fut in as_completed(futs):
            case, order = futs[fut]
            try:
                res = fut.result()
            except Exception as e:  # keep going, report the failure
                print(f"FAIL {case} {order}: {e}", flush=True)
                continue
            append([res])
            done += 1
            print(f"[{done}/{len(todo)}] {case} {order} "
                  f"Fi={res['Fi_max_raw']/1e3:8.1f} kN "
                  f"Ft={res['Ft_max_raw']/1e3:8.1f} kN "
                  f"closure={res['energy_closure']:.2%}", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()

