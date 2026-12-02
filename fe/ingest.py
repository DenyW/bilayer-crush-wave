"""Ingest finished run directories into data/raw and data/processed.

Copies the ASCII databases of each run to ``data/raw/fe/<case>/<order>_s<seed>/``
(the immutable record) and appends one tidy row per run to
``data/processed/fe_summary.csv``.
"""
from __future__ import annotations

import csv
import json
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from fe.post import summarise  # noqa: E402

RAW = os.path.join(ROOT, "data", "raw", "fe")
PROC = os.path.join(ROOT, "data", "processed", "fe_summary.csv")
FILES = ("glstat", "rwforc", "matsum", "sleout", "main.k", "d3hsp", "messag")


def ingest(run_dir: str, case: str, order: str, seed: int = 1) -> dict:
    fe = summarise(run_dir, fe_hz=(1.0e9 / 300.0) ** 0.5 / 0.1)
    dst = os.path.join(RAW, case, f"{order}_s{seed}")
    os.makedirs(dst, exist_ok=True)
    for f in FILES:
        src = os.path.join(run_dir, f)
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(dst, f))
    fe.update({"case": case, "order": order, "seed": seed, "run_dir": run_dir})
    return fe


def append(rows):
    if not rows:
        return
    fields = sorted({k for r in rows for k in r})
    exists = os.path.exists(PROC)
    if exists:
        with open(PROC, newline="", encoding="utf-8") as f:
            old = list(csv.DictReader(f))
        fields = sorted(set(fields) | {k for r in old for k in r})
        rows = old + rows
    with open(PROC, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    specs = [
        ("fe/runs/B2/U", "UNI_mu1_V1_fam", "U"),
        ("fe/runs/D_pw5/U", "UNI_mu1_V1_meas", "U"),
        ("fe/runs/D_pw8/U", "UNI_mu1_V1_meas", "U"),
        ("fe/runs/FE01/AB", "FE01", "AB"),
        ("fe/runs/FE01/BA", "FE01", "BA"),
    ]
    rows = []
    for d, case, order in specs:
        p = os.path.join(ROOT, d)
        if os.path.exists(os.path.join(p, "glstat")):
            rows.append(ingest(p, case, order))
    append(rows)
    for r in rows:
        print(f"{r['case']:18s} {r['order']:2s} Fi={r['Fi_max_raw']/1e3:8.2f} kN "
              f"Ft={r['Ft_max_raw']/1e3:8.2f} kN closure={r['energy_closure']:.2%} "
              f"hg={r['hourglass_final']:.1e}")
    print("wrote", PROC, "with", len(rows), "new rows")


if __name__ == "__main__":
    main()
