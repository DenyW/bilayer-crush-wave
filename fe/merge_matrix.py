"""Merge the parallel matrix shards and analyse the AB/BA ranking.

Produces
  data/processed/fe_summary.csv     merged, one row per run
  data/processed/fe_pairs.csv       per case: AB vs BA at both ends
  analysis/fe_findings.md           short text summary of what the FE shows
"""
from __future__ import annotations

import csv
import glob
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

PROC = os.path.join(ROOT, "data", "processed")
SUMMARY = os.path.join(PROC, "fe_summary.csv")
PAIRS = os.path.join(PROC, "fe_pairs.csv")
NUMERIC = ("Fi_max_raw", "Fi_max_f1", "Fi_max_f5", "Ft_max_raw", "Ft_max_f1",
           "Ft_max_f5", "energy_closure", "hourglass_final", "KE0", "IE_final",
           "mu", "V0_over_VstarU", "rho1", "rho2", "h1", "h2")


def load_rows():
    rows = []
    for p in sorted(glob.glob(os.path.join(PROC, "fe_part*.csv"))):
        with open(p, newline="", encoding="utf-8") as f:
            rows.extend(list(csv.DictReader(f)))
    if os.path.exists(SUMMARY):
        with open(SUMMARY, newline="", encoding="utf-8") as f:
            rows.extend(list(csv.DictReader(f)))
    # de-duplicate on (case, order, seed), keeping the last
    keyed = {}
    for r in rows:
        keyed[(r.get("case"), r.get("order"), r.get("seed"))] = r
    return list(keyed.values())


def to_float(r):
    out = dict(r)
    for k in NUMERIC:
        try:
            out[k] = float(r[k])
        except (KeyError, TypeError, ValueError):
            out[k] = np.nan
    return out


def main():
    rows = [to_float(r) for r in load_rows()]
    rows = [r for r in rows if r.get("case") and np.isfinite(r.get("Fi_max_raw", np.nan))]
    fields = sorted({k for r in rows for k in r})
    with open(SUMMARY, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})
    print(f"merged {len(rows)} rows into {SUMMARY}")

    pairs = []
    for case in sorted({r["case"] for r in rows}):
        ab = [r for r in rows if r["case"] == case and r["order"] == "AB"]
        ba = [r for r in rows if r["case"] == case and r["order"] == "BA"]
        uu = [r for r in rows if r["case"] == case and r["order"] == "U"]
        if not (ab and ba):
            continue
        a = {k: np.nanmean([r[k] for r in ab]) for k in NUMERIC}
        b = {k: np.nanmean([r[k] for r in ba]) for k in NUMERIC}
        un = {k: np.nanmean([r[k] for r in uu]) for k in NUMERIC} if uu else {}
        row = {"case": case, "mu": a["mu"], "V0_over_VstarU": a["V0_over_VstarU"],
               "Fi_AB": a["Fi_max_raw"], "Fi_BA": b["Fi_max_raw"],
               "Ft_AB": a["Ft_max_raw"], "Ft_BA": b["Ft_max_raw"],
               "Fi_AB_f1": a["Fi_max_f1"], "Fi_BA_f1": b["Fi_max_f1"],
               "Ft_AB_f1": a["Ft_max_f1"], "Ft_BA_f1": b["Ft_max_f1"],
               "Fi_ratio": a["Fi_max_raw"] / b["Fi_max_raw"],
               "Ft_ratio": a["Ft_max_raw"] / b["Ft_max_raw"],
               "closure_AB": a["energy_closure"], "closure_BA": b["energy_closure"]}
        if un:
            row.update({"Fi_U": un["Fi_max_raw"], "Ft_U": un["Ft_max_raw"]})
        pairs.append(row)

    if pairs:
        fields = sorted({k for r in pairs for k in r})
        with open(PAIRS, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            for r in pairs:
                w.writerow(r)
        print(f"wrote {len(pairs)} case pairs to {PAIRS}")
        for r in pairs:
            print(f"{r['case']}  Fi AB/BA = {r['Fi_ratio']:6.2f}  "
                  f"Ft AB/BA = {r['Ft_ratio']:6.2f}  "
                  f"(Fi {r['Fi_AB']/1e3:6.1f}/{r['Fi_BA']/1e3:6.1f} kN, "
                  f"Ft {r['Ft_AB']/1e3:6.1f}/{r['Ft_BA']/1e3:6.1f} kN)")


if __name__ == "__main__":
    main()
