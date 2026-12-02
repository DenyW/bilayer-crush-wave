# Crush-wave arrest and dual-end forces in bilayer cellular absorbers

Data and code for the manuscript

> **Crush-wave arrest and dual-end forces in bilayer cellular absorbers under
> finite-mass impact: closed-form thresholds, an event-driven 1D solution and a
> mesoscale check of the layer-sequence ranking**
>
> Q. Wei, Y. Dong, L. Zhu, M. Wang, L. H. Poh

The repository contains everything needed to reproduce the figures and the
numbers of the paper: the analytical checks, the 1-D solver, the mesoscale model
generators, the processed data, and the raw ASCII evidence from every
finite-element run.

**Status of the manuscript:** submitted; the paper's conclusions are limited to
what these files support.  The distal densification peak (contribution C4 in
`PROJECT.md`) is deliberately **open** — see "What is not claimed" below.

---

## 1. What the paper finds

* For a homogeneous rigid-perfectly-plastic-locking medium under finite mass, the
  arrest depth is `mu[sqrt(1+(V0/V*)^2)-1]H`, the arrest time is `M V0/(A sigma)`,
  and the two end forces satisfy `Fi - Ft = d(rho A x V)/dt` with `Ft = A sigma`
  ahead of the front.
* For the soft-first (AB) order the layer-by-layer closed form gives the lock-up
  condition, the wall-arrival condition and the wall velocity.
* The mesoscale model (12 equal-mass designs, 37 runs) measures the ranking of
  the two orders.  The ranking is governed by the **soft-layer fraction
  `lambda`**, not by the order: at `lambda = 0.2` the soft-first stack is about
  0.6 of the hard-first at both ends, at `lambda = 0.7` it is up to 3.7 times
  worse at both ends, and at `lambda = 0.3` the two ends rank the orders
  oppositely (design FE02: 0.39 at the struck face, 1.45 at the support).
* The measured plateau stress of the 2-D honeycomb scales as
  `sigma_pl ~ rho^2.00`, the bending-dominated exponent, four times weaker than a
  3-D foam of the same relative density.

## 2. What is *not* claimed

* No distal peak and no distal ranking: in the mesoscale model the distal peak is
  the striker bottoming out against the support, not a material densification.
* No validated BA (hard-first) double-shock model: it is derived in
  `solver1d/ba.py` but its energy closure is 3–12 %, above the project gate.
* No physical experiment.

## 3. Layout

```
theory/            derivation notes and the SymPy/RK45 checks
solver1d/          event-driven 1-D solver (core.py, event.py), BA skeleton, sweep
fe/                mesoscale model: geometry, deck writer, runners, post-processing
paper/             LaTeX source, generated macros, figure scripts
figures/           every figure of the paper (PDF + PNG)
data/processed/    tidy CSV/JSON used by the paper (the numbers it quotes)
data/raw/fe/       raw ASCII LS-DYNA evidence: glstat + rwforc per run
analysis/          findings, evidence tags and the close-out tiering
review/            adversarial self-review of the manuscript
logs/              run log, bibliography check, environment notes
PROJECT.md         project charter, conventions, gate status
HANDOFF.md         state of the project for a new session
```

## 4. Data dictionary

| file | content |
|---|---|
| `data/processed/sweep_1d.csv` | 625-row 1-D parameter sweep (AB, BA-initial, uniform reference) |
| `data/processed/validation_s1.csv` | 367 verification cases of the event-driven solver |
| `data/processed/fe_summary.csv` | one row per mesoscale run: peaks (raw and filtered at 1/2/5/10 `fe`), energy closure, hourglass, mesh, seed, parameters |
| `data/processed/fe_pairs.csv` | the AB/BA pairs, with the two ratios |
| `data/processed/fe_vs_1d_ab.csv` | 1-D versus mesoscale comparison for the AB order |
| `data/processed/sigma_law.json` | fitted plateau-stress law of the 2-D honeycomb |
| `data/processed/fe_quasistatic*.json` | quasi-static calibration and densification slope |
| `data/processed/ed_curve.csv` | stress–strain curve of the confined quasi-static compression |
| `data/raw/fe/<case>/<order>_s<seed>/glstat` | LS-DYNA energy history (kinetic, internal, hourglass, sliding, stonewall) |
| `data/raw/fe/<case>/<order>_s<seed>/rwforc` | LS-DYNA rigid-wall forces: `time, wall#, normal, x, y, z` |

`<case>` is the design label used in `fe/validation_matrix.csv`; `UNI_*` are the
uniform reference stacks.  Runs whose directory contains a short `glstat` are the
two designs that **failed** (the striker reached the support before the front
reached the wall and the time step collapsed); they are kept on purpose and are
reported as failures in the paper.

## 5. Reproducing the results

The 1-D and mesoscale Python code needs `numpy`, `scipy`, `sympy`, `matplotlib`.

```bash
# analytical checks (must pass before any number is quoted)
python theory/check_t1_t2.py
python theory/check_t4_t6.py

# 1-D solver verification and the parameter sweep
python theory/validate_s1.py
python solver1d/sweep.py

# mesoscale processing from the archived raw files (no solver needed)
python fe/ingest.py
python fe/merge_matrix.py
python fe/quasistatic.py          # re-runs LS-DYNA if a licence is available
python fe/compare_1d.py

# paper numbers and figures
python paper/make_macros.py
python paper/make_fe_figure.py
python paper/make_filter_figure.py
cd paper && pdflatex main && bibtex main && pdflatex main && pdflatex main
```

Re-running the finite-element cases themselves (`fe/run_matrix.py`) requires a
commercial LS-DYNA licence.  The decks are **not** shipped: `fe/model.py`
generates them deterministically from `fe/validation_matrix.csv` and the seed,
which is why the parameters are recorded in `fe_summary.csv`.

## 6. Licence and citation

* Code: MIT (`LICENSE`).
* Data and figures: CC BY 4.0 (`LICENSE-DATA`).
* If you use this material, please cite the manuscript (`CITATION.cff`).
