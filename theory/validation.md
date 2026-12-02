# Stage 2 validation and gate decision

## V1–V6 status

| case | requirement | status | evidence |
|------|-------------|--------|----------|
| V1 | homogeneous arrest depth and time vs closed form | **PASS** | 35 cases; max relative error 1.1e-9 |
| V2 | constant-velocity limit `sigma -> sigma_pl(1+(V/V*)^2)` | **NOT PASSED** | requires S2/FE; no independent shock-capturing solution |
| V3 | elastic interface transmission `2Z2/(Z1+Z2)` | **NOT PASSED** as a numerical case | formula is standard and used only in the phase discussion; no wave solver |
| V4 | AB lock-up and wall velocity vs closed form | **PASS** | 332 cases; max relative error 1.1e-9 |
| V5 | BA double-shock topology vs Shen et al. | **NOT PASSED** | BA model energy closure 3–12 %; no FE |
| V6 | energy closure < 1 % | **PASS** | max relative closure 7.9e-11 over 367 cases |

`data/processed/validation_s1.csv` contains every case.  The maximum relative
error over all 367 cases is 1.08e-9; the maximum absolute energy closure is
7.9e-11.  This is **code verification** against the closed forms and the energy
identity, not validation of the R-PP-L model against a mesoscale simulation.

## S2 (Lagrangian continuum solver): attempted, not passed

A 1D Lagrangian finite-difference code with von Neumann–Richtmyer artificial
viscosity and a radial-return locking/densification law was implemented in
`solver1d/lagrangian.py`.  It did not pass a constant-velocity shock test: the
compaction front spread over one element, the element behind the front collapsed
to zero length, and the scheme became stiff (the time step collapsed).  The code
is retained as a scaffold but **no result from it is used**.  This is the reason
V2 is not passed.  A shock-capturing (Godunov/HLL) reformulation or the mesoscale
FE is required.

## BA three-region model: derived, not used

`solver1d/ba.py` implements (3.4)–(3.8).  At high `V0` the merge at `x1=h1`
produced `Vm > V1`, which reverses the velocity jump at front 1 and violates the
compression-front assumption.  The energy closure of the BA model is 3–12 %,
above the 3 % gate.  The model is not used for any quantitative claim; only the
exact BA initial shock and the pre-wall distal force are used.

## Gate decision

The Stage 2 gate is **NOT PASSED** (V2, V3, V5 missing).  Consequently:

* no Stage 3 mesoscale result is claimed (the FE decks are prepared in `fe/`,
  but no solver licence is available in this environment);
* the manuscript is restricted to C1, the AB half of C2, the exact BA initial
  shock, and the elastic densification estimate;
* C3, C6, the BA distal peak and the filter sensitivity are marked **open**.

The Stage 1 gate is passed: every closed form used in the manuscript is checked
in `theory/check_t1_t2.py` or `theory/check_t4_t6.py`, and the assumptions and
the analytic-vs-numerical table are in `theory/derivation.md`.

## Reproduction

```
python theory/check_t1_t2.py
python theory/check_t4_t6.py
python theory/validate_s1.py
python solver1d/sweep.py
python solver1d/make_figures.py
python paper/make_macros.py
python paper/build_bib.py
python paper/check_bib.py
cd paper && pdflatex main && bibtex main && pdflatex main && pdflatex main
```
