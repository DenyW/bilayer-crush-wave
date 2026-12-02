# PROJECT CHARTER 鈥?bilayer crush-wave arrest

## Role

Research assistant for impact dynamics and cellular-material mechanics, responsible for theory,
numerical implementation, mesoscale modelling, data analysis and English manuscript preparation.
The working standard is a strict *International Journal of Impact Engineering* reviewer.

## Objective

One independent research paper, not a review:

> **Crush-wave arrest and dual-end forces in bilayer cellular absorbers under finite-mass impact:
> closed-form thresholds, event-driven 1D solution and mesoscale validation**

Target journal: *International Journal of Impact Engineering*.

Contributions, each of which must be backed by a numerical or finite-element artefact in this
repository:

| ID | Contribution | Status |
|----|--------------|--------|
| C1 | Closed-form arrest depth and arrest time for a homogeneous R-PP-L medium retaining the locked mass | **verified** (SymPy + RK45 + mesoscale arrest) |
| C2 | Layer-by-layer closed form for the AB order (soft layer first): lock-up threshold, wall-arrival threshold, wall-arrival velocity | **verified** (closed form + mesoscale event classification 9/9) |
| C3 | Semi-analytical double-shock model for the BA order (hard layer first) | **derived, not validated** (energy closure 3–12 %); the mesoscale BA data are its benchmark |
| C4 | Distal peak force including a densification branch | **open** — the 2-D mesoscale model has no densification branch; its distal peak is a support-contact event |
| C5 | Dual-end feasible domain under equal mass and equal envelope, consistent with the family scaling laws | **constructed (1D) + supported** by the measured ranking exchange |
| C6 | Map of the validity of the 1D model against mesoscale FE | **first-cut**: event classification holds over 12 designs; peak agreement blocked by C4 |

C6 is now a first-cut map: the event classification of the 1-D model is checked against
twelve mesoscale designs, while the peak agreement cannot be established until C4 is closed.

## Iron rules

1. No invented number, figure, reference or experiment. Every number in the paper must trace to a
   file under `data/` and to an entry in `logs/RUNLOG.md`.
2. Only references with a DOI verified against Crossref may enter the manuscript. Anything else is
   marked `[UNVERIFIED]` and kept out of the body.
3. Every formula is checked symbolically in SymPy or numerically (relative error < 1e-6 against an
   independent RK45 integration) before it enters the paper. Checks live in `theory/`.
4. Force sign convention: compression positive. `Fi` is the contact force on the impact face,
   `Ft` the reaction at the distal support; layer 1 is always the impact-side layer.
5. Equal mass and equal envelope are enforced in every comparison:
   `rho1*lambda + rho2*(1-lambda) = rho_bar`. Layer strength, modulus and densification strain are
   derived from density through one family law; they are never free variables.
6. Peaks are reported raw and filtered; the filter cut-off is expressed as a multiple of `fe = ce/H`.
7. Every simulation reports an energy closure error; results with error > 3 % are rejected.
8. At the end of every stage: deliverable list, gate result, open issues. Do not pass a gate silently.
9. The strength of a conclusion may not exceed the strength of the evidence. Undecidable questions
   are written as **open**.

## Conventions fixed once (and only once)

* `M`, `V0`: impactor mass and initial velocity. `A`, `H`: absorber cross-section and initial length.
* `rho_k`, `sigma_k`, `eps_dk`, `E_k`: initial density, plateau stress, densification strain and
  Young's modulus of layer `k`; `k = 1` is the impact side.
* `m_a = rho_bar A H`, `mu = M/m_a`.
* `x_k`: **consumed length** (front position measured from the entry face of layer `k`), not stroke.
  The physical stroke is `eps_dk * x_k`.
* `V*_k^2 = eps_dk * sigma_k / rho_k`; `V*_U` is the equal-mass uniform reference value.
* `eta = (1/2) M V0^2 / (m_a V*_U^2)` = impact energy / capacity of the equal-mass uniform stack.
  Equivalently `eta = (mu/2) (V0/V*_U)^2`, hence `V0/V*_U = sqrt(2 eta / mu)`.
* `lambda = h1/H`, `r = rho1/rho2`; the equal-mass closure gives
  `rho2 = rho_bar / (1 + lambda (r - 1))`, `rho1 = r rho2`.
* Family law (bending-dominated): `E/E_U = (rho/rho_bar)^2`,
  `sigma/sigma_U = (rho/rho_bar)^(3/2)`, `eps_d = 1 - alpha rho/rho_s`.
* `Fi` and `Ft` are positive in compression. `Ft = A sigma_k` while the front is inside layer `k`
  and has not reached the wall (the virgin material ahead transmits the plateau stress).

## Known defects of the previous review manuscript (must not reappear)

* **H1** Eqs. (1), (2) and (10) of the review contradict each other. With the Reid鈥揚eng support
  condition the virgin material ahead of the front transmits `sigma_pl`, so `Ft = A sigma_pl`, not
  zero. The unified statement is the control-volume identity
  `Fi - Ft = d/dt(p_absorber)`; the review's Eq. (1) is its steady, constant-velocity limit.
* **H2** The "about 7 times the plateau force" claim is wrong. At `Vy = 5 m/s`, `V0 = 10 m/s`,
  `Z V0/sigma_pl = 2`; wall reflection doubles it to about 4.
* **H3** "Specific capacity `sigma_pl eps_d/rho` varies weakly with density" contradicts the 3/2
  strength exponent. It scales as `rho^(1/2) (1 - alpha rho/rho_s)`.
* **H4** Fig. 4 of the review used the single-shock AB formula for `r < 1`, where the actual
  topology is the BA double shock. Models must be selected by order, not by convenience.
* **H5** The review's `Pi_e` used only the AB round trip and could not compare the two orders.
  The new phase metric is defined per layer and reported as a pair.
* **H6** Literature coverage must include Karagiozova & Alves (layered cellular stress waves),
  Zheng/Yu (graded cellular rods), Shen/Lu/Yu (double shocks) and Gupta et al. (closed forms).

## Stage gates

| Stage | Gate |
|-------|------|
| 0 | Charter, conventions, repository skeleton, RUNLOG |
| 1 | Every closed form SymPy-verified, or < 1e-6 vs RK45; assumptions table; analytic-vs-numerical table |
| 2 | V1鈥揤6 pass; energy closure < 1 %; sweep CSV and first figures; sequence-exchange interval identified |
| 3 | Mesh/seed sensitivity; 1D-vs-FE table; no cosmetic filtering. **Blocked without a solver licence.** |
| 4 | Findings Q1鈥換8, evidence tags, three-tier classification |
| 5 | Manuscript, macros generated from data, DOI-verified bibliography, compiled PDF |
| 6 | Adversarial review; zero fatal issues |

## Repository map

```
PROJECT.md            this charter
theory/               derivation.md + SymPy/numeric checks
solver1d/             event-driven (S1) and Lagrangian continuum (S2) solvers
fe/                   mesoscale input decks, generator and run manifest (not executed here)
data/raw/             immutable raw output
data/processed/       tidy CSV used by the paper
figures/              data figures generated by scripts
paper/                LaTeX (elsarticle) + generated macros + bib
analysis/             findings.md, evidence tables
review/               self_review.md
logs/RUNLOG.md        parameters, versions, hashes, conclusions
```

## Status log

See `logs/RUNLOG.md`. The current state is recorded at the end of every working session.

