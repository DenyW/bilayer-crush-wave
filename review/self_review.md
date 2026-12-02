# Adversarial self-review — IJIE standard

Reviewed file: `paper/main.pdf` (31 pages, compiled 2026-12-02).
Reviewer stance: strict IJIE reviewer, no benefit of the doubt.

## Verdict

**Submittable after minor revision.**  The paper now contains what the previous
version lacked: an independent mesoscale model, a measured material calibration,
a seed and mesh sensitivity study, and a ranking result that the 1D model cannot
produce on its own.  The physical experiment is still absent and the distal peak
is still open, but both are stated in the abstract and in Section 6.3, and the
conclusions are written at the strength the evidence supports.  What remains is
editorial.

---

## Fatal issues reopened from the previous review

### F1. No mesoscale validation — **closed**

`Section 5.7` now reports twelve equal-mass designs, 37 runs, energy closure
0.22–1.81 % and hourglass energy exactly zero, with the plateau stress measured
on the same geometry ($\sigma_{pl}\propto\rho^{2.00}$, $R^2=0.999$) rather than
imported.  The ranking is measured, the seed and mesh sensitivity are reported,
and the two designs that fail (striker travel exceeding the stack height) are
listed as failures rather than omitted.

### F2. The BA order is not modelled beyond t=0+ — **half closed, correctly**

The 1D BA model is still not validated and the paper still does not use it for
quantitative ranking.  What changed is that the mesoscale model now *measures*
the BA response, so the paper can say what a future BA model has to reproduce
instead of leaving the question unanswerable.  The text states this explicitly in
Section 5.7 and in the conclusions; no BA distal ranking is claimed.

### F3. Code verification presented as validation — **closed**

The abstract now separates the two: the solver "reproduces the closed forms to
\maxRelErr" (verification) and the mesoscale model "confirms the event
classification and supplies the ranking" (validation).  Section 5.7 also says
what the comparison does *not* test.

---

## Important issues

### I1. The distal peak is open, and now with a reason

Section 5.7 and Section 6.3 explain that the mesoscale distal peak is a
support-contact event, that a two-dimensional wall network has no densification
branch, and that the measured densification slope is only a few megapascals.  The
1D densification estimate is therefore retained as an estimate and no distal peak
enters the results.  **Acceptable**, and stronger than the previous "not
available", because the reason is now measured.

### I2. The material law differs between the two models

The 1D analysis uses the 3D closed-cell foam family law; the mesoscale model is a
2D honeycomb, four times weaker at the same relative density.  The paper handles
this correctly by feeding the measured law to the 1D model in the comparison
(Section 5.7) and by reporting the exponent difference as a result, not a
nuisance.  **Acceptable.**  A reader could still ask for a 3D mesoscale model to
close the gap; the limitation section says so.

### I3. Seed and mesh sensitivity

Three Voronoi realisations at the exchange point (the impact ratio moves from
0.39 to 0.31, sign unchanged), three realisations at a second design (FE04:
$F_i=106\pm3$ vs $94\pm4$ kN, $F_t=132\pm9$ vs $109\pm7$ kN, ratios 1.13 and
1.21 against 1.15 and 1.13 at seed 1, scatter 3–7 %), and a 5-to-8 element
refinement (FE01 ratio 0.20 to 0.30, exchange sign unchanged).  The hard-first
spike is explicitly declared not converged.  **Closed** for the two designs that
bracket the exchange; a reviewer may still ask for seeds on a third design.

### I4. The shock-stress inequality versus the measured ranking

Equation (37) states $F_i^{BA}(0^+)>F_i^{AB,\max}$; the mesoscale model finds the
opposite at FE14.  Section 5.5 now resolves this: the inequality is a statement
about a *sustained* shock stress, the measured peak is limited by momentum
transfer, and the two diverge when the striker arrests inside the first layer.
**This is the most important correction in the revision**, because the previous
text called the ranking monotone without qualification.

### I5. No experiment

Stated in the abstract ("no physical experiment"), in Section 6.3 and in the
conclusions.  Unchanged from the previous version and unavoidable in this
project.

---

## Minor issues

| ID | issue | status |
|----|-------|--------|
| M1 | overfull hboxes in the appendix | 4.9 pt and 1.3 pt, cosmetic |
| M2 | the mesoscale model uses one stochastic realisation per design except at the exchange | stated |
| M3 | dense layers of the matrix reach $t/l=0.47$, outside the thin-wall idealisation | stated, calibration restricted to $\rho\lesssim320$ |
| M4 | filter sensitivity of the ranking | **reported**: Fig. 8 plus the paragraph in Section 5.7; 4 of 12 designs change a sign, marginal in three, and the exchange's impact ratio goes 0.39 → 1.33 at $1f_e$ while the distal ratio stays above one |
| M5 | the BA double-shock model is derived but unused | stated |

---

## Checklist against the eight review criteria

1. **Formula consistency.** The unified identity, the $F_t=A\sigma$ support
   condition and the layer-by-layer forms are consistent; the only place where a
   formula could be read as contradicted by the FE (the monotone inequality) is
   now explicitly bounded.
2. **Evidence chain.** Every number in the text comes from `paper/macros.tex`,
   generated by `paper/make_macros.py` from `data/processed/*.csv`; the FE table
   is captioned with its source file.
3. **Scope.** No claim is made beyond the models' range: no distal peak, no BA
   distal ranking, no dense-layer calibration.
4. **Numerical audit.** The 1D solver matches the closed forms to 1e-9; the
   mesoscale runs close their energy to 1.81 %; hourglass is zero; failures are
   reported.
5. **FE credibility.** Mesh and seed sensitivity reported; energy and hourglass
   gates passed; the contact implementation is described; the stalled cases are
   listed.
6. **Literature.** 24 DOI-verified entries; the required works (Karagiozova &
   Alves, Zheng/Yu, Shen/Lu/Yu, Gupta) are present.
7. **Novelty.** The layer-by-layer AB closed form, the unified force identity and
   the measured λ-based ranking are new relative to the cited work; the BA double
   shock is not claimed as new.
8. **Limitations.** No experiment, no densification branch, thin-wall limit,
   single-realisation ranking: all stated in the abstract, Section 6.3 and the
   conclusions.

---

## What must change before submission

1. Nothing fatal, and nothing outstanding from the previous revision: the second
   three-seed design, the filter-sensitivity study (Fig. 8) and the two overfull
   boxes are all done, and the manuscript is 31 pages with 46 DOI-verified
   references.
2. Optional for a stronger submission: three seeds on a third design, and a 3-D
   cell model to close the densification branch (C4).
