# Findings (Stage 4, restricted to the evidence that exists)

Evidence tiers used below:

* **[V]** verified: closed form checked symbolically/numerically and reproduced by
  an independent numerical integration of the same model;
* **[1D]** supported by the event-driven 1D model only;
* **[OPEN]** cannot be decided with the present evidence (no mesoscale FE, no
  physical experiment, or the BA model is not validated).

The repository has **no mesoscale FE results**.  Every FE-dependent statement is
therefore `[OPEN]`, not a result.

---

## Q1 — How large is the FE error of the retained-mass arrest depth?

`[OPEN]`.  The closed form (1.8) and the S1 integration agree to `1.1e-9`
relative error over 367 cases (`data/processed/validation_s1.csv`).  That is a
code-verification result, not a validation against a mesoscale model.  The FE
error can only be measured after the Stage 3 decks have been run.

The one quantitative statement that can be made now is the difference between
the retained-mass arrest depth and the constant-mass approximation.  The latter
is `mu[-ln cos(theta0)]` with `sin(theta0) = V0/sqrt(V0^2+V*^2)`; the retained
mass result is `mu[sqrt(1+(V0/V*)^2)-1]`.  The relative difference grows with
`V0/V*` and is independent of `mu`; it reaches 35 % at `V0 = 2V*` (the previous
review's own numbers), so the retained mass is not a small correction.

## Q2 — How different is the bilayer wall threshold from the homogeneous equivalent?

`[V]` The closed form (2.7) reduces exactly to `eta = 1+1/(2mu)` at `r=1`
(`theory/check_t1_t2.py`).  Over the sweep
`mu in {0.5,1,2,5,10}`, `lambda_s in {0.2,0.3,0.5,0.7}`,
`r in {0.25,1/3,0.5}`:

| quantity | value |
|---|---|
| `eta_wall^AB / eta_wall^U` mean | 0.997 |
| range | 0.932 – 1.022 |
| largest positive | +2.2 % (`mu=0.5`, `lambda_s=0.3`, `r=0.25`) |
| largest negative | −6.7 % (`mu=10`, `lambda_s=0.7`, `r=0.25`) |

`[1D]` The **threshold** is therefore well approximated by the homogeneous
equivalent (within 7 % over this grid), which is a negative result for the
hypothesis that the layer-by-layer integration would move the wall threshold
substantially.  The layer-by-layer integration matters much more for the
**force histories** (Q3–Q5) than for the wall threshold.

Caution: the grid is limited to `r <= 0.5`; stronger contrasts at small `lambda_s`
can push the hard-layer density above the physical densification limit
`rho_s/alpha`, and those designs are excluded by `core.family_material`.

## Q3 — Do the AB and BA impact-end peaks exchange rank?

`[V]` **No, not within the R-PP-L model.**  For every one of the 300 physical
pairs in the sweep, the exact BA initial shock

```
Fi_BA(0+) = A sigma_h (1 + V0^2/V*_h^2)                         (F.1)
```

exceeds the AB shock-phase peak

```
Fi_AB,max = max{ A sigma_s (1+V^2/V*_s^2) M/(M+m_c) }          (F.2)
```

(`m_c` is the locked mass at the instant).  The ratio
`Fi_BA(0+)/Fi_AB,max` has min 1.014, mean 1.77, max 7.68; the count is 300/300
in favour of BA.  The reason is algebraic: the AB front meets the same hard
layer at `V_L < V0` and with the mass ratio `M/(M+m1) < 1`, so (F.2) is
strictly smaller than (F.1).

`[OPEN]` The **distal** ranking is not settled: the BA distal response after
`t=0+` is exactly the open item of C3.  The model supports only the statement
that BA loads the soft layer at `A sigma_s` from `t=0+`, whereas AB loads it
only after the front crosses the interface; the peak before densification is the
same in both orders.

Consequence: the interesting rank exchange is **AB versus the equal-mass
uniform absorber**, not AB versus BA.  A paper that claims an AB/BA exchange at
the impact end would be contradicting its own algebra.

## Q4 — Where does the "soft layer first" rule hold and where does it fail?

`[1D]` The rule is true only in the **arrest-limited** regime, where the striker
stops inside the soft layer:

| event | n/300 | mean `Fi_max^shock/Fi_max^U` | mean `Ft_max^shock/Ft_max^U` |
|---|---|---|---|
| arrest in layer 1 | 28 | 0.486 | 0.467 |
| front crosses the interface (arrest in layer 2 or wall) | 272 | 1.221 | 1.645 |

In the crossing regime the soft front **raises** both peaks relative to the
uniform absorber: the front eventually enters the hard layer, whose shock stress
and plateau exceed the equal-mass uniform values.  The soft layer buys a delay,
not a bound.  Across all 300 cases `Fi_max^shock/Fi_max^U` is below 1 in only
39.7 % of cases, while `Ft_max^shock/Ft_max^U` is above 1 in 90.7 % of cases.

The boundary is set by the lock-up condition (2.2)/(2.3): thick soft layers
(large `lambda_s`), strong contrast (small `r`), low `mu` and low `eta` promote
arrest; thin soft layers and high `mu`/`eta` promote crossing.  This is the
quantitative version of the "soft front is a limit case" argument of the
previous review, now with an explicit boundary.

## Q5 — Which stage controls the distal peak?

`[1D]` Before wall arrival the distal force is exactly `A sigma1` (front in
layer 1) or `A sigma2` (front in layer 2).  After wall arrival the S1 model adds
the elastic densification estimate (4.2), which can dominate: for
`mu=1`, `lambda_s=0.3`, `r=0.25`, `V0/V*=3`, the densification term raises
`Ft` from the shock value to several tens of MPa.  That estimate is an
**elastic upper bound** and depends linearly on `sqrt(E_d)`; it is not a
prediction.

`[OPEN]` Whether the measured distal peak is set by the incident shock, by the
densification branch, or by a re-shock from the reflected elastic precursor
cannot be decided without the mesoscale model.  The S1 densification peak is
reported only with `E_d` explicit and is excluded from all sequence rankings.

## Q6 — Where is the 1D model within 10 % of FE?

`[OPEN]`.  No FE data exist in this repository.  The Stage 3 matrix
(`fe/README.md`) defines the 12+ points and the three regimes; the validity map
is the first deliverable after the decks are run.

## Q7 — Can filtering alone reverse the ranking?

`[OPEN]`.  S1 produces piecewise-analytic histories without elastic
oscillations, so a filter study on S1 would be meaningless.  The question
requires the FE signals and the `fe = ce/H` filter convention; it is deferred to
Stage 3/4.

## Q8 — Shape of the equal-mass dual-end feasible domain

`[V]` The AB wall threshold is (2.7); the equal-mass mapping is (2.11).  The
contour `eta_wall^AB/eta_wall^U` over `(lambda_s, r)` is Fig. 6.  The feasible
domain is bounded by:

* `eta >= omega1(1+1/(2mu1))` (the soft layer is consumed),
* `eta >= eta_wall^AB` (the front reaches the wall),
* `rho_k < rho_s/alpha` (the densification strain is positive).

`[OPEN]` The BA half of the domain (the hard-first feasible set) requires the
validated double-shock model.  The previous review's Fig. 4 error (H4) is
avoided here by construction: `r<1` uses the AB model, and no AB formula is
applied to a hard-first stack.

---

## Corrections of the previous review's hard points

| ID | Correction | Evidence |
|----|------------|----------|
| H1 | `Ft = A sigma_pl` ahead of the front; `Fi-Ft = d/dt p_absorber`; the review's Eq. (1) is the steady limit, Eq. (10) with `Ft=0` is wrong | `[V]` (1.2)–(1.4), `theory/check_t1_t2.py` |
| H2 | `2 Z V0/sigma = 3.65` at 10 m/s, not 7; the precursor is clipped at yield | `[V]` `check_t4_t6.py` |
| H3 | `sigma eps_d/rho ~ rho^0.5(1-alpha rho/rho_s)`; capacity ratio 450/150 = 1.299, not 1 | `[V]` (6.5), `check_t4_t6.py` |
| H4 | model selected by order; the BA stack is not evaluated with the AB formula; the comparison pair is `(lambda,r) <-> (1-lambda,1/r)` | `[V]` §2.5 |
| H5 | `Pi_e` is defined per layer and reported as a pair; it swaps under the layer exchange | `[V]` (5.2), `check_t4_t6.py` |
| H6 | bibliography includes Karagiozova & Alves, Zheng/Yu, Shen/Lu/Yu, Gupta et al. with Crossref-verified DOIs | `[V]` `paper/refs.bib` (verification log in `logs/bib_check.csv`) |

---

## What the paper may and may not claim

May claim (with the tags above):

1. The retained-mass arrest depth/time and the unified end-force identity `[V]`.
2. The AB layer-by-layer wall threshold and wall velocity `[V]`.
3. The monotone impact-end ranking: BA > AB for every equal-mass pair `[V]`
   (within the R-PP-L model and the exact BA initial shock).
4. The soft-front rule holds only in the arrest-limited regime; in the crossing
   regime it raises both peaks relative to the uniform absorber `[1D]`.
5. The distal force before densification is `A sigma1` then `A sigma2`; the
   densification peak is an elastic upper estimate `[1D]`.

May not claim:

* any FE validation or 1D-vs-FE error bar (`[OPEN]`);
* a BA distal peak, BA wall velocity, or a distal AB/BA ranking (`[OPEN]`);
* a filter-induced ranking reversal (`[OPEN]`);
* a validated sequence-selection criterion for design (`[OPEN]`).

The paper's abstract and conclusions must be written from this list only.

---

## Close-out tiering (2026-12-02)

The project closes with the following status.  "Verified" means the claim rests
on both an analytic derivation (SymPy/RK45 checked) and an independent numerical
model; "open" means no model in this project can decide it.

| ID | contribution | status | evidence |
|---|---|---|---|
| C1 | homogeneous finite-mass arrest depth and time, retaining the locked mass | **verified** | closed form; SymPy + RK45 (1.1e-9); mesoscale arrest confirmed (FE13 stops inside the first layer) |
| C2 | AB layer-by-layer closed form: lock-up, wall threshold, wall velocity | **verified** | closed form; SymPy; event classification agrees with the mesoscale model in 9/9 cases |
| C3 | BA double-shock semi-analytical model | **derived, not validated** | `solver1d/ba.py`, energy closure 3–12 %, above the gate; the mesoscale BA results are its future benchmark |
| C4 | distal peak including a densification branch | **open** | the 2-D mesoscale model has no densification branch (measured slope 1–3 MPa); its distal peak is a support-contact event, not a material response |
| C5 | equal-mass dual-end feasible domain consistent with the family law | **constructed (1D) + supported** | 1D construction; the mesoscale exchange at FE02 and the λ-ordering confirm that the trade-off is real |
| C6 | validity map of the 1D model against mesoscale FE | **first-cut only** | event classification holds across the 12-case matrix; peak agreement cannot be established while C4 is open; no D/d or filter study |

The decisive new result is not a correction of the 1D model but a measured fact
about the sequence question: the ranking is organised by the soft-layer fraction
λ, not by the order.  With λ = 0.2 the soft-first stack is about 0.6 of the
hard-first at both ends; with λ = 0.7 it is up to 3.7 times worse at both ends;
at λ = 0.3 the two ends rank the orders oppositely.  That is a design rule with a
measured boundary, and it is the statement the paper closes on.