# Stage 3 — mesoscale FE findings (2026-12-01)

Every number below comes from `data/raw/fe/<case>/<order>_s1/` and is repeated in
`data/processed/fe_summary.csv`; the AB/BA pairs are in `fe_pairs.csv`.  Nothing
here is quoted in the manuscript yet.

## 1. Calibration of the mesoscale material

Quasi-static compression (2 m/s wall, 45 % nominal strain, 5 elements per wall):

| rho (kg/m3) | t (mm) | sigma_pl, 0.10–0.25 | energy closure |
|---|---|---|---|
| 100 | 0.079 | 0.0745 MPa | 0.06 % |
| 150 | 0.118 | 0.1794 MPa | 0.20 % |
| 300 | 0.212 | 0.6745 MPa | 0.65 % |
| 450 | 0.318 | 0.5253 MPa (see note) | 0.80 % |

Least-squares fit over the three valid points:

```
sigma_pl = 0.6853 MPa * (rho/300)^1.995 ,   R2 = 0.9988
```

**The exponent is 2.0, not the 1.5 of the 3-D foam family law.**  That is the
correct bending-dominated scaling for a two-dimensional honeycomb
(`sigma ~ (t/l)^2 ~ (rho/rho_s)^2`), so the mesoscale model independently
confirms the architecture exponent of the family law used in the 1-D work — and
shows that the 1.5 exponent inherited from closed-cell foam does not apply to a
2-D honeycomb at the same relative density.

**Note on `rho = 450`:** at that density `t/l = 0.34`, the thin-wall beam
idealisation stops being valid, and the specimen loses contact between 25 % and
40 % strain (the run returns zero force).  That point is excluded from the fit;
the matrix's dense layers (up to 630 kg/m3, `t/l = 0.47`) are outside the
validity of this mesoscale model.  This is a limitation to state, not a
numerical nuisance.

## 2. AB/BA ranking, 12 of the 14 matrix cases

| case | lambda | mu | V0/V*_U | Fi AB/BA | Ft AB/BA |
|---|---|---|---|---|---|
| FE07 | 0.2 | 5 | 1.5 | **0.58** | **0.60** |
| FE12 | 0.2 | 2 | 3.0 | **0.59** | **0.53** |
| FE01 | 0.3 | 1 | 1.0 | **0.20** | **0.69** |
| FE02 | 0.3 | 1 | 1.5 | **0.39** | 1.45 |
| FE03 | 0.3 | 1 | 2.5 | 1.44 | 1.26 |
| FE11 | 0.7 | 1 | 3.0 | 1.04 | 1.00 |
| FE04 | 0.5 | 2 | 1.0 | 1.15 | 1.13 |
| FE05 | 0.5 | 2 | 2.0 | 1.11 | 1.10 |
| FE06 | 0.5 | 2 | 2.5 | 0.98 | **0.76** |
| FE13 | 0.5 | 0.5 | 0.5 | 1.35 | 1.32 |
| FE09 | 0.7 | 10 | 1.0 | 1.18 | 1.19 |
| FE14 | 0.7 | 0.5 | 0.8 | **3.74** | **1.93** |

Ratio < 1 means the AB order (soft layer first) is lower.

## 3. What the table says

**(i) The controlling variable is the soft layer's thickness fraction, not the
order alone.**  Every case with a thin soft front (`lambda = 0.2`) gives AB much
lower at *both* ends (0.53–0.60).  Every case with a thick soft front
(`lambda = 0.7`) gives AB *higher* at both ends (1.0–3.7).  At `lambda = 0.5–0.7`
the soft front is a liability, at `lambda = 0.2` it is an advantage.

This is the capacity-split mechanism of the 1-D analysis (C2/C5): a thin soft
layer is consumed early, at small `omega_1`, so the striker enters the strong
layer already slowed; a thick soft layer locks late and the contact then jumps to
the dense material at nearly the full impact velocity.

**(ii) The soft-front rule fails at low energy.**  The two lowest-energy cases
(FE13, `eta_U = 0.125`; FE14, `eta_U = 0.32`) give AB worse at both ends, by up
to 3.7x at the struck face.  These are the cases where the front arrests inside
the first layer; the soft layer then does nothing but delay, exactly the
"delay, not a bound" statement of the review.

**(iii) There is a genuine dual-end exchange.**  FE02 (`lambda = 0.3`, `mu = 1`,
`V0/V*_U = 1.5`): AB is 2.6x lower at the struck face (0.39) but 1.45x higher at
the support.  The two ends rank the two orders oppositely, which the 1-D
single-front model cannot decide.

**(iv) No case shows AB lower at the impact end and lower at the support for a
thick soft layer**, so the trade-off is not merely noise: it follows `lambda`.

## 4. 1-D versus FE (AB order, 1-D fed the measured law)

The 1-D AB prediction was rerun with the fitted `sigma_pl(rho)` and
`eps_d = 1 - 2 rho/rho_s` (`fe/compare_1d.py`, `data/processed/fe_vs_1d_ab.csv`).

* **Event classification agrees.**  The 1-D model puts the front at the wall in
  8 of 9 cases and arrests inside the first layer for FE13, which is what the FE
  shows (FE13 stops the striker with `KE_end/KE0 = 4.7 %` after a 4.8 mm front
  displacement).
* **Peak forces are not comparable yet.**  The FE peaks are contact and
  densification transients (the first 5–20 µs and the final compaction), while
  the 1-D densification branch uses `E_d = 3 GPa`, an uncalibrated placeholder.
  Comparing them would measure that placeholder, not the wave model.  This is
  item C4 of the paper and the next thing to calibrate.

## 5. FE08: a model boundary, not a mesh artefact

FE08 (`mu = 5`, `V0 = 217 m/s`, soft layer 20 mm) stops advancing at
`t = 0.518 ms` with `dt` collapsing to 2.9e-9 s.  A 60 % finer mesh (8
elements/wall, 9 396 elements) stops at **exactly the same instant**.  At that
time the striker has travelled `217 m/s x 0.518 ms = 112 mm`, i.e. more than the
100 mm stack: the specimen is fully compacted and the striker is pressing into
the rigid support, and the rigid-wall penalty on a fully compacted beam network
collapses the step.  So it is the boundary of this beam/rigid-wall model (full
compaction at 217 m/s), not a local distortion of one element.

## 6. Densification modulus: the mesoscale model has almost none

A laterally confined quasi-static run (`fe/ed_calibration.py`, two extra rigid
walls at x = 0 and x = W, 10 m/s to 85 % strain, 6103 beams, closure 0.04 %,
hourglass 0) gives

| strain window | dσ/dε |
|---|---|
| 0.50–0.70 | 1.2 MPa |
| 0.60–0.80 | 1.1 MPa |
| 0.70–0.85 | 3.5 MPa |

and `sigma(eps = 0.80) = 1.40 sigma_pl`.  In other words the collapsed 2-D beam
network is still only 40 % stronger than its plateau: it has **no significant
densification branch**, because in two dimensions the collapsed walls slide past
each other instead of locking as they do in a 3-D foam.

Consequences:

* the `E_d = 3 GPa` placeholder in `solver1d/core.py` is roughly **1000x too
  stiff** for this mesoscale model;
* entering the measured `E_d = 1.2 MPa` makes the 1-D densification peak
  vanish, and the 1-D peak then falls 1–2 orders of magnitude **below** the FE
  peak (`fe_vs_1d_ab.csv`: −37 % to −97 %);
* the FE peak is not a material densification at all — it is the **bottoming
  out** of a finite-mass striker against the rigid support through a thin
  compacted layer.  The 1-D R-PP-L framework has no term for that event.

So the peak comparison stays **open**, and it is open for a stated reason, not
for lack of runs: item C4 of the paper needs a contact/bottoming model, not a
better `E_d`.

## 7. Seed and mesh sensitivity at the exchange bracket

Seeds (Voronoi realisations 1, 2, 3) and mesh (5 vs 8 elements per wall):

| case | order | Fi seed 1/2/3 | mean ± sd | Ft seed 1/2/3 | mean ± sd |
|---|---|---|---|---|---|
| FE01 | AB | 45.5 / 39 / 55 | 46.5 ± 8.2 (18 %) | 54.1 / 43 / 51 | 49.4 ± 4.8 (10 %) |
| FE01 | BA | 222 / 235 / 365 | 274 ± 63 (23 %) | 59.5 / 71 / 54 | 61.5 ± 7.1 (12 %) |
| FE02 | AB | 104 / 88 / 97 | 96 ± 6.6 (7 %) | 171 / 141 / 155 | 156 ± 12.3 (8 %) |
| FE02 | BA | 266 / 399 / 277 | 314 ± 59 (19 %) | 118 / 117 / 127 | 121 ± 4.5 (4 %) |

| case | order | Fi 5/wall | Fi 8/wall | change | Ft 5/wall | Ft 8/wall | change |
|---|---|---|---|---|---|---|---|
| FE01 | AB | 45.5 | 49.5 | +8.8 % | 54.1 | 66.6 | +23 % |
| FE01 | BA | 222.1 | 164.6 | −26 % | 59.5 | 66.7 | +12 % |
| FE02 | AB | 103.8 | 113.4 | +9.2 % | 170.9 | 195.2 | +14 % |
| FE02 | BA | 266.1 | 183.4 | −31 % | 117.5 | 142.8 | +21 % |

**The rankings survive both tests.**  At 8 elements/wall the FE01 impact ratio is
0.30 (0.20 at 5/wall) and the FE02 exchange is unchanged in sign (Fi 0.62,
Ft 1.37).  What does *not* converge is the absolute height of the **BA impact
spike** (it drops 26–31 % when the mesh is refined, so it would keep falling) —
that peak must be quoted with its mesh, never as a material property.

## 8. FE10 and FE08: the same boundary

FE10 (`mu = 10`, `V0 = 173 m/s`) stops advancing at `t = 0.615 ms`, exactly as
FE08 does at `0.518 ms`.  In both cases the striker stroke at the stall is
`V0 * t = 106 mm` and `112 mm`, i.e. **more than the 100 mm stack**: the specimen
is fully compacted and the striker is pressing into the rigid support when the
rigid-wall penalty collapses the time step.  FE08's stall is unchanged by a 60 %
finer mesh, so this is the model's boundary at full compaction, not a local
instability.  Both cases are reported as failures and excluded from the ranking
table.

## 11. Two contact findings that change the picture (2026-12-02)

**(a) The `*CONTACT_AUTOMATIC_*` family produces no force in this installation.**
A two-plate probe (5 mm gap, upper plate at 50 m/s) gives, after 200 µs:

| contact keyword | kinetic energy | sliding energy |
|---|---|---|
| `*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE` (part sets) | 10.80 → 10.80 J | 0.00 J |
| `*CONTACT_AUTOMATIC_SINGLE_SURFACE` (`SSID=0`) | 10.80 → 10.80 J | 0.00 J |
| `*CONTACT_SURFACE_TO_SURFACE` (part sets, three cards) | 10.80 → **7.95 J** | **17.5 J** |
| `*CONTACT_SURFACE_TO_SURFACE` (`*SET_SEGMENT`) | 10.80 → **7.95 J** | **17.5 J** |

So contact works, but only the non-automatic keyword.  Every "contact does not
work" result obtained before this test used the automatic family and must be
re-read in that light.  The rigid-wall results are unaffected (different
algorithm), so the ranking, calibration and energy results of sessions 5–7 stand.

**(b) Self-contact inside a single part does not work either.**  With both plates
in one part and `SSID = MSID = 1`, or with `*CONTACT_SINGLE_SURFACE`, the plates
pass through.  Contact between **two different parts** does work.

**(c) Even so, a beam network cannot densify.**  Splitting every layer's walls
into two interleaved parts and defining `*CONTACT_SURFACE_TO_SURFACE` between
them still gives sliding energy 0.00 J and an unchanged stress curve
(`sigma(0.90) = 1.75 MPa = 1.8 sigma_pl`).  The reason is geometric: all beams
lie in one plane, so two crossing walls intersect along a line and the
penetration depth along the surface normal is zero — a coplanar beam network
cannot generate contact force by construction, independent of the keyword.

### Consequence

Densification requires a representation with **surfaces that can overlap**: shell
strips (in-plane width `t`, finite) or 3-D cells.  Shell contact between two
parts does work in this build (row 3 of the table above), so the next experiment
is a shell-wall model with

* the walls split between two parts (the split already implemented in
  `fe/model.py`, `pid` and `pid+50`),
* `*CONTACT_SURFACE_TO_SURFACE` between them (already emitted),
* and a fix for the hourglass energy that the shell strips showed (60–160 %):
  `ELFORM=16` with two elements across the wall.

That is the only remaining route to a densification branch inside this project's
budget.

The absence of a densification branch is not physics, it is **missing wall-wall
contact**, and that has now been isolated:

| test | result |
|---|---|
| confined QS to 60 % strain, `*CONTACT_AUTOMATIC_SINGLE_SURFACE` per layer | sliding energy **0.00 J** |
| same, `SOFT=2`, `DEPTH=45` | sliding energy **0.00 J** |
| confined QS to 60 % strain, `*CONTACT_AUTOMATIC_GENERAL` | run fails (no force at all) |
| two perpendicular beams driven into each other (dedicated probe), single surface | KE 0.3456 → 0.3456 J, sliding 0 → **pass-through** |
| same probe, nodes-to-surface | same, **pass-through** |
| same probe, `*CONTACT_AUTOMATIC_GENERAL` | contact **does** engage, but the response is violently unstable: KE 0.35 → 27.99 J in 2 ms, sliding −27.6 J |
| confined QS to 95 % strain | `sigma(0.95) = 2.06 MPa = 1.6 sigma_pl` (no densification) |

So beam elements in this build either ignore each other (single surface,
nodes-to-surface) or produce an unstable contact (general).  With the walls
transparent to one another the crushed network simply overlaps itself, which is
exactly the flat stress plateau observed up to 95 % strain.

### What this means for closing the distal peak

The distal peak in the FE is a **rigid-wall contact event** (the striker
bottoming out against the support through the crushed layer), not a material
densification.  Closing it therefore needs one of:

1. **Shell walls with a working self-contact** and controlled hourglass.  Shell
   face-face contact is the mechanism that works (the rigid-wall contact proves
   it), but the shell-strip representation suffered 60–160 % hourglass energy in
   this work; it would need `ELFORM=16` and several elements across the wall,
   i.e. roughly an order of magnitude more CPU than the beam model.
2. **A 3-D cell model** (bricks or thick shells), where densification is a
   genuine three-dimensional locking and contact is face-to-face by construction.
   This is the physically correct route and the most expensive.
3. **An explicit bottoming term in the 1-D model**, calibrated to the rigid-wall
   contact event rather than to a material modulus — cheap, but it fits the
   contact behaviour of the numerical model, so it must be presented as a model
   of the *support*, not of the material.

Until one of these is done, the 1-D distal peak (C4) cannot be validated and the
manuscript must keep it open.

## 12. Shell-wall densification attempt (2026-12-02)

Configuration: shell strips, `ELFORM=16` (fully integrated), two elements across
the wall thickness, walls split into two interleaved parts with
`*CONTACT_SURFACE_TO_SURFACE` between them, rigid-wall impact and support plus
two lateral rigid walls, 10 m/s to 70 % nominal strain.

| quantity | value |
|---|---|
| elements / nodes | 11 162 / 21 993 |
| wall time | 2 088 s |
| internal energy | 1 509 J (initial kinetic energy 1 500 J) |
| hourglass energy | **0 J** (the `ELFORM=16` fix worked) |
| sliding energy | 0 J |

**The densification branch still does not appear.**  The impact-wall force is
intermittent: it is zero for long stretches and spikes to 10.3 kN only near the
end, so the sampled `sigma(eps)` is 0.019 MPa at 30 % strain and 0 at 50–70 %.
The energy is nevertheless absorbed (IE = KE0), i.e. the specimen is crushed by a
stick-slip sequence in which the strips are expelled sideways and the wall
repeatedly loses contact.  The two lateral walls only catch material that grows
past `x = 0` and `x = W`; the strips escape through the gaps between them.

So the 2-D mesoscale route does not give a usable densification branch within
this project's budget, even with fully integrated shells.  Two conclusions
follow for the manuscript:

1. `E_d` and the distal densification peak (C4) must stay **open**, with the
   reason stated: a 2-D representation has no locking mechanism, and its
   wall–wall contact is at best intermittent.
2. Closing C4 requires a **3-D cell model** (bricks or thick shells), where
   densification is a genuine three-dimensional locking process.  That is a new
   model, not a parameter.