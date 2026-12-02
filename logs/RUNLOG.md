# RUNLOG

All times are Asia/Shanghai.  Git is not installed in this environment; file
hashes are used instead of commit ids.

## Environment

| item | value |
|------|-------|
| date | 2026-11-30 |
| Python | 3.14.0 (bundled DSH runtime) |
| numpy / scipy / sympy / matplotlib | 2.3.5 / 1.18.1 / 1.14.0 / 3.11.2 |
| LaTeX | TinyTeX 2026, pdfTeX 3.141592653-2.6-1.40.29 |
| FE solver | **none** (LS-PrePost 2025 only; no LS-DYNA/Abaqus/OpenRadioss/ANSYS solver) |
| git | not available |

## 2026-11-30 22:11 鈥?migration to the machine with LS-DYNA (session 2)

**Environment re-audit on the new machine.** The table above describes the old
machine and is kept for the record. Current machine:

| item | value |
|------|-------|
| LS-DYNA | R13.0 (`C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe`, double, SMP) and R11.0 (`D:\LSDYNA\program\...`) |
| licence | ANSYS licensing; a 1-element deck and a 16 006-node honeycomb deck both reach normal termination |
| CPUs / RAM | 16 logical / 64 GB |
| LaTeX | **none** (no pdflatex, xelatex, miktex, tectonic); `paper/main.pdf` cannot be rebuilt here yet |
| Python | DSH runtime 3.12 with numpy 2.3.5 / scipy 1.16.3 / sympy 1.14.0 / matplotlib 3.10.7 installed in `C:\Users\DELL\AppData\Local\dsh-pylibs` (ASCII path; the workspace path is non-ASCII and breaks site-packages discovery) |
| git | still not available |

**Stage 3 work done in session 2** (details in `fe/FE_STATUS.md`):

* `fe/geom.py` 鈥?2-D Voronoi honeycomb generator (jittered seeds + Lloyd,
  mirror ghosts, clipping, wall network); a perfect triangular seed set gives the
  regular hexagonal control. Realised density from the measured wall length:
  299.99996 kg/m3 against a 300 target.
* `fe/model.py` 鈥?full LS-DYNA deck writer: shell-strip walls (in-plane width =
  wall thickness `t`, shell thickness = specimen depth `B`, wall material scaled
  by `B/t` so membrane/bending/mass are exact), rigid impactor of mass `M = mu ma`,
  rigid support, sets, initial velocity, plane-strain SPC, contacts, ASCII
  databases.
* A complete uniform case runs: 5 583 shells, 50 000 cycles in 330 s on 8 cores,
  initial kinetic energy exactly 1.125 kJ = 0.5路0.3路86.6^2.

**Blocker (no FE result is claimed):** the contact never develops force 鈥?the
impactor passes through the specimen, kinetic energy stays exactly 1.125 kJ,
internal/sliding energies stay 0 and every `rcforc` entry is zero. The contact
surfaces are built (messag: slave part 1, master part 90, finite surface time
steps), so the part sets are read; five contact variants (surface-to-surface with
SOFT=1/2, single surface with `SSID=0`, nodes-to-surface, and a meshed plate)
all give zero force. Fixing this is the first task of the next session; the plan
is written in `fe/FE_STATUS.md` 搂4.

## 2026-12-01 08:06 - session 3: contact root-caused, beam model built

**Contact root cause.** The impactor was a rigid *plate* with
`*CONTACT_AUTOMATIC_*` pressing on the **top edges** of vertical walls.
LS-DYNA shell contact is face-to-face and does not see shell/beam *edges*, so the
plate passed through the specimen (KE constant, IE zero, rcforc all zero) - the
same result for all five contact variants tried in session 2.  Replacing the
plate by `*RIGIDWALL_PLANAR_MOVING` (top) and `*RIGIDWALL_PLANAR` (bottom)
fixed it: wall forces appear in `rwforc` (columns: time, wall#, normal force,
x, y, z force).

**Keyword bug.** A numeric value filling all ten columns (e.g. `0.00023524`)
is read as a continuation of the previous number, silently corrupting sections
and densities.  `fmt()` now caps every field at 9 characters.

**Models compared** (uniform case, mu=1, V0=V*_U):

| model | elements | wall time | hourglass/IE | energy closure | Fi peak |
|---|---|---|---|---|---|
| shell strip, 1 across | 5 581 | 350 s | 160 % | 1.3 % | 138 kN |
| shell strip, 2 across | 11 162 | 1 834 s | 67 % | 0.7 % | 138 kN |
| beam (Hughes-Liu) | 5 581 | **37 s** | **0 %** | 0.3-1.0 % | 154 kN |

The beam model is the only usable one on cost and hourglass, **but its
quasi-static plateau is ~0** (tens of N instead of tens of kN) and a 1 N
cantilever tip load gives exactly zero deflection, so the beam section is not
being applied as intended.  **No FE number is used** until that is fixed; the
status and the next three steps are in `fe/FE_STATUS.md` section 3a.

Code added: `fe/post.py` (glstat/rwforc parsing, raw and filtered peaks at
1/2/5/10 fe, energy closure, hourglass fraction), `fe/sweep.py` (matrix
runner writing `data/processed/fe_summary.csv`).

## 2026-12-01 10:00 - session 4: quasi-static calibration closed

**Last defect fixed.** In beam mode the wall segments were still trimmed by t/2
at both ends, so they did not share the Voronoi vertices: the network was a set
of free-floating beams and carried no load (22 N plateau).  Beams now keep the
full wall length so vertices are shared; the mass closure uses the untrimmed
length.  Plateau force went from 22 N to 6-7 kN.

**Quasi-static calibration** (`fe/quasistatic.py`, uniform rho=300, 2 m/s,
45 % strain):

| elements/wall | elements | wall | sigma_pl (0.10-0.25) | closure | hourglass |
|---|---|---|---|---|---|
| 4 | 5 088 | 194 s | 0.732 MPa | 0.63 % | 0 |
| 6 | 7 154 | 365 s | 0.691 MPa | 0.65 % | 0 |
| 8 | 9 255 | 558 s | 0.674 MPa | 0.65 % | 0 |

Mesh sensitivity 8.3 % overall, 2.5 % between the two finest.  The family law
(3 MPa at 300 kg/m3) is 4.4x above the 2-D honeycomb value; the 1-D model must
be fed the measured plateau stress in any comparison.

**Dynamic check at matched conditions** (V0/V*=1 with V*=41.9 m/s, mu=1, eta=0.5):

| mesh | Fi max | Ft max | KE0 -> KE_end | IE | closure |
|---|---|---|---|---|---|
| 5/wall | 31.6 kN | 13.5 kN | 262.9 -> 8.3 J | 243 J | 0.38 % |
| 8/wall | 20.5 kN | 14.5 kN | 262.9 -> 7.7 J | 245 J | 0.30 % |

The striker is arrested inside the specimen as eta=0.5 requires; Ft = 2 A sigma_pl
is the elastic precursor doubling that R-PP-L does not contain.  Open issue: the
impact peak is 35 % mesh sensitive (contact transient).

**First bilayer result** (FE01, mu=1, V0/V*_U=1): AB 44.7 / 41.2 kN,
BA 222.1 / 59.5 kN (impact / distal), both arrest, closure 0.53-0.60 %,
hourglass 0.  Archived in `data/raw/fe/` and `data/processed/fe_summary.csv`.

## 2026-12-01 11:00 - session 5: FE matrix (10 of 14 cases, 32 runs)

Model: beam walls, 5 elements/wall, D/d=20, seed 1, rigid-wall impact/support.
All 32 runs pass the energy gate (closure 0.30-1.81 %, hourglass exactly 0).

AB/BA ranking (ratio < 1 means the soft-first order is lower):

| case | mu | V0/V*_U | Fi AB/BA | Ft AB/BA |
|---|---|---|---|---|
| FE01 | 1 | 1.0 | 0.20 | 0.69 |
| FE02 | 1 | 1.5 | 0.39 | **1.45** |
| FE03 | 1 | 2.5 | 1.44 | 1.26 |
| FE04 | 2 | 1.0 | 1.15 | 1.13 |
| FE05 | 2 | 2.0 | 1.11 | 1.10 |
| FE06 | 2 | 2.5 | 0.98 | 0.76 |
| FE07 | 5 | 1.5 | 0.58 | 0.60 |
| FE11 | 1 | 3.0 | 1.04 | 1.00 |
| FE12 | 2 | 3.0 | 0.59 | 0.53 |
| FE13 | 0.5 | 0.5 | 1.35 | 1.32 |

* FE02 is a genuine dual-end exchange: AB 2.6x lower at the struck face,
  1.45x higher at the support.
* FE13 (arrest inside the first layer) contradicts the soft-front rule at both
  ends: the soft layer locks and the contact jumps to the dense layer.
* FE08 (mu=5, 217 m/s) **stalled** - the time step collapses at t=0.51 ms.
  FE09, FE10, FE14 not run.  Reported as failures, not omitted.
* Caveat: the 2-D honeycomb is 4.4x weaker than the 3-D foam family law at the
  same density, so every case sits at an effective eta 4.3x above its nominal
  value.  The table is a ranking result at the FE material.

Files: `data/processed/fe_summary.csv` (32 rows), `fe_pairs.csv` (10 pairs),
`analysis/fe_findings.md`.

## 2026-12-01 20:20 - session 6: density calibration, 12-case matrix, FE08 diagnosed

**Quasi-static calibration at four densities** (`fe/quasistatic.py density`):

| rho | t | sigma_pl (0.10-0.25) | closure |
|---|---|---|---|
| 100 | 0.079 mm | 0.0745 MPa | 0.06 % |
| 150 | 0.118 mm | 0.1794 MPa | 0.20 % |
| 300 | 0.212 mm | 0.6745 MPa | 0.65 % |
| 450 | 0.318 mm | excluded | - |

Fit over the three valid points: `sigma_pl = 0.6853 MPa (rho/300)^1.995`,
R2 = 0.9988.  **The exponent is 2.0**, the correct 2-D bending-dominated scaling,
not the 1.5 of the 3-D foam family law.  The 450 kg/m3 point is excluded: at
t/l = 0.34 the thin-wall beam idealisation fails and the specimen loses contact
between 25-40 % strain.

**Matrix extended to 12 of 14 cases** (38 runs; FE10 at mu=10 runs at 45
cycles/s and would need ~3 h, FE08 stalls - see below).  Every run passes the
energy gate (closure 0.30-1.81 %, hourglass exactly 0).

The ranking is organised by the soft-layer thickness fraction lambda:

| lambda | cases | Fi AB/BA | Ft AB/BA |
|---|---|---|---|
| 0.2 | FE07, FE12 | 0.58, 0.59 | 0.60, 0.53 |
| 0.3 | FE01, FE02, FE03 | 0.20, 0.39, 1.44 | 0.69, 1.45, 1.26 |
| 0.5 | FE04, FE05, FE06, FE13 | 1.15, 1.11, 0.98, 1.35 | 1.13, 1.10, 0.76, 1.32 |
| 0.7 | FE09, FE11, FE14 | 1.18, 1.04, 3.74 | 1.19, 1.00, 1.93 |

* thin soft front (lambda=0.2): AB lower at both ends;
* thick soft front (lambda=0.7): AB higher at both ends (up to 3.7x);
* FE02 is a dual-end exchange (AB 2.6x lower at impact, 1.45x higher distally);
* the two lowest-energy cases (FE13, FE14) contradict the soft-front rule.

**1-D comparison**: with the fitted law, the 1-D AB model classifies the event
correctly in 9 of 9 cases, but the peak comparison is blocked by the
uncalibrated densification branch (E_d = 3 GPa placeholder).

**FE08 diagnosed**: a 60 % finer mesh stalls at exactly the same instant
(t = 0.518 ms), when the striker has travelled 112 mm > H = 100 mm, i.e. when the
fully compacted stack is pressed into the rigid support.  Model boundary, not a
local instability.

Files: `data/processed/fe_summary.csv` (38 rows), `fe_pairs.csv` (12 pairs),
`fe_vs_1d_ab.csv`, `sigma_law.json`, `analysis/fe_findings.md`.

## 2026-12-01 21:30 - session 7: E_d, peak comparison, seeds/mesh, FE10

**E_d calibration** (`fe/ed_calibration.py`, laterally confined, 85 % strain,
6103 beams, closure 0.04 %, hourglass 0): dsigma/deps = 1.1-3.5 MPa over
50-85 % strain, and sigma(0.8) = 1.40 sigma_pl.  The 2-D beam network has
essentially no densification branch (collapsed walls slide in-plane instead of
locking).  The 1-D placeholder `E_d = 3 GPa` is ~1000x too stiff for it; with
the measured value the 1-D densification peak disappears and the 1-D peak falls
37-97 % below the FE peak.

**Peak comparison stays open**: the FE peak is the bottoming out of the striker
against the support through a thin compacted layer, an event the R-PP-L
framework has no term for.  This is item C4, not a missing run.

**Seeds (1/2/3) and mesh (5 vs 8/wall) at FE01/FE02**:

| case | order | Fi mean +- sd | mesh change |
|---|---|---|---|
| FE01 | AB | 46.5 +- 8.2 (18 %) | +8.8 % |
| FE01 | BA | 274 +- 63 (23 %) | -26 % |
| FE02 | AB | 96 +- 6.6 (7 %) | +9.2 % |
| FE02 | BA | 314 +- 59 (19 %) | -31 % |

Rankings survive both: FE01 impact ratio 0.30 at 8/wall (0.20 at 5/wall), FE02
exchange unchanged in sign (Fi 0.62, Ft 1.37).  The absolute height of the BA
impact spike does not converge and must be quoted with its mesh.

**FE10** (mu=10, V0=173 m/s) stalls at t = 0.615 ms, stroke 106 mm > H = 100 mm -
the same full-compaction boundary as FE08 (stroke 112 mm).  Both reported as
failures.

Files: `fe_summary.csv` (39 rows), `fe_pairs.csv`, `fe_vs_1d_ab.csv`,
`ed_calibration.json`, `ed_curve.csv`, `analysis/fe_findings.md` (sections
6-8 rewritten).

## 2026-12-01 22:40 - session 8: wall-wall contact isolated as the blocker

**Evidence that beam walls do not interact:**

| test | result |
|---|---|
| confined QS 60 % strain, single surface (per layer) | sliding 0.00 J |
| same, SOFT=2 DEPTH=45 | sliding 0.00 J |
| confined QS 60 % strain, general contact | run fails, no force |
| two-beam probe, single surface | KE 0.3456 -> 0.3456 J, pass-through |
| two-beam probe, nodes-to-surface | pass-through |
| two-beam probe, general contact | contact engages but unstable: KE -> 27.99 J in 2 ms |
| confined QS to 95 % strain | sigma(0.95) = 2.06 MPa = 1.6 sigma_pl |

The crushed beam network therefore overlaps itself instead of locking: the model
has no densification branch by construction of the contact, not by physics.

**Consequence**: the distal peak in the FE is a rigid-wall contact event (the
striker bottoming out on the support), so closing C4 needs either shell walls
with working self-contact and controlled hourglass, a 3-D cell model, or an
explicit bottoming term in the 1-D model calibrated to the support contact.  All
three are written up in `analysis/fe_findings.md` section 10.

No new FE numbers were produced in this session; the ranking and calibration
results of sessions 5-7 stand unchanged.

## 2026-12-02 09:30 - session 9: the AUTOMATIC contact keywords do nothing here

Two-plate probe (5 mm gap, upper plate at 50 m/s, 200 us):

| contact keyword | KE | sliding |
|---|---|---|
| `*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE` (part sets) | 10.80 -> 10.80 J | 0.00 J |
| `*CONTACT_AUTOMATIC_SINGLE_SURFACE` (SSID=0) | 10.80 -> 10.80 J | 0.00 J |
| `*CONTACT_SURFACE_TO_SURFACE` (part sets, 3 cards) | 10.80 -> **7.95 J** | **17.5 J** |
| `*CONTACT_SURFACE_TO_SURFACE` (*SET_SEGMENT) | 10.80 -> **7.95 J** | **17.5 J** |

So the automatic family is inert in this installation; the non-automatic keyword
works.  Self-contact inside one part (single surface, or SSID=MSID) also does
not work - contact between **two different parts** does.

This does not change the matrix results: those used rigid walls (a different
algorithm) plus a self-contact that, as now explained, never acted.

**Beam networks still cannot densify**: walls split into two interleaved parts
with an explicit surface-to-surface contact give sliding 0.00 J and
sigma(0.90) = 1.75 MPa = 1.8 sigma_pl.  The reason is geometric - coplanar beams
intersect along a line, so the normal penetration depth is zero whatever the
keyword.  Densification needs surfaces that can overlap: shell strips or 3-D cells.

`fe/model.py` now has `split_parts` (default True) and emits
`*CONTACT_SURFACE_TO_SURFACE` between the two wall parts.

Next experiment: shell walls, ELFORM=16, two elements across, split parts.

## 2026-12-02 09:50 - session 10: shell-wall densification attempt

`ELFORM` is now configurable; shell mode uses the rigid-wall boundaries and the
two-part wall split.  Confined run: shells, ELFORM=16, 2 elements across,
11 162 elements, 70 % nominal strain, 2 088 s wall time.

| quantity | value |
|---|---|
| internal energy | 1 509 J (KE0 = 1 500 J) |
| hourglass | **0 J** (ELFORM=16 removed the hourglass problem) |
| sliding | 0 J |
| sigma at 30 / 50 / 70 % | 0.019 / 0.000 / 0.000 MPa |

The wall force is intermittent (stick-slip): the strips are expelled sideways and
the wall loses contact, so no usable densification branch appears even though the
energy is absorbed.  Conclusion recorded in `analysis/fe_findings.md` section 12:
C4 stays open and requires a 3-D cell model, not a parameter.

Also fixed this session: shell mode now uses the rigid walls (it was silently
falling back to the inert `*CONTACT_AUTOMATIC_*` plate contact).

## 2026-12-02 11:00 - session 11: paper closed out, TeX installed, 26-page PDF

**C4 accepted as open.**  The close-out tiering is in `analysis/findings.md`:

| ID | status |
|---|---|
| C1 | verified (SymPy + RK45 + mesoscale arrest) |
| C2 | verified (closed form + envelope event classification 9/9) |
| C3 | derived, not validated (BA); the mesoscale BA data are its benchmark |
| C4 | **open** - 2-D mesoscale model has no densification branch |
| C5 | constructed (1D) + supported by the measured ranking exchange |
| C6 | first-cut: event classification over 12 designs; peaks blocked by C4 |

**Manuscript revised** (`paper/main.tex`):
* title restored to include the mesoscale check;
* abstract rewritten around the measured ranking (12 designs, 37 runs,
  closure 0.22-1.81 %, hourglass 0, sigma ~ rho^2.00);
* new Section 5.7 with Table 1 (12 designs) and Figure 7 (ranking vs lambda);
* Section 5.5 corrected: the shock-stress inequality is now bounded as an
  upper-bound statement, because the mesoscale model ranks the orders the other
  way at FE14 (AB/BA = 3.74);
* Section 6.2 third statement rewritten around lambda;
* limitations, data availability and conclusions rewritten.

**LaTeX installed** (TeX Live 2026 scheme-basic + elsarticle, from the TUNA CTAN
mirror, at `C:\Users\DELL\texlive\2026`).  The manuscript compiles cleanly:
`paper/main.pdf`, 26 pages, no undefined references or citations, two overfull
boxes of 4.9 pt and 1.3 pt.

Two LaTeX pitfalls hit and fixed: control sequences cannot contain digits
(`\feSigma300` had to become `\feSigmaRef`), and the TeX installer cannot run
from the non-ASCII workspace path (run from `C:\Users\DELL\AppData\Local\texinst`).

`review/self_review.md` rewritten: verdict now "submittable after minor
revision", F1/F3 closed, F2 half-closed, I4 (the inequality) is the important
correction.

## 2026-12-02 12:10 - session 12: second-seed study, filter sensitivity, expanded introduction, 46 references

**Second design, three seeds** (FE04, lambda=0.5, mu=2, V0/V*_U=1):

| order | Fi (kN) | Ft (kN) |
|---|---|---|
| AB | 106 +- 3 | 132 +- 9 |
| BA | 94 +- 4 | 109 +- 7 |
| ratio | 1.13 | 1.21 |

The seed-1 ratios were 1.15 and 1.13; scatter 3-7 %.  Three extra runs in
`fe/runs/FE04` (seeds 2, 3), recorded in `data/processed/fe_seed2.csv`.

**Filter sensitivity** (zero-phase low-pass at 1, 2, 5 fe on the existing
`fe_summary.csv` peaks): the sign of at least one ratio reverses in 4 of 12
designs (FE02, FE05, FE06, FE11); in three of them the ratio stays within 17 %
of unity.  The exception is the exchange design FE02: impact ratio 0.39 raw but
1.33 at 1 fe, while its distal disadvantage survives (1.45 raw, 1.65 at 1 fe).
So the distal ranking is robust to filtering and the impact ranking is not; the
paper now says this explicitly.

**Manuscript**: introduction expanded by three paragraphs (tubes versus cellular
cores; the shock-construction literature; graded cores and sandwich impulse
work), two new paragraphs in Section 5.7, and `\emergencystretch` set to 3 em,
which removed both overfull boxes.  The PDF is 30 pages with 46 references, all
DOI-verified against Crossref.

**Crossref access**: direct HTTP to api.crossref.org and doi.org times out on this
machine, but the harness web-fetch tool reaches it.  All 22 new entries were
verified through
`api.crossref.org/works?query.bibliographic=<title>&rows=1&select=...` and the
returned titles were matched against the intended papers.

## 2026-12-02 16:40 - session 13: filter figure, self-review closed

* `paper/make_filter_figure.py` produces `figures/fig8_filter.pdf`: 12 designs
  x 4 filter levels, colour = log2(F_AB/F_BA), the ratio printed in each cell.
* Figure 8 added to the manuscript and cited in the filter paragraph of
  Section 5.7.
* `review/self_review.md`: M4 (filter sensitivity) moved from "open" to
  "reported", I3 (seed sensitivity) closed with the second three-seed design,
  header updated to 31 pages, and the "what must change" list now contains only
  optional strengthening (third design seeds, 3-D densification model).

Compiled: `paper/main.pdf`, 31 pages, 46 references, no overfull boxes, no
undefined references or citations.

Keyword-format facts learned the hard way (useful next time):
`*NODE` = I8 + 3脳E16; `*ELEMENT_SHELL` = I8 fields; `*SECTION_SHELL`,
`*PART`, set lists and `*DATABASE_*` = I10/E10; `*MAT_PLASTIC_KINEMATIC` has two
cards (BETA ends card 1, SRC/SRP/FS on card 2); `*MAT_RIGID` has three cards;
`*CONTROL_CONTACT` expects a second card (omit it); a data line must not start in
column 1 of the file.


## 2026-11-30 閳?Stage 0: repository and charter

Created `PROJECT.md`, the directory skeleton, `theory/`, `solver1d/`, `fe/`,
`data/raw/`, `data/processed/`, `figures/`, `paper/`, `analysis/`, `review/`.
Conventions fixed in `PROJECT.md`: compression positive, `x` = consumed length,
`V*^2 = eps_d sigma/rho`, `eta = (mu/2)(V0/V*)^2`, equal-mass closure, family
laws.  The previous review's H1閳ユ弻6 are recorded as required corrections.

## 2026-11-30 閳?Stage 1: theory and checks

Commands:

```
python theory/check_t1_t2.py
python theory/check_t4_t6.py
```

Results:

* T1 ODE solution, arrest depth, arrest time (`M V0/(A sigma)`), full-compaction
  threshold `eta >= 1+1/(2mu)` 閳?PASS.
* T2 lock-up velocity, wall threshold (closed form == root of `VH(V0)=0`),
  `r=1` reduction to the homogeneous limit 閳?PASS.
* T4 densification estimate limit `VH=0` and `sqrt(E_d)` scaling 閳?PASS.
* T5 `Vy = 5.48 m/s`, `2 Z V0/sigma = 3.65` at 10 m/s (not 7), `Pi_e` pair
  swaps under the layer exchange 閳?PASS.
* T6 equal-mass mapping, `omega1` at `r=1`, capacity ratio 450/150 = 1.299
  (not 1) 閳?PASS.

## 2026-11-30 閳?Stage 2: S1 and sweep

Commands:

```
python theory/validate_s1.py
python solver1d/sweep.py
python solver1d/make_figures.py
```

Validation (V1/V4/V6):

* 367 cases; max relative error `1.077e-9`; max absolute energy closure
  `7.87e-11`; no failures.
* The AB wall threshold predicts the wall event in 300/300 sweep runs (no false
  positives or negatives).

Sweep: 625 rows = 25 uniform + 300 AB + 300 BA-initial.  AB event split:
28 layer-1 arrest, 92 interface arrest, 180 wall.  Key statistics:
`Fi_shock/Fi_U` mean 0.486 (arrest) vs 1.221 (crossing);
`Ft_shock/Ft_U` mean 0.467 vs 1.69; BA initial / AB shock-phase peak min 1.014,
mean 1.77, 300/300 in favour of BA; threshold ratio 0.932閳?.022.

**S2 (Lagrangian continuum) attempted, not passed.**  The code
`solver1d/lagrangian.py` developed a collapsed element and a stiff time step in
the constant-velocity shock test; no S2 result is used.  V2/V3/V5 are not
passed.

## 2026-11-30 閳?Stage 3: FE

No solver available.  `fe/README.md` specifies the Voronoi geometry, material,
elements, contact, energy and filter conventions; `fe/validation_matrix.csv`
contains 14 cases (2 layer-1 arrest, 3 interface arrest, 9 wall; AB/BA/U 鑴?3
seeds) with S1 targets.  **No FE run, no FE result.**

## 2026-11-30 閳?Stage 4: findings

`analysis/findings.md` answers Q1閳ユ彌8 with the evidence tags `[V]`, `[1D]`,
`[OPEN]`.  Q1, Q5 (calibration), Q6, Q7 and the BA half of Q8 are open.  The
soft-front rule is guaranteed only in the arrest-limited regime; the impact-end
ranking is monotone, not exchanged.

## 2026-11-30 閳?Stage 5: manuscript

Commands:

```
python paper/make_macros.py
python paper/build_bib.py
python paper/check_bib.py
cd paper && pdflatex main && bibtex main && pdflatex main && pdflatex main
```

* `paper/main.pdf`, 22 pages, compiled without errors (one 4.9 pt overfull box).
* All numbers in the text come from `paper/macros.tex`, generated from
  `data/processed/sweep_1d.csv` and `validation_s1.csv`.
* 24 bibliographic entries, every DOI resolved by Crossref and every title
  matched (`logs/bib_check.csv`, 0 mismatches).
* The title was changed from the original "閳ヮ泧nd mesoscale validation" to
  "閳ヮ泬losed-form thresholds and an event-driven 1D solution" because no FE
  validation exists.  The original title should be restored only after Stage 3.

## 2026-11-30 閳?Stage 6: self-review

`review/self_review.md`.  Fatal: no FE, BA beyond `t=0+` not modelled, code
verification not model validation.  Important: stroke/finite-strain ambiguity,
modest threshold difference, uncalibrated `E_d`, missing filter study.  One
data-figure bug (Fig. 5 denominator) was found and fixed during the review.

## Gate status

| gate | status |
|------|--------|
| Stage 0 | PASS |
| Stage 1 | PASS |
| Stage 2 | **NOT PASSED** (V2/V3/V5; S2 failed, BA model energy closure 3閳?2 %) |
| Stage 3 | **BLOCKED** (no FE licence) |
| Stage 4 | PARTIAL (Q1/Q5/Q6/Q7 and BA Q8 open) |
| Stage 5 | DRAFT ONLY (22 pages; no FE validation) |
| Stage 6 | PASS as a review; zero fatal issues not achievable without Stage 2/3 |

## Artefact hashes (snapshot)

```
PROJECT.md                         B4FAE0F64E300425CDA1643C007D4391BE21B7B61B68469482D07C912A3264D9
theory/derivation.md               DB1050D90825C84D7CB72B67A2600C7F4B07D31D354F456B444E224F9405052E
solver1d/core.py                   93D9C8C3D471CBEC28BBF3ED6CDB624126198053FDFAE2A21A9C4BCC4A18C95B
solver1d/event.py                  F9FED11898E475B20E6F025DE5D3E25A4A3518F994D314C58D6354FA0B549B9D
solver1d/sweep.py                  D9BD6A317AA5192130E248BACF21FD5CD5540CB3AB484C6260EE0A728F7792D7
data/processed/sweep_1d.csv        BA5B215CEE27983795B939268BB6259C510D63293725FBBB3DA130A3AB9FEAC6
paper/main.tex                     8C69335207872E29A0DC0724987366F2B00B9DB8D83B45F0EB72E1BEAA8F9B0E
paper/main.pdf                     F8BFFC05AE85BEE1AC167ED8860DAD74C149BC95A4A9E527AF15F6677CDE38E7
```

## Next actions (in order)

1. Fix or replace S2 with a shock-capturing solver; pass V2/V3 and re-run the
   BA topology check (V5).
2. Run the FE matrix in `fe/validation_matrix.csv`; ingest
   `data/processed/fe_summary.csv`.
3. Calibrate `E_d` from the densification branch and replace the elastic
   estimate in `eq. (28)` with the calibrated form.
4. Restore the original title and add the FE figures/tables.
5. Re-run the self-review; the fatal items must be zero before submission.













