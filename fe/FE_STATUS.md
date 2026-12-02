# Stage 3 鈥?LS-DYNA status (this machine, 2026-11-30/12-01)

## 1. Environment audit (done)

| item | value |
|---|---|
| LS-DYNA R13.0 | `C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe` (double, SMP) |
| LS-DYNA R11.0 | `D:\LSDYNA\program\ls-dyna_smp_d_R11_0_winx64_ifort131.exe` |
| licence | ANSYS licensing (`ANSYSLMD_LICENSE_FILE` set); a 1-element test and a 16k-node model both solve to normal termination |
| hardware | 16 logical CPUs, 64 GB RAM |
| LS-PrePost | 4.9 / 4.10 / 4.11 / 2025R1 and R13 (post-processing only) |
| LaTeX | **none** on this machine (no pdflatex/xelatex/miktex); `paper/main.pdf` was built on the old machine |
| Python | DSH runtime 3.12 + numpy 2.3.5 / scipy 1.16.3 / sympy 1.14.0 / matplotlib 3.10.7 in `C:\Users\DELL\AppData\Local\dsh-pylibs` (ASCII path required 鈥?the workspace path is non-ASCII) |

Solver invocation used everywhere:

```
"C:\LS-DYNA R13.00\LS-Dyna\Solvers\ls-dyna_smp_d_R13.0_365_x64.exe" i=main.k ncpu=8
```

## 2. What has been built and verified

`fe/geom.py`
: 2-D Voronoi honeycomb generator (jittered triangular seeds + Lloyd relaxation,
  mirror ghosts, clipping, wall network). A perfect triangular seed set reproduces
  the regular hexagonal control. Wall total length is measured, so the wall
  thickness that realises a target density is exact by construction.

`fe/model.py`
: keyword writer for the complete model 鈥?specimen layers (4-node shell strips),
  rigid impactor of mass `M = mu*ma`, rigid support, node/part/element sets,
  `*INITIAL_VELOCITY`, `*BOUNDARY_SPC_SET`, `*CONTACT_*`, ASCII databases
  (GLSTAT, MATSUM, RCFORC, SLEOUT, ELOUT), d3plot.

Representation: each wall is a strip of shells whose *in-plane width* is the wall
thickness `t` and whose *shell thickness* is the specimen depth `B = A/W`; the wall
material is scaled by `B/t` so that membrane stiffness `E* t^2 = E B t`, in-plane
bending `E* t^4/12 = E B t^3/12` and mass `rho* t^2 L = rho B t L` are all exact.
Contact thickness then equals the physical `t` instead of `B`.

Verified so far (evidence in `fe/runs/`):

* geometry + equal-mass calibration: realised density 299.99996 vs 300 kg/m3;
* deck parses, initial kinetic energy `1.125 kJ = 0.5*0.3*86.6^2` exactly;
* 50 000 cycles in 330 s on 8 cores (鈮?150 cycles/s);
* total energy drift over the whole run: **0** (KE constant to machine precision,
  which is also the symptom of the blocker below).

## 3a. 2026-12-01 session: contact solved, beam stiffness still wrong

### The contact blocker is understood and fixed

The impactor was a rigid **plate** (`*CONTACT_*`) pressing on the **top edges** of
vertical walls.  LS-DYNA's shell contact is face-to-face and does not detect
shell *edge* contact, so the plate passed through the specimen: KE constant,
IE zero, every `rcforc` entry zero.  That is why all five contact variants gave
nothing.

Replacing the plate by a **planar rigid wall** (`*RIGIDWALL_PLANAR_MOVING` above,
`*RIGIDWALL_PLANAR` below) fixes it, because rigid-wall contact is node-to-plane
and independent of shell/beam edge orientation.  Correct card layout:

```
*RIGIDWALL_PLANAR_MOVING
$#  nsid    nsidex     boxid    offset     birth     death     rwksf
         0         0         0       0.0       0.0       0.0       1.0
$#    xt        yt        zt        xh        yh        zh      fric      wvel
       0.0    y_top       0.0       0.0  y_top-1       0.0       0.2       0.0
$#  mass        v0
       M_imp      V0
```

Forces come from `rwforc`, whose columns are
`time, wall#, normal-force, x-force, y-force, z-force` 鈥?the **normal force** is
the first column, not one of the x/y/z components.  This is now parsed in
`fe/post.py`.

### Keyword bug found (affects every card)

A numeric value that fills all ten columns (e.g. `0.00023524`) is read by the
reader as a continuation of the previous number, so `0.00023524 0.00023524 ...`
becomes one number and the section/density is silently corrupted.  Every numeric
field must keep at least one blank column, i.e. at most 9 characters.  `fmt()`
in `fe/model.py` now enforces this.  The same class of bug was responsible for
several earlier input errors.

### Beam version: fast, no hourglass 鈥?but under-strength

`wall_mode="beam"`: walls as Hughes-Liu beams, square section `t x t`, wall
material scaled by `B/t` (same equivalent-thickness argument as the shell strip:
`E t^4/12 = E B t^3/12`, `E t^2 = E B t`, `rho t^2 = rho B t`).

| quantity | shell strip | beam |
|---|---|---|
| elements | 5 581鈥?1 162 | 5 581 |
| wall time per run | 350鈥? 830 s | **37 s** |
| hourglass energy | 60鈥?60 % IE | **0** |
| energy closure | 0.7鈥?.3 % | 0.3鈥?.0 % |
| quasi-static plateau | 鈥?| **~0 (wrong)** |
| dynamic `Fi` peak (mu=1) | 138 kN | 154 kN |

The beam model runs and conserves energy, but a quasi-static compression of the
uniform specimen gives a plateau force of tens of newtons instead of the tens of
kilonewtons expected for `rho = 300 kg/m3` (`A*sigma_pl ~ 15-30 kN`), and a
cantilever calibration gives exactly zero tip deflection under a 1 N tip load.

**Diagnosis (last test of the session).** Give the cantilever tip an initial
velocity in **y** and it moves in **z**: after 2 ms the tip has
`z-disp = -6.2 mm`, `z-vel = -145 m/s` while the y-displacement stays zero.  So
the beam's local section axes are swapped relative to the model plane: the
in-plane direction is being treated as the *thick* (stiff) axis and the
out-of-plane direction as the *thin* one.  With a square section the two
inertias are equal, so this does not change the bending stiffness, but it does
mean the orientation node / local frame is not what the deck assumes 鈥?and the
honeycomb strength comes out wrong.

Next steps, in order:

1. Remove the orientation ambiguity: use `*SECTION_BEAM` with `ELFORM=2` and
   explicit `A, ISS, ITT, J`, setting `ISS = ITT = B t^3/12` (isotropic bending,
   correct in-plane value) and `A = B t`.  The model is plane-strain constrained
   (`DOFZ, DOFRX, DOFRY` fixed), so the out-of-plane direction carries no load
   and an isotropic section is exact for this problem.
2. Verify with two cheap tests before any production run:
   * cantilever, 1 N tip load in y, must give `F L^3/(3EI)` within a few percent
     (correct the load application too 鈥?`external work` was 0 with
     `*LOAD_NODE`, so use a prescribed velocity or `*LOAD_NODE_SET`);
   * quasi-static compression of the uniform specimen must give
     `sigma_pl = O(1-3 MPa)` at `rho = 300 kg/m3`.
3. Then the 14-case matrix: at 37 s per run the full matrix
   (14 cases x 3 orders x 3 seeds = 126 runs) is about 80 min of wall time.

## 3b. 2026-12-01 (later): the calibration is closed

### The last defect: unconnected walls

In `wall_mode="beam"` the wall segments were still trimmed by `t/2` at both ends
(the shell-strip rule).  Trimmed beams do not share the Voronoi vertices, so the
"network" was a set of free-floating beams with no load path: the quasi-static
plateau came out as tens of newtons instead of kilonewtons.  Beams now keep the
full wall length (`a0 = pa`, `a1 = pb`) and share vertices through the node
deduplication, and the mass closure uses the untrimmed length
(`area = t * sum(L)`).  The specimen went from 22 N to 6鈥? kN of plateau force.

### Quasi-static calibration (`fe/quasistatic.py`)

Uniform specimen, `rho = 300 kg/m3`, 2 m/s wall, 45 % nominal strain:

| elements/wall | elements | wall time | sigma_pl (0.10鈥?.25) | closure | hourglass |
|---|---|---|---|---|---|
| 4 | 5 088 | 194 s | 0.732 MPa | 0.63 % | 0 |
| 6 | 7 154 | 365 s | 0.691 MPa | 0.65 % | 0 |
| 8 | 9 255 | 558 s | 0.674 MPa | 0.65 % | 0 |

Mesh sensitivity 8.3 % over all three levels, **2.5 % between the two finest**.

The 3-D closed-cell foam family law of `solver1d/core.py` gives 3.0 MPa at the
same density.  The 2-D Voronoi honeycomb is **4.4x weaker** at the same relative
density.  That is physical (fewer load-carrying walls per cell, free lateral
boundaries), and it means the 1-D model must be **fed the measured plateau
stress**, not the family law, when it is compared with the mesoscale model.

### Dynamic check at matched conditions (`fe/dynamic_check.py`)

`V0/V* = 1` with `V* = sqrt(sigma_pl eps_d / rho) = 41.9 m/s`, `mu = 1`
(`eta = 0.5`, so the front must arrest inside the specimen):

| mesh | Fi max | Ft max | KE0 -> KE_end | IE | closure | hourglass |
|---|---|---|---|---|---|---|
| 5/wall | 31.6 kN | 13.5 kN | 262.9 -> 8.3 J | 243 J | 0.38 % | 0 |
| 8/wall | 20.5 kN | 14.5 kN | 262.9 -> 7.7 J | 245 J | 0.30 % | 0 |

The striker is arrested inside the specimen in both meshes, as `eta = 0.5`
requires, and the absorbed energy equals the initial kinetic energy.  The distal
peak is `2 A sigma_pl = 13.5 kN`, i.e. the elastic precursor doubled at the rigid
support 鈥?the E-PP-L effect that the R-PP-L solver does not contain (it returns
`A sigma_pl = 6.7 kN`).

**Open issue:** the impact-end peak is mesh sensitive (35 % between 5 and
8 elements/wall) because it is a contact transient.  Before the matrix is run,
either a softer contact penalty must be used or the peak must be quoted at a
stated filter (the raw/filtered pair is already in `fe_summary.csv`).

### First bilayer result (FE01, `mu = 1`, `V0/V*_U = 1`)

| order | rho1 / rho2 | Fi max | Ft max | duration | KE0 -> KE_end | closure | hourglass |
|---|---|---|---|---|---|---|---|
| AB (soft first) | 96.8 / 387.1 | 44.7 kN | 41.2 kN | 11.8 ms | 1125 -> 13 J | 0.60 % | 0 |
| BA (hard first) | 387.1 / 96.8 | 222.1 kN | 59.5 kN | 2.3 ms | 1125 -> 14 J | 0.53 % | 0 |

Both orders absorb the impact; AB is lower at **both** ends at this operating
point (so no ranking exchange here), and BA stops the striker 5x faster at 5x
the impact force.  These are the first FE numbers that may be quoted, and they
are archived in `data/raw/fe/` with rows in `data/processed/fe_summary.csv`.

### Mesh convergence of the bilayer peaks (AB, 5 vs 8 elements/wall)

| peak | 5/wall | 8/wall | difference |
|---|---|---|---|
| Fi raw | 44.7 kN | 43.7 kN | **2.2 %** |
| Fi at 1 fe | 44.7 kN | 43.6 kN | 2.4 % |
| Ft raw | 41.2 kN | 33.2 kN | **19 %** |

The soft-front impact peak is a genuine plateau and is mesh-converged; the
distal peak is not.  The reason is visible in the filter table: for AB the peak
is identical at 1, 2 and 5 fe (a robust plateau), whereas for BA the peak is a
spike (222 kN raw, 57 kN at 1 fe, 221 kN at 5 fe) whose height depends on how
well the shock is resolved.  **Consequence for the matrix:** quote both raw and
filtered peaks, report the mesh pair, and do not rank the two orders on the
unfiltered BA spike alone.

## 3. Blocker (2026-11-30 session): contact does not develop force

The impactor passes through the specimen: kinetic energy stays exactly 1.125 kJ
for the whole 2.3 ms run, internal energy stays 0, sliding energy stays 0, and
every `rcforc` entry is zero. The global y velocity is exactly
`M V0 / (M + m_a + m_support)` = -34.4 m/s, i.e. free flight.

The contact surfaces themselves are built: the messag file reports
"slave surface of interface = 1 ... part ID of slave node = 1" and
"master surface of interface = 1 ... part ID of master node = 90" with finite
surface time steps (7.9e-8 and 1.1e-6 s), so the part sets are read correctly.

Attempts that all gave zero force:

| attempt | result |
|---|---|
| `*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE`, part sets, SOFT=1 | 0 |
| same, SOFT=2, DEPTH=3 | 0 |
| `*CONTACT_AUTOMATIC_SINGLE_SURFACE`, `SSID=0` (all parts) | 0 |
| `*CONTACT_AUTOMATIC_NODES_TO_SURFACE` (node set vs part set) | 0 |
| plate meshed 20x31 so master segments match the wall size | 0 |

Two keyword-level defects were found and fixed on the way (both produced hard
input errors before): `*MAT_PLASTIC_KINEMATIC` needs **two** cards
(`MID RO E PR SIGY ETAN BETA` then `SRC SRP FS`), `*MAT_RIGID` needs **three**
cards, `*NODE` needs `I8 + 3*E16`, and `*ELEMENT_SHELL` needs `I8` fields while
section/material cards use `I10`. A remaining diagnostic at the end of the
session:

```
*** Error 10786 (KEY+786)
    Non-numeric (character) ID detected in input at field 1 of line 24926
    Please use "plabel=yes" on the command line.
```

pointed at the *second card of the contact block* (`FS FD DC VC VDC PENCHK BT DT`),
which is the strongest hint that the contact card is being misread: LS-DYNA is
expecting an ID field where the FS card is. That is consistent with every
zero-force result above and is the first thing to fix.

## 4. Next steps (in order)

1. Get one contact to fire on a 2-part probe deck (generate the probe with
   `fe/model.py`, do **not** hand-write it: mixed 8/10-character keyword formats
   are the source of every input error seen so far). Suggested: copy a contact
   block verbatim out of `D:\LSDYNA\sample\contact_plates.k` (which uses
   `*CONTACT_SURFACE_TO_SURFACE` with `*SET_SEGMENT`) and reduce from there.
2. Once `Fi(t)` is non-zero and energy closes < 3 %, run one uniform case and
   compare with `solver1d` (V2/V6).
3. Then AB/BA and the 14-case matrix in `fe/validation_matrix.csv`; 3 seeds;
   mesh levels 5/8/10 elements per wall; friction 0 and 0.2.
4. Only then restore the "mesoscale validation" title.

## 5. Non-negotiable rules carried over

* No FE number is reported until it comes out of a `data/raw/fe/...` run with
  energy closure < 3 % and hourglass < 5 % IE.
* The 1-D results in `data/processed/sweep_1d.csv` stand as they are; they are
  code-verified, not model-validated.

