# Stage 3 — mesoscale FE plan

**Status 2026-12-01: solver available, pipeline built, contact blocked.**
LS-DYNA R13 is installed on this machine and runs (see `fe/FE_STATUS.md`).
The geometry generator and the deck writer (`fe/geom.py`, `fe/model.py`) produce
a complete honeycomb model that solves end to end, but the contact between the
impactor and the specimen does not develop force, so **no FE result is reported
and no FE number enters the manuscript**. The run plan, matrix and conventions
below remain valid; §4 of `FE_STATUS.md` lists the next steps.

## 1. Geometry

* Two-dimensional Voronoi honeycomb, regularity 0.6–0.8, generated from a
  Lloyd-relaxed seed set (Zheng et al. 2005 method); at least **3 random seeds**
  per case.  Regular hexagonal honeycomb as the control.
* Specimen width to cell-size ratio `D/d in {10, 20, 30}` for the validity map.
* Two layers stacked along the impact direction.  Layer thicknesses and target
  densities from the equal-mass closure
  `rho1*lambda + rho2*(1-lambda) = 300 kg/m^3`.
* Wall thickness is the density knob.  For a 2D Voronoi network,
  `rho/rho_s = t * (sum wall lengths) / area`; solve for `t` in each layer after
  the geometry is generated, then round to a manufacturable value and report
  the realised density.
* Interface: (i) ideal tie (shared nodes); (ii) 0.2 mm aluminium separator plate
  with tied contacts.  Both are modelled; the plate case is the sensitivity.

## 2. Elements and material

* B21/B31 beam or S4R shell elements, at least **5 elements per wall**; mesh
  convergence on the peak force with three meshes (target < 2 %).
* Aluminium wall material: `E = 70 GPa`, `nu = 0.33`, `sigma_y = 250 MPa`,
  bilinear hardening `E_t = 1 GPa`.  Run one rate-independent and one
  rate-dependent (Johnson–Cook) set; the rate-dependent set is a sensitivity,
  not the baseline.
* General self-contact, friction 0 and 0.2; report both.
* No mass scaling.  If mass scaling is unavoidable, record the resulting
  `c_e` and run an unscaled control.

## 3. Load and boundaries

* Impactor: rigid body of mass `M = mu * 0.30 kg`, initial velocity `V0`,
  contact with the top face.  **Do not replace it with a constant-velocity
  platen.**
* Distal end: rigid wall; extract the reaction force `Ft`.
* Impact face: extract the contact force `Fi`.
* Lateral boundaries: free and periodic; report the difference.

## 4. Step and outputs

* Abaqus/Explicit (or OpenRadioss explicit), stable time increment, double
  precision; total time 2–5 times the 1D arrest time.
* Field output: `U`, `V`, `S`, `PEEQ`, `ENER`; history output: `CF` at the
  impact face, `RF` at the wall, `ALLKE`, `ALLIE`, `ALLVD`, `ALLMW`, `ALLAE`,
  `ALLCW`.
* Energy closure: `(ALLKE+ALLIE+ALLVD+ALLMW+ALLAE+ALLCW-ALLKE0)/ALLKE0`;
  reject a run above 3 %; hourglass energy below 5 % of internal energy.
* Save the raw and filtered signals.  Filter cut-off at `1, 2, 5, 10 x fe`,
  `fe = ce/H`, zero-phase Butterworth (4th order); report the filter order and
  the cut-off with every peak.

## 5. Target matrix

`validation_matrix.csv` has 14 cases covering the three regimes predicted by
S1: layer-1 arrest, interface arrest, and wall arrival.  Each case is run for
AB, BA and the equal-mass uniform reference, with 3 seeds.  The columns
`predicted_*` are **S1 targets**, not FE results.

Minimum acceptance:

| item | requirement |
|------|-------------|
| mesh convergence | peak force difference < 2 % between the two finest meshes |
| seed sensitivity | mean ± one standard deviation over 3 seeds |
| energy closure | < 3 % |
| hourglass | < 5 % of internal energy |
| 1D vs FE | table of `Fi_max`, `Ft_max`, `xa` with relative errors, every case |
| failures | reported, not filtered out |

## 6. Post-processing

* Identify the front position from the local axial strain (`> eps_d/2`) and
  produce `x-t` diagrams.
* Compare `Fi_max`, `Ft_max`, `xa` with S1; separate the shock-phase peak from
  the densification peak using the same convention as
  `solver1d/sweep.py` (`Fi_max_shock`, `Ft_max_shock`).
* Do not rank the two orders on a filtered signal alone; report the unfiltered
  and filtered rankings side by side.
* Write every run to `data/raw/fe/<case>/<order>_<seed>/` and a tidy summary to
  `data/processed/fe_summary.csv`; record the solver version, licence, mesh,
  seed and wall-clock time in `logs/RUNLOG.md`.

## 7. Why this is not optional

The paper's C3 (BA double shock), C4 (densification peak), C5 (BA feasible
domain) and C6 (validity map) cannot be closed with the 1D model.  The current
manuscript deliberately marks them open.  Running this matrix is the condition
for restoring the original title and for a submission to *International Journal
of Impact Engineering*.
