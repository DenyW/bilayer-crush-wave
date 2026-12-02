# Theory: finite-mass crush-wave arrest in bilayer cellular absorbers

Status: Stage 1 working document.  Every equation below is either checked in
`theory/check_t1_t2.py` / `check_t4_t6.py` or flagged as **not validated**.
Symbols follow `PROJECT.md`; compression is positive; `x` is the consumed
length and the physical stroke is `eps_d*x`.

---

## 0. Model class and assumptions

The absorber is a uniaxial stack of `n` layers (`n = 1, 2`).  Each layer is a
rigid-perfectly-plastic-locking (R-PP-L) medium with initial density
`rho_k`, plateau stress `sigma_k`, densification strain `eps_dk` and Young's
modulus `E_k`.  The striker is a rigid mass `M` at `V0`; the distal end is a
rigid wall.  The shock front is a discontinuity; the material behind it is
locked at `eps_dk` and moves with the local particle velocity.

The reduced kinematics used here is the standard R-PP-L **stroke
formulation**: the mass swept by the front is `rho_k A x`, the front speed is
`V/eps_dk`, and the plastic work is `A sigma_k eps_dk x`.  This is the
convention of the previous review (its Eq. 23) and of the closed forms quoted in
the project charter.  It is *not* the finite-strain kinematics `c = V/eps_d`
with a separate compacted-layer thickness; the difference is discussed in
§7.1.

Assumptions:

| ID | Assumption | Consequence if violated |
|----|------------|-------------------------|
| A1 | One-dimensional, uniaxial-strain crush; no lateral inertia | cell-size / D-d effects (C6) |
| A2 | Rigid-perfectly-plastic locking; rate-independent | strain-rate and micro-inertia corrections |
| A3 | Shock front massless; jump conditions apply | finite front thickness; mesoscale FE needed |
| A4 | Elastic precursor is clipped at yield before it can set the peak | elastic peak at low V0 (T5) |
| A5 | Ideal bond, no interface mass; no separation | interface plate / adhesive effects |
| A6 | Equal mass and equal envelope in every comparison | ranking may be a mass artefact |
| A7 | Layer properties follow one family law | arbitrary (lambda, r) sweeps are unphysical |
| A8 | Densification is a linear elastic spring of modulus `E_d` | plastic densification cap |

---

## 1. T1 — Homogeneous medium with a finite striker mass

### 1.1 Control volume and the unified force identity

Take the control volume to be the impactor plus all material behind the front.
The external forces are the distal reaction `Ft` and the force at the front.
With `x` the consumed length, the mass of the locked column is
`m_c = rho A x`, its momentum is `m_c V`, and the momentum of the control
volume is

```
p_cv = (M + rho A x) V .                                      (1.1)
```

The distal reaction is transmitted through the virgin material ahead of the
front, which carries the plateau stress `sigma`; hence

```
Ft = A sigma          (front not at the wall).                (1.2)
```

This is the correction of H1: `Ft` is **not** zero in the R-PP-L model.  The
momentum balance of the whole control volume is

```
d/dt[(M + rho A x) V] = -A sigma .                            (1.3)
```

The force at the impact face follows from the impactor alone,
`M dV/dt = -Fi`, so

```
Fi - Ft = d/dt[rho A x V] = d/dt p_absorber .                 (1.4)
```

Equation (1.4) is the unified identity requested by H1.  It is exact for the
present kinematics; the review's Eq. (1) is its steady, constant-velocity
limit, and its Eq. (10) (`Ft = 0`) is wrong.

### 1.2 The governing ODE

Expanding (1.3) with `dx/dt = V/eps_d`:

```
(M + rho A x) V dV/dx + (A rho/eps_d) V^2 + A sigma = 0 .     (1.5)
```

Let `y = 1 + rho A x/M` and `W = V^2`.  Then

```
(1/2) M y dW/dy + (M rho A/M) W + A sigma eps_d = 0 ,         (1.6)
```

whose solution with `W(0) = V0^2` is

```
V^2(x) = (V0^2 + V*^2)/(1 + rho A x/M)^2 - V*^2 ,
V*^2 = eps_d sigma/rho .                                      (1.7)
```

### 1.3 Arrest depth and time

`V = 0` gives

```
x_a/H = mu [ sqrt(1 + (V0/V*)^2) - 1] ,   mu = M/(rho A H) .  (1.8)
```

The arrest time follows from `dt = eps_d dx/V`:

```
t_a = M V0/(A sigma) .                                        (1.9)
```

The cancellation of `eps_d` is exact: the longer stroke of a low-density foam
is compensated by its lower front speed.

### 1.4 Full compaction

`x_a >= H` is equivalent to

```
eta >= 1 + 1/(2 mu) ,   eta = (1/2) M V0^2/(A H sigma eps_d)
                            = (mu/2)(V0/V*)^2 .               (1.10)
```

The naive energy criterion `eta >= 1` is optimistic by `1/(2 mu)` because the
locked mass grows with the front.

### 1.5 End forces

From `Fi = -M dV/dt` and (1.5):

```
Fi = A sigma (1 + V^2/V*^2)/(1 + rho A x/M) ,   Ft = A sigma . (1.11)
```

At `t = 0`,

```
Fi(0) = A sigma (1 + V0^2/V*^2) = A sigma (1 + 2 eta/mu) .    (1.12)
```

`Fi` decreases monotonically with `x`; `Ft` is constant until the front reaches
the wall.  The two ends are loaded at opposite ends of the event, which is the
kinematic origin of the sequence problem.

### 1.6 Energy partition

The momentum equation is not the energy equation.  For the R-PP-L kinematics
the exact budget is

```
E0 = E_plast + E_shock + E_kin ,
E_plast = A sigma eps_d x ,
E_shock = (1/2)(A rho/eps_d) int_0^x V^2 dx' ,
E_kin   = (1/2)(M + rho A x) V^2 .                            (1.13)
```

`E_shock` is the kinetic part of the shock dissipation; without it the
apparent closure error would be large at high `V0`.  The implementation
integrates `dE_shock/dt = (1/2) A rho V^3/eps_d` alongside (1.5).  Numerical
closure is better than `1e-10` in `solver1d/event.py` (see
`theory/validation.md`).

---

## 2. T2 — AB order: layer-by-layer closed form

Layer 1 (soft) is at the impact face and layer 2 (hard) is behind it.  Because
`sigma_1 < sigma_2`, the material ahead of the front is stronger and a single
front traverses the stack.

### 2.1 Stage 1 (front in layer 1)

Apply (1.7)–(1.9) with `rho_1, sigma_1, eps_d1` and `x in [0, h1]`.  The
lock-up velocity at `x = h1` is

```
V_L^2 = (V0^2 + V*1^2)/(1 + m1/M)^2 - V*1^2 ,   m1 = rho1 A h1 .  (2.1)
```

The soft layer is consumed when `V_L^2 >= 0`, i.e.

```
eta1 >= 1 + 1/(2 mu1) ,   eta1 = (1/2) M V0^2/(m1 V*1^2) ,
mu1 = M/m1 .                                                       (2.2)
```

In global variables, with `omega1 = W1/W_cap` and
`W1 = A h1 sigma1 eps_d1`,

```
eta >= omega1 (1 + 1/(2 mu1)) .                                    (2.3)
```

Below (2.3) the striker stops inside layer 1 and the order is irrelevant at
both ends.

### 2.2 Stage 2 (front in layer 2)

The entry mass is `M + m1`, the entry velocity is `V_L`, and the front position
`x_2` is measured from the interface:

```
V^2(x2) = (V_L^2 + V*2^2)/(1 + rho2 A x2/(M+m1))^2 - V*2^2 .      (2.4)
```

The wall-arrival condition at `x2 = h2`, `m2 = rho2 A h2`, is

```
V_L^2 >= V*2^2 [ (1 + m2/(M+m1))^2 - 1 ] .                          (2.5)
```

The wall-arrival velocity is the positive root of (2.4) at `h2`:

```
V_H^2 = (V_L^2 + V*2^2)/(1 + m2/(M+m1))^2 - V*2^2 .                (2.6)
```

### 2.3 Closed-form wall threshold

Let `f1 = rho1 h1/(rho_bar H)`, `f2 = rho2 h2/(rho_bar H)`, `f1 + f2 = 1`,
`q = V0^2/V*_U^2`, `v_k = V*_k^2/V*_U^2`.  Substituting (2.1) into (2.5) and
solving for `q`:

```
q_wall = (1 + f1/mu)^2 [ v1 + v2 ( (1 + f2/(mu+f1))^2 - 1 ) ] - v1 .  (2.7)
```

The bilayer wall threshold is `eta_wall = mu q_wall/2`.  The homogeneous
equivalent threshold is `1 + 1/(2 mu)`.  At `r = 1` (and therefore
`v1 = v2 = 1`), (2.7) reduces identically to `q = 2/mu + 1/mu^2`, i.e.
`eta = 1 + 1/(2 mu)`, as it must.

The difference between (2.7) and the homogeneous threshold is the central
result of C2: it is **not** obtained by replacing the bilayer by an equivalent
medium.

### 2.4 End forces in the AB order

Stage 1 (`0 <= x <= h1`):

```
Fi = A sigma1 (1 + V^2/V*1^2)/(1 + rho1 A x/M) ,
Ft = A sigma1 .                                                     (2.8)
```

Stage 2 (`0 <= x2 <= h2`):

```
Fi = A sigma2 (1 + V^2/V*2^2)/(1 + rho2 A x2/(M+m1)) ,
Ft = A sigma2 .                                                     (2.9)
```

At the interface the impact force jumps because the front enters the stronger
material while the accumulated mass `M+m1` is unchanged:

```
Fi(h1^-) = A sigma1 (1 + V_L^2/V*1^2) M/(M+m1) ,
Fi(h1^+) = A sigma2 (1 + V_L^2/V*2^2) M/(M+m1) .                    (2.10)
```

This jump is the "soft layer buys a delay, not a bound" mechanism: the soft
front lowers `Fi` while it crushes and raises it afterwards.  The distal force
steps from `A sigma1` to `A sigma2` at the same instant.

### 2.5 Equal-mass reduction

With `lambda = h1/H`, `r = rho1/rho2` and
`rho2 = rho_bar/(1 + lambda(r-1))`, `rho1 = r rho2`,

```
f1 = lambda r/(1 + lambda(r-1)) ,   f2 = (1-lambda)/(1 + lambda(r-1)) .  (2.11)
```

The threshold (2.7) is evaluated with these `f_k` and the family-law `v_k`.
For `r < 1` the order is AB; for `r > 1` the same physical stack with the
layers exchanged is BA, and the correct comparison maps
`(lambda, r) -> (1-lambda, 1/r)`.  Comparing `(lambda, r)` with
`(lambda, 1/r)` changes the layer thicknesses as well as the order and is not a
controlled sequence comparison (this is the correction of H4 at the level of
the design space).

---

## 3. T3 — BA order: three-region double-shock model

**Status: derived, implemented in `solver1d/ba.py`, but not validated.  It is
not used for quantitative claims in the paper.**  The topology of the BA order
is the one item that cannot be settled without mesoscale FE: the sign of the
interface velocity jump decides whether the second front runs toward the
support or back into the crushed hard layer.

### 3.1 Regions

* A: crushed layer 1, `0 < x < x1`, mass `m1 = rho1 A x1`, velocity `V1`.
* B: intact layer 1, `x1 < x < h1`, mass `mm = rho1 A (h1-x1)`, velocity `Vm`.
* C: crushed layer 2, `h1 < x < x2`, mass `m2 = rho2 A (x2-h1)`, velocity `Vm`
  (ideal bond at the interface).
* D: virgin layer 2, at rest, transmitting `sigma2` to the wall.

The second front starts at the interface at `t = 0+` because `sigma1 > sigma2`:
the virgin layer 1 ahead of front 1 transmits `sigma1` to the interface, which
the soft layer cannot support.

### 3.2 Kinematics and jump conditions

Mass conservation at front 1 gives

```
c1 = dx1/dt = [V1 - (1-eps_d1) Vm]/eps_d1 ,
c2 = dx2/dt = Vm/eps_d2 .                                          (3.1)
```

The jump at front 1 is

```
sigma_s1 - sigma1 = rho1 (V1 - Vm)^2/eps_d1 ;                      (3.2)
```

at front 2, with virgin material ahead,

```
sigma_s2 - sigma2 = rho2 Vm^2/eps_d2 .                             (3.3)
```

### 3.3 Momentum equations

Control volumes over A, B and C, with the interface stress `sigma_int`, give

```
d/dt[m1 V1] = Fi - A sigma1 + rho1 A (c1 - Vm) Vm ,                (3.4)
d/dt[mm Vm] = A sigma1 - A sigma_int - rho1 A (c1 - Vm) Vm ,       (3.5)
d/dt[m2 Vm] = A sigma_int - A sigma2 .                             (3.6)
```

Adding (3.4)–(3.6) and the impactor `M dV1/dt = -Fi` gives the global balance

```
d/dt[ M V1 + m1 V1 + (mm+m2) Vm ] = -A sigma2 .                    (3.7)
```

Eliminating `sigma_int` between (3.5) and (3.6):

```
(mm+m2) dVm/dt = A[(sigma1-sigma2) + rho1 Vm^2 - rho2 Vm^2/eps_d2] .  (3.8)
```

Equation (3.8) and the global balance (3.7) close the system for
`(x1, x2, V1, Vm)`.  The impact force is `Fi = -M dV1/dt`; the distal force is
`Ft = A sigma2` until front 2 reaches the wall.

### 3.4 Events and continuation

The events are: `x1 = h1` (front 1 reaches the interface), `x2 = h2` (front 2
reaches the wall), `V1 = 0` (striker arrest), and, in principle, `Vm = 0`
(middle section stops).  At `x1 = h1` the model has no intact hard material
left; the implementation merges regions A and C inelastically and continues the
soft front with the combined mass.  The merge loss is
`(1/2) m1 m2 (V1-Vm)^2/(m1+m2)`.

### 3.5 Why this is not a paper result

The model assumes `V1 >= Vm` (front 1 is a compression front).  In the
implemented runs at high `V0` the merge produced `Vm > V1`, which reverses the
velocity jump and invalidates the front-1 shock assumption.  The energy
closure of the BA model is 3–12 %, above the 3 % gate.  The model is therefore
retained as a *derivation and code scaffold*, not as evidence.  The correct
BA topology (forward versus backward second front) is an **open** question
until the mesoscale FE in Stage 3 resolves it.  The only BA statements used in
the paper are:

* the exact initial impact-face stress
  `A sigma1 (1 + V0^2/V*1^2)` (from the single-material shock relation);
* the exact distal force before the wall, `A sigma2`;
* the observation that the soft back layer is loaded at its own plateau from
  `t = 0+`, whereas in AB it is loaded only after the front crosses the
  interface.

No BA distal peak, wall velocity or ranking is claimed.

---

## 4. T4 — Densification and the distal peak

After the front reaches the wall, the locked column and the striker move at
`V_H` and are brought to rest by densification.  Treat the locked column as a
rod of densification modulus `E_d` and current length
`L_d = (1 - eps_eff) H`, with

```
eps_eff = (h1 eps_d1 + h2 eps_d2)/H .                              (4.1)
```

The wall is a rigid spring of stiffness `K = E_d A/L_d`; the mass is
`M + m_a`.  The peak elastic force is `V_H sqrt(K (M+m_a))`, so the distal
stress peak is

```
sigma_t,max = sigma_last (1 + V_H^2/V*_last^2)
              + V_H sqrt( E_d rho_bar (1 + 1/mu)/(1 - eps_eff) ) .  (4.2)
```

The first term is the incident shock stress at wall arrival; the second is the
densification reflection.  At `V_H = 0` the estimate collapses to the incident
shock stress.  Equation (4.2) is an **elastic upper estimate**: a real foam
yields on the densification branch, so the measured peak is expected to be
lower.  The estimate is reported with `E_d` explicit; it is not used to rank
the two orders until the FE calibration is available.

---

## 5. T5 — Elastic precursor and the phase metric

The elastic wave speed is `c_e = sqrt(E/rho)`, the impedance
`Z = sqrt(rho E)`, and the precursor stress `sigma_e = Z V`.  It is clipped at
yield when `V > Vy = sigma/Z`.  For the reference foam
(`rho = 300`, `E = 1 GPa`, `sigma = 3 MPa`):

```
Z = 5.48e5 Pa s/m ,   Vy = 5.48 m/s ,   c_e = 1826 m/s .            (5.1)
```

At `V0 = 10 m/s`, `Z V0/sigma = 1.83`; reflection at the rigid wall doubles it
to `3.65`, i.e. about **4 times** the plateau, not 7 (correction of H2).  The
uncapped value `2 Z V0` is not admissible above `Vy`; the transmitted precursor
is clipped at `2 A sigma_min`.

The previous review's `Pi_e` used only the AB round trip and therefore could
not compare the two orders (H5).  Define, for each layer `k`, the
sequence-independent round-trip group

```
Pi_e,k = (2 h_k/c_ek)/(H/V0) = 2 lambda_k V0/c_ek ,   lambda_k = h_k/H .  (5.2)
```

The pair `(Pi_e,1, Pi_e,2)` is reported for both orders; exchanging the layers
exchanges the pair.  The elastic mechanism can matter when either member is
`O(1)` or larger; it is secondary when both are small.  Because the precursor
is clipped above `Vy`, `Pi_e` is a *timing* metric, not an amplitude metric.

---

## 6. T6 — Equal-mass design space and the family laws

Let `s_k = rho_k/rho_bar`.  Equal mass gives

```
lambda s1 + (1-lambda) s2 = 1 ,   s1 = r s2 ,
s2 = 1/(1 + lambda(r-1)) ,   s1 = r/(1 + lambda(r-1)) .             (6.1)
```

The bending-dominated family is

```
E_k/E_U = s_k^2 ,   sigma_k/sigma_U = s_k^(3/2) ,
eps_dk = 1 - beta s_k ,   beta = alpha rho_bar/rho_s .              (6.2)
```

Hence

```
V*_k^2/V*_U^2 = s_k^(1/2) (1 - beta s_k)/(1 - beta) .              (6.3)
```

The capacity fraction of layer 1 is

```
omega1 = lambda s1^(3/2)(1-beta s1) /
         [ lambda s1^(3/2)(1-beta s1) + (1-lambda) s2^(3/2)(1-beta s2) ] .  (6.4)
```

The specific capacity of a layer is

```
sigma_k eps_dk/rho_k = (sigma_U/rho_bar) s_k^(1/2)(1 - beta s_k) ,  (6.5)
```

which is the correction of H3: it varies as `rho^(1/2)(1 - alpha rho/rho_s)`,
not weakly.  For the stretching-dominated control family
`E/E_U = sigma/sigma_U = s`, the exponent in (6.5) becomes `0` (capacity
independent of density apart from `1-beta s`), so the two families bracket the
architecture dependence.

---

## 7. What the theory decides and what it does not

### 7.1 Stroke versus finite-strain kinematics

The R-PP-L stroke formulation takes the swept mass as `rho A x` and the plastic
work as `A sigma eps_d x`.  A finite-strain compaction front with
`c = V/eps_d` and a compacted layer of thickness `x` would instead give a
swept mass `rho A x/eps_d` and the same plastic work.  The two models coincide
only in the limit `eps_d -> 1`.  The stroke form is the one used by the
previous review and by the closed forms in the project charter; it is retained
for continuity, but the difference is a systematic model error that the FE
comparison must quantify.  This is recorded as an **open** item (it is one
reason C6 is required).

### 7.2 Decidability table

| Result | Closed form | Needs numerical integration | Needs FE |
|--------|-------------|-----------------------------|----------|
| C1 arrest depth/time | yes (1.8), (1.9) | verification only | no |
| C1 end forces | yes (1.11) | history | no |
| C2 lock-up / wall thresholds | yes (2.1)–(2.7) | verification only | no |
| C2 AB force histories | piecewise closed form | sampling | no |
| C3 BA topology / distal peak | no | three-region ODE (unvalidated) | **yes** |
| C4 densification peak | elastic estimate (4.2) | S2/FE calibration | **yes** |
| C5 feasible domain | AB part yes; BA part open | sweep | **yes** |
| C6 1D validity map | no | no | **yes** |

### 7.3 Consequences for the paper

The paper can claim C1 and the AB half of C2 with closed-form + event-driven
evidence.  It can state C4 only as an elastic estimate.  It must write C3, the
BA half of C5, and C6 as open, with the FE programme specified.  Any sentence
that ranks the two orders at the distal end, or that quotes a BA wall velocity,
is outside the evidence and is forbidden by the project's iron rules.
