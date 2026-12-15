# Programme status: what the simulation corpus establishes (2026-12-12)

## The corpus

116 claims: **22 PROVEN, 27 FALSIFIED, 56 NUMERIC, 10 UNVERIFIED, 1
RETRACTED**. The proven items are exact algebra and kinematics (Koide
identities, Derrick scaling, the Madelung dictionary, acoustic horizons); the
falsified items are attempts to derive mass ratios or a unified dynamics.

## The two-tier picture

1. **Scale sector** (geometric/dynamical): Derrick `E2 ~ lambda`, `E4 ~ 1/lambda`,
   `V ~ lambda^3`; the confinement level spacing; the ordering time `tau_ord`.
2. **Ratio sector** (algebraic): the circulant `Q = 1/3 + 2r^2/3`; only the
   charged leptons sit at `r = 1/sqrt2` (`Q=2/3`).

## What the field simulations closed (the Z3 sector)

- The corrected generator and bins give a **Z3-symmetric** state **early**: vacua
  `1/3` to 0.6% (the old 8% excess was the generator's azimuth bias, ADR-318).
  The quench is **fully periodic** (no Dirichlet shell; `quench` and `periodic`
  modes produce byte-identical checkpoints, ADR-341/342). The three vacua are
  **exactly degenerate**: the 48-seed initial condition is unbiased (mean deltas
  `+0.00006/+0.00002/-0.00008`, all under 0.6 sigma) and the solver is exactly
  Z3-covariant (a +120 deg rotated continuation reproduces the rotation of the
  original to 1e-14, with bins mapping as `rot=(f2,f0,f1)`; ADR-342). So no
  vacuum can be preferred, and the late-time fractions redistribute as
  seed-specific fluctuations: seed 1 reads `0.3401/0.3334/0.3265` and seed 2
  `0.3417/0.3347/0.3236` at t=36, both with vacuum 0 up and vacuum 2 down, but
  two seeds agreeing in ordering has probability 1/6 under the permutation
  symmetry, so **"seed-independent direction" (ADR-341) is retracted** as a
  two-sample coincidence. Per seed the redistribution reaches `+-0.007` by t=36
  and `+-0.015` by t=72 (seed 1), and the texture phase does not rotate
  (`theta < 1.4e-4` rad), so it is domain conversion. Local sub-volumes are
  not reliable samples (32^3 spread `+-0.02`). Data provenance: the t<=30
  series is fully periodic, but the t=30..72 extension ran in the old `quench`
  mode that froze a seed-specific outer shell, so those points carry an
  unmeasured boundary influence and must be re-measured in a clean periodic
  continuation (ADR-342).
- The quench orders slowly and sub-exponentially: `Z3w` `0.366` (t=1.8) ->
  `0.9013` (t=24.0) -> `0.9287` (t=36.0) -> `0.9442` (t=48.0) ->
  **`0.9616` (t=72.0)**, still rising, and the slope keeps falling
  (`0.001147` at t=45-48 -> `0.000764` at 57-60 -> `0.000334`/unit at
  69-72). Every extrapolation tried so far fails: the t<=36 twoexp predicted
  `0.9404`/`0.9529` at t=48/72 and the linear late trend `0.9580`/`0.9717`;
  the measurements (`0.9442`/`0.9616`) reject both. Window fits keep raising
  the asymptote (`0.9508 -> 0.9561 -> 0.9632 -> 0.9658`) and the slow clock
  (`15.5 -> 17.0 -> 19.5 -> 20.5`), so **A is not converged** and the honest
  limit is > 0.9616. The wall keeps decaying (`0.6445 -> 0.5800` interior over
  t=3..72): the texture is frozen only relative to the phase clock.
- The smooth analytic seed reaches `Z3w=0.9956` at t=10.8 with its wall pinned
  at `0.032`.
- The quench texture is **frozen**: wall `0.63-0.65`, components 3-4 (one per
  vacuum), label correlation 2-3 cells versus 8-10 for the analytic domains;
  `xi=0.63` never grows.
- Seed- and N-independent (N=64/112 at matched early t; wall `0.648-0.654`).
- Energy: the random texture sits **60-73x** above the smooth state
  (E2-dominated), relaxing a factor 2 over t=20; no coarsening. The 60-73x is
  the endpoint ratio of a **continuous family** (DH-2, ADR-333): seeding the
  smooth state with `eps x` isotropic noise moves the wall from `0.032` up to
  the quench `0.65` with no finite critical eps, and any `eps >= 1e-4` seeds a
  zero-energy label haze (same `Z3w` trajectory to 5 digits, wall `0.20` at
  t=3) that anneals exponentially (`A=0.049`, `tau=11.1`; wall `0.24` at
  t=0.9 -> `0.088` at t=18, approaching the analytic `0.032`), so the smooth
  basin does attract, only slowly.
- No chiral twist (complex Z3 real, `|Im| <= 1.4e-3`).

## What the ratio-sector tests say

- **H2**: a single perturbation does not fit (best `eps=+0.0486`, RMS 0.109 vs
  the universal 0.1115); the mixing is sector-specific.
- **H4**: the ES-19 `lambda ~ N^-2.76` is a `tau` artifact; in `tau` the rate
  **rises** ~N^2.3; only `A=1.30-1.35` survives.
- **H1**: the Z3 phase is a relabelling (`Q` Z3-invariant to 1e-15); a linear
  SM-charge fit organizes the four shapes into the doublets `(nu,e)` and
  `(d,u)` but only as a 4-parameter parametrization; the `2/15`-`1/64`
  closeness is post-hoc. The doublet structure itself is **multiplicative**
  (splitting/center `0.0695` vs `0.0724`, 4.1% apart) and the centers are
  linear in `Y` at slope `0.353470` (0.023% below `1/(2 sqrt 2)`; the
  convention-free invariant is `alpha(Y_q-Y_l) = 0.235647` vs
  `1/(3 sqrt 2) = 0.235702`). The free fit is `kappa=0.071267`,
  `r0=0.803018`, in-sample RMS `0.00107`, leave-one-out RMS `0.0045`, so
  only the center law predicts: fixing `r0` and `kappa` from the lepton
  doublet gives the quark center to 0.02% and its splitting to 4.0%.
  `kappa/alpha = 0.2016` is 0.8% from 1/5 but **not derived**; the heaviness
  sign is `tau = sign(Y T3)`; and circulants share the Fourier basis, so the
  model predicts CKM = PMNS = identity, which is falsified (DH-3, ADR-335
  corrected by ADR-337).
- The confinement `Q` is `0.50-0.58`, never `2/3`; the multisector shape spread
  is `0.615-0.912`.

## Hypothesis register

DH-1 confirmed out of sample (ADR-331/332); DH-2 answered - no basin
boundary, the smooth state is marginal but attracting with an exponential
haze anneal (ADR-333/334); DH-3 qualified positive - the doublet splitting is
multiplicative, the center law predicts the quark center to 0.02%, kappa is
a free parameter, the heaviness sign follows sign(Y T3), and the model
predicts identity mixing, which is falsified (ADR-335, corrected by ADR-337);
DH-4 now computable - the texture-to-ratio coupling has a measured transfer
function (delta r = -0.497 per unit g_wall for the Z3w operator;
sign flips with the wall measure), so a two-texture shape measurement at
1e-3 reaches g_wall ~ 2-5e-3; no existing data bounds it (ADR-336/338). Every pre-registered hypothesis is now dispositioned.

## The honest conclusion

The corpus supports a **scale/ratio split**, not a single-field unification
(H5). The two sectors are separate: the texture is a hidden-sector scale
(60-73x), and the ratio sector is algebraic. A unified theory needs the
missing structure (spin, gauge charge, generations) or a coupling term the
current Lagrangian lacks. **Claim 15 remains UNVERIFIED.**

## What would change the verdict

1. A coupling term that maps the Z3 texture to the ratio sector - now
   computable: the spectator-root test gives its transfer function in 5 min
   (ADR-338), so the open question is only g_wall's value.
2. A non-Z3 discrete quantum number that predicts the four `r_s` from the SM
   charges (H1 strong form) - now needed only for `kappa`, since the tau sign
   follows `sign(Y T3)`.
3. A dynamics that moves `r` to `1/sqrt2` for the leptons only.
4. A non-circulant deformation that produces CKM/PMNS mixing, which the
   current model predicts to be zero.

## Data

`results/z3_quench_gauss.csv`, `results/z3_analytic_ext.csv`,
`results/texture_energy.csv`, `results/z3_n112_gauss.csv`,
`results/h1_z3_phase.csv`, `results/h1_charge_fit.csv`,
`results/h1_charge_fractions.csv`, `results/h2_perturbed_circulant.csv`,
`results/h4_tau_audit.csv`, `results/multisector_shape_fit.csv`,
`results/confinement_scan.csv`, `results/dh3_doublet_relation.csv`, `results/z3_basin_eps.csv`.
