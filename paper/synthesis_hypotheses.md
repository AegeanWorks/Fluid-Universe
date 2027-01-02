# Synthesis: what the simulation corpus says, and the hypotheses it supports

## The corpus in numbers

The scorecard holds 116 claims: **22 PROVEN, 27 FALSIFIED, 56 NUMERIC (a mix
of verified identities, negative results and analogies), 10 UNVERIFIED and 1
RETRACTED**. The proven items are mostly exact algebra and kinematics (Koide
identities, Derrick scaling, the Madelung dictionary, acoustic horizons); the
falsified items are mostly attempts to derive mass ratios or a unified dynamics.
The recent runs add:

- Z3 ordering: `tau_ord = 5.386e-3`, grid-independent across N=64..160 and two
  drivers; the `t/N^3` law is the volume element.
- Z3 order: density-weighted (`0.631` weighted vs `0.445` unweighted),
  finite-range (`xi = 1.26-1.30`, 0.13 L), and seeded (weighted seed
  `Z3=0`, unweighted seed bias `0.405/0.301/0.294`); `xi` is already 1.28 at
  `t=0` and does not grow.
- Confinement: Cornell `Q=0.501-0.509`; power-law `Q=0.501-0.577` (max at
  `p=4, lambda=100`); never `2/3`.
- Multisector: the required circulant shape `r=c/a` spans `0.615-0.912`; a
  universal fit gives RMS Q residual `0.1115`.

## Patterns that survive

1. **Scale/ratio split.** Geometry sets scales — Derrick `E2~lambda`,
   `E4~1/lambda`, `V~lambda^3`; the confinement level spacing; the ordering
   time `tau_ord`. The mass *ratios* are algebraic: the signed circulant gives
   `Q=1/3+2r^2/3`, and only the charged leptons sit at the special `r=1/sqrt2`
   (`Q=2/3`). No dynamics in the programme moves `r` to `1/sqrt2`.
2. **Sector non-universality.** The measured sectors require different shapes:
   leptons `0.707`, up `0.912`, down `0.789`, neutrinos `0.615`. A single
   geometry fails (RMS Q `0.1115`; max `0.1656`).
3. **The Z3 order is seeded classical amplification.** The weighted seed has
   `Z3=0` and symmetric weighted vacua, but an unweighted phase bias; the first
   checkpoint tracks that bias, and the correlation length is set at the seed.
   This is not a phase transition.
4. **The N-scaling laws are unit artifacts.** `tau = t*dx^3`; the ordering
   collapse and the fixed-time `N^-2.87` are the same conversion. The window law
   `t_bond ~ N^4.3` is a resolution statement (`tau_bond ~ N^1.3`).
5. **The WZW/topological SM route is closed.** The hosts cannot embed the SM
   gauge current algebra (central charge and weight-one counts), and the
   arithmetic witnesses fail the center-charge fusion condition.

## Patterns that do not survive

- The apparent equal spacing of the sector `Q` values at the pole —
  `nu 0.5857`, `e 0.6667`, `d 0.7481`, spacing `0.081` — is not scale-stable:
  `down - lepton` falls from `0.0814` at `M_Z` to `0.0719` at `10^12`, while
  `lepton - nu` stays `0.0810`. It is a pole-scale coincidence, not a
law. Data: `results/sector_q_gaps.csv`.
- The up quark lies `0.058` off the equal-spacing line; no assignment.
- The neutrino `Q_max=0.586` is at `m0=0`; the absolute neutrino scale is
  unknown, so the sector is only bounded.

## Hypotheses

**H1 (structural, strongest). Two-tier unification.** A geometric scale sector
plus a discrete/algebraic ratio sector. The scale is dynamical
(confinement/Derrick/`tau_ord`); the ratios are fixed by a discrete Z3/phase
structure. *Test:* predict the sector `r_s` from a discrete quantum number
(representation or charge). *Falsifier:* no discrete assignment maps the four
`r_s` to the SM quantum numbers.

*Result (Z3 phase).* The circulant `m_k=(1+2r cos(2 pi k/3 + phi))^2` gives
`Q` exactly invariant under `phi -> phi+2pi/3` (`|dQ| <= 1e-15` for
`r=0.5..1.2`), so the Z3 phase/charge is a generation relabelling and cannot
distinguish the sectors. A continuous `phi` reaches all four measured Qs at
`r=1` (range 0.36-1.0), but that needs a sector-specific continuous angle, not
a discrete Z3 quantum number. The naive Z3-phase assignment is excluded; the
sector differences need a non-Z3 discrete structure (spin/charge/generation),
which the unit-vector/Z3 model lacks. This supports H5. Data:
`results/h1_z3_phase.csv`.

*Result (SM charges).* A linear assignment `r=a+bY+cQ` fits the four required
shapes with `a=0.8030`, `b=0.1340`, `c=0.0156` (RMS 0.0537). The residual is
structured, not noise: `+0.0537` for the charged lepton and the up quark,
`-0.0537` for the neutrino and the down quark, i.e. the four sectors separate
into the two SM doublets `(nu,e)` and `(d,u)` with the heavier member (`e`,`u`)
at larger `r`. Adding a doublet-splitting term fits exactly, but that is four
parameters for four sectors: the SM quantum numbers organize the shapes without
predicting them. H1 remains a parametrization, not a derivation. Data:
`results/h1_charge_fit.csv`.

*Numerical note.* The free 4-parameter fit is exact by construction. Its
coefficients are numerically close to `b=2/15` (0.5% off) and `c=1/64` (0.16%
off); fixing those leaves `a=0.8028`, `delta=0.0537` and reproduces the four
shapes to RMS 0.00044. This is a post-hoc coincidence, not a derivation: the
fractions were read off the free fit, and the four-sector fit has no predictive
freedom left. Data: `results/h1_charge_fractions.csv`.

**H2 (cheap fit). Mixing as the perturbation.** The sector deviations from
`r=1/sqrt2` are the CKM/PMNS mixing: fit a perturbed circulant
`M_s = M_circ + eps_s V_mix` and test whether one `eps`/angle set explains the
Q deficits. The minimal PMNS branches are excluded, so the perturbation must be
non-minimal.

*Result.* The required shapes are `r = 0.707104/0.911786/0.788732/0.615259`
(leptons/up/down/nu); the deviations from `1/sqrt2` are
`-0.000002/+0.204679/+0.081625/-0.091848`. A single perturbation fits with
`eps = +0.0486` and residuals `-0.049/+0.156/+0.033/-0.140` (RMS 0.109), no
better than the universal-r fit (0.1115). A single `eps`/angle set is excluded:
the lepton sits at the circulant point while the others deviate with both signs;
the mixing must be sector-specific. Data: `results/h2_perturbed_circulant.csv`.

**H3 (short sim). Quench spontaneity.** Start from a random unit field with no
phase bias; if a vacuum is selected and `xi` grows, the ordering is a real
transition; if the vacuum is random and `xi` stays frozen, the seeded picture
holds. *Run:* N=64, 6 chunks, measure vacuum fractions and `xi`.
**H3 result (fixed boundary).** A white-noise interior with the `[0,0,1]`
vacuum boundary coarsens to that boundary vacuum. At N=64, six chunks, seed 1:
`Z3w` goes `0.6485 -> 0.9663`, the dominant vacuum `0.663 -> 0.983`, the wall
fraction `0.424 -> 0.016`, and `xi` `0.66 -> 0.89` cells (`0.10 -> 0.14 L`).
The weighted and unweighted orders are equal (`0.966` vs `0.964`), unlike the
analytic seed. Seed 2 reproduces the trajectory to ~0.04%. The two seeds are
identical because the boundary explicitly selects vacuum 0, so this run tests
coarsening to a boundary vacuum, not spontaneity; the periodic-boundary control
is the next test. Data: `results/z3_quench.csv`.

**H3 result (periodic, corrected generator).** The first periodic quench used
an LCG whose consecutive triplets are 3D-correlated: the `t=0` field had
`Z3w=0.429` and vacua `0.504/0.083/0.412`, so its rapid ordering was
initial-bias amplification. With a splitmix64 white-noise field (`Z3w=0.002`,
vacua ~1/3), three seeds are identical to ~1% and order slowly: at `t=1.8`
`Z3w=0.367`, vacua `0.42/0.16/0.42`, wall `0.59`, `xi=0.63` cells. Six chunks
do not reach the ordered state; the vacuum assignment must use equal phase bins
(the `round` convention gives the wrap-around bin to vacuum 0). The Z3 selection
is not spontaneous in this window; a longer run is needed to see whether one
vacuum wins or a two-vacuum state persists. Data:
`results/z3_quench_splitmix.csv`.

**Vacuum-binning correction (2026-12-12).** The vacuum fractions reported above
and in the H3/seed sections used `3phi` for the index; the correct index uses
`phi`. With the correct bins, the weighted vacua are `0.333/0.333/0.333` for the
analytic seed and run, and `0.34/0.33/0.32` for the splitmix quench; there is
**no vacuum selection** — the Z3 order is symmetric phase coherence. The
"seeded amplification" and "two-vacuum pattern" readings are retracted. The Z3
magnitudes, `xi` and wall fractions stand. Data:
`results/z3_vacuum_correction.csv`.

**The Z3 sector, closed (2026-12-12).** With the corrected generator and bins,
the sector is Z3-symmetric and reproducible. The periodic quench (`Z3w 0.366 ->
0.887` over t=1.8..20.1) sits in a frozen lattice-scale three-color texture: the
label wall stays `0.63-0.65`, the 26-connected components stay 3-4 (one per
vacuum), the label correlation length is ~2-3 cells (integral 0.04-0.20) versus
8-10 for the analytic seed's large domains, and `xi=0.63` cells does not grow.
The smooth analytic seed reaches `Z3w=0.996` at t=10.8 with its wall pinned at
0.032. The vacuum fractions stay 1/3 to ~0.6% (the earlier 8% excess was the
generator's azimuth bias, ADR-318). Seed 2 and N=112 reproduce the texture. In
energy density the random texture sits 60-73x above the smooth state
(E2-dominated) and relaxes only a factor 2 over t=20 (ADR-323).

**Verdict.** The Z3 sector is a closed, state-selected texture sector: the
initial condition chooses a smooth deep basin or a frozen high-energy
lattice-scale texture, and the dynamics only sharpens the phase. Its energy gap
(60-73x) has no relation to the sector Q values (0.58-0.89) or the circulant
shapes (0.615-0.912): the texture is a hidden-sector scale, not the
particle-mass generator. This supports H5 and sharpens H1: the ratio sector is
algebraic and the texture sector is separate; a unified model needs a coupling
term the current Lagrangian does not have.

**H4 (zero-compute). Unit-artifact audit.** Re-express the remaining scaling
claims (ES-19 `lambda`, the window law) in `tau`; any law that survives is a
candidate, any that does not is a coordinate artifact.

*Result.* In `tau = t*(10/N)^3` the ES-19 t-rate `lambda` becomes
`lambda_tau = lambda*(N/10)^3`: `226.7` (N=48), `404.1` (64), `947.9` (96),
`1892.3` (112), `2238.4` (128) - it **rises** ~N^2.3 instead of falling as
`N^-2.76`. The `lambda ~ N^-2.76` law is a coordinate artifact and is withdrawn;
the N-independent amplitude `A = 1.30-1.35` survives. The window-defined rate is
likewise a t-coordinate quantity. Data: `results/h4_tau_audit.csv`.

**H5 (negative). No single-field unification.** The corpus supports the split,
not a single field; the missing structure is spin, gauge charge and generations,
which the unit-vector/Z3 model lacks.

## Priority

1. **H1** — model-building: a coupling term between the texture sector and the
   ratio sector, and a discrete quantum-number assignment for the four `r_s`.
   This is the only remaining route to a unified model; H2 and H4 are closed.
2. **N=112 fixed-generator confirmation** — cheap, completes the record.
3. **H3 long-time** — the quench asymptote (~0.9) is estimated from the
   increment decay; a t=30 run is a confirmation, not a new question.

## From the corrected data to new hypotheses

The corrected Z3 sector and the ratio-sector audits give four hypotheses that
the current data support but do not prove.

**DH-1 (two-time-scale ordering).** The quench's `Z3w(t)` has a fast rise and a
long tail (`0.366` at t=1.8, `0.887` at t=20, `0.908` at t=26.1), while the
smooth seed reaches `0.996` at t=10.8; a single exponential is rejected
(ADR-326). Hypothesis: `Z3w = 1 - a exp(-t/tau_f) - b exp(-t/tau_s)`, with
`tau_s` set by the frozen texture's wall fraction and the smooth seed having a
much shorter `tau_s`. *Test:* fit the two-mode form and check whether `tau_s`
scales with the wall.
**Outcome (ADR-331/332/339/340, superseded by ADR-343).** Local fit confirmed;
the extrapolation history is void because the data it used were contaminated.
The original series is periodic only to `t=26.1`: a clean re-run reproduces it
exactly through chunk 87 and then diverges, because the historical chain was
resumed at chunk 88 in a mode that froze a seed-specific boundary shell
(`results/z3_periodic_repro.csv`). On the clean series
(`results/z3_quench_periodic.csv`) the picture is simpler:
`Z3w` reaches `0.91871` (t=30), `0.95094` (48), `0.96338` (60), `0.97125` (72),
and **the asymptote converges**. Late-window single-exponential fits give
`A = 0.9820 / 0.9856 / 0.9843` for windows `t>=18 / 30 / 48` with
`tau = 24.3 / 27.3 / 25.7` (RMS 6e-4 to 4e-5), stable to `+-0.002`, so
**`A = 0.985 +- 0.002` with `tau = 26 +- 2`**. The full-window two-exponential
fit gives `A=0.9813`, `tau_f=3.20`, `tau_s=24.0` at RMS `7e-4`: the two-scale
structure survives with a **slow clock of 24, not 15.5**, and an asymptote of
**0.981, not 0.951**. The earlier "A is not converged and the tail is slower
than exponential" reading is retracted as a shell artifact; the shell suppressed
ordering by ~0.01 in `Z3w` and inflated the late energy by ~20% (7643 vs 9157 at
t=72). The wall still decays (`0.6445 -> 0.5908` over t=3..72), so the texture
is frozen only relative to the phase clock, and the Hopf charge grows in the
bulk (`-0.26` at t=48 to `+18.1` at t=72). The early Z3 symmetry is a symmetry
of the model, not a transient: the 48-seed initial condition is unbiased (mean
deltas under 0.6 sigma) and the solver is exactly Z3-covariant (a +120 deg
rotated continuation reproduces the rotation of the original to `1e-14`, bins
mapping as `rot=(f2,f0,f1)`), so **no vacuum can be preferred** (ADR-342). The
late-time fractions therefore redistribute as seed-specific fluctuations
(clean seed-1 deltas `+0.0127/+0.0035/-0.0162` at t=72), with no phase rotation
(`theta < 1.4e-4` rad). **Pre-registered forward test (ADR-343) passed (ADR-344).** The five points
measured between t=78 and t=99.9 land at 0.97426/0.97658/0.97852/0.98022/
**0.98111** against predictions 0.9741/0.9763/0.9782/0.9796/0.9804, signed
residuals +0.0002 to +0.0007, all inside the pre-registered `+-0.002`. Refitting
over the extended series gives `A = 0.986 +- 0.002` and `tau = 28 +- 3` with
a residual upward drift of `A` (0.9848 -> 0.9878) that is 5x smaller than the
contaminated-series inflation. The late Hopf twist peaks at `+33.13` (t=90)
and reverses to `+30.07` (t=99.9), so it saturates rather than diverging.
**Second pre-registered test at t=120 (ADR-347): met at the edge.** The four
points 0.98226/0.98326/0.98405/**0.98479** (t=105/110.1/114.9/120) sit
+0.0009 to +0.0017 above the prediction, inside the `+-0.002` window but all
positive. The refit on t<=120 pushes the late-window `A` up again
(0.9860/0.9873/0.9880/0.9894 for t>=18/30/48/72), so `A = 0.986` is
withdrawn: the asymptote is still creeping, `A > 0.989`, and stretched
(`A=0.992`, `beta=0.42`) or algebraic (`A=0.998`, `p=1.41`) tails point at a
limit in `0.99-0.995`. The Hopf twist keeps falling (`+27.85` at 105,
`+23.10` at 120).
**Tail-form test at t=150 (ADR-348): the single exponential is rejected.**
Measured `Z3w` 0.98612/0.98670/0.98727/0.98773/**0.988127**
(t=129.9/135/140.1/145.2/150). Against the eight pre-registered predictions
the lower single-exponential windows miss by +0.0014 to +0.0028 (exp
t>=18/30/48 predict 0.9853/0.9862/0.9867), exp(t>=72) is still low by
+0.0007, and the stretched(t>=48) 0.9878 (+0.0003) and algebraic(t>=48)
0.9884 (-0.0003) land on the point. Refitting on t<=150: single-exp `A` moved
up again in every window (0.9874/0.9885/0.9894/0.9907/0.9909 for
t>=18/30/48/72/100); stretched gives `A=0.991-0.994` (`beta` 0.4-0.7); the
**algebraic form gives `A=0.9972/0.9961/0.9972` for t>=48/72/100
(`p=1.445/1.545/1.400`), the most stable asymptote**. Best description:
`Z3w = 0.997 - 12.5/t^1.445`, limit in `0.993-1.0`. Wall `0.5774`, vacua
`0.3555/0.3335/0.3110`, energy `3808.4`, Hopf twist `11.07` at t=150.

**Second swarm audit (ADR-349).** Six free agents re-analysed the t<=120 series,
and the t=150 point confirmed or falsified their predictions. **Confirmed:**
the stretched/two-exponential tail is preferred over a single exponential (agent
prediction `Z3w(150)=0.9878`, measured `0.988127`); the energy tail is
exponential with `E_inf~3300`, `tau~39.5` (refit RMS 33.8); the texture is a
fine sponge with no conventional coarsening (`xi~4.5` cells at t=36, `~6.3` at
t=72; wall falls only 6-10%) and N=64 is not self-averaging (+-0.015-0.02
fraction uncertainty at t=120). **Falsified by t=150:** a Hopf-twist plateau at
`H~22` — `H(150)=11.07` and a plateau fit collapses to `H_inf=0` (the twist
decays to zero, `tau~68`). **Corrected:** the wall decays at ~2e-4/unit (not
3e-3 as a pre-registration line said), and `1-Z3w = c*wall` is not a law
(`c` drifts 18x). The vacuum drift is a ~1.3 sigma single-seed fluctuation; the
cheapest test is a fresh clean seed to t=36.
**Seed-3 test (ADR-350).** Seed 3, run clean and periodic to t=36, repeats
seed 1's ordering (`wvac = 0.3444/0.3283/0.3273` vs `0.3409/0.3331/0.3260`;
both vac0 high, vac2 low; `Z3w(36) = 0.93255` vs `0.93221`), landing on the
pre-registered 1/6 coincidence branch. The likely cause is the initial
condition's tiny anisotropy: seeds 1, 2 and 3 all start with `d0 > 0, d1 < 0`
(seed 1 `+4.2e-4`, seed 3 `+2.1e-3`) and the final sign follows the initial
sign by a 5-18x amplification (the 48-seed table itself is balanced, 26/48).
**Seed-4** has the opposite initial sign (`d0 = -1.5e-3, d1 = +8.8e-4`); the
pre-registered prediction is that it comes out vac0 LOW. If it comes out vac0
high instead, the initial-sign reading is wrong.
**Seed-4 result (ADR-351).** Seed 4 came out vac0 LOW: `wvac = 0.3278/0.3408/0.3313`
(`d = -0.0055/+0.0075/-0.0020`), the reverse of seeds 1 and 3, so the
initial-sign memory is confirmed and the additive common-drift model is
falsified. The amplification is nonlinear: `d0(36)/d0(0)` = 18.1 (seed 1),
5.3 (seed 3), 3.6 (seed 4); the d0-only extrapolation over-shot 5x. The d1
sign tracks too; d2's does not (2 of 3 flipped). `Z3w(36) = 0.93213` matches
seed 1 (0.93221) and seed 3 (0.93255) - the ordering curve stays universal.

**Third swarm audit (ADR-352).** Twenty free agents confirmed the
stretched/algebraic tail (A = 0.995 +- 0.003; Z3w(180) ~ 0.990, Z3w(200) ~
0.9907-0.9909 vs exp 0.9889), the exponential energy decay (`E_inf~3300`,
`tau~39.5`) and a 1-D slow manifold in (E, wall, Z3w). New: the wall has
nearly reached its 0.578 plateau (stretched A=0.5779, tau=49.9, beta=1.36);
the Hopf decay is accelerating and may extinguish near t~163 (stretched
`40 exp(-(t/144)^3.41)`, H(180)=5+-5); four separate clocks exist (tau_E~38,
tau_Z~46-81, tau_H~68, wall slow) with `E-3300 ~ (1-Z3w)^2.07`; the analytic
seed is exponential (tau~1.5) so the quench tail is not it slowed by the
wall. Ratio sector: independent recompute matches ADR-337; the cross-term is
required (dAIC ~ +16) but the multiplicative constraint is not proven; the
arithmetic-tensor "Bose vs Fermi" moves give no CKM ansatz. DH-4: conditional
`g_wall < ~2.1e-3` (wall variant) from the DH-3 residual only; no empirical
bound yet.

**t=165/180 extension (ADR-356).** The pre-registered Hopf extinction test failed in
an unexpected direction: `H(165) = +4.252`, `H(180) = -2.069`. The twist passes smoothly
through zero at `t = 174.85` and continues negative with a near-linear slope `-0.433`
per unit t from `t ~ 156` (RMS 0.065), falsifying all four `t>=90` decay fits (at
`t=180`: exponential predicted 9.4, stretched 3.8, logistic 4.9, finite-time 0).
The numpy spectral port reproduces the driver to 9 decimals at chunks 550/583/600.
The tail prediction was hit: `Z3w(180) = 0.990038` sits in the pre-registered
stretched/algebraic envelope `0.9899-0.9902` (refit algebraic `A=0.9959`,
`p=1.5595` predicts `0.990042`), while the exponential `0.9889` is rejected and the
ODE `p=1.66` variant (`0.9916`) is high. Wall `0.5762`, `E=3291.3` (below the 3300
estimate), weighted vacua `0.3586/0.3313/0.3101`. Data:
`results/z3_quench_periodic.csv`, `results/z3_hopf_ext.csv`.

**Swarm5 on the reset free pools (ADR-357).** The Hopf fall from t~156 is linear
(slope -0.433/unit, RMS 0.065; rise +0.906/unit in t=48..90), a drift through zero
rather than a damped oscillation (H(210): linear -15.2, plateau class -9.3..-9.8,
oscillation >-5); the sign flip is a low-k coherent unwinding (m=4 +11.08 -> +2.09,
m<=6 -15.06; high-k quasi-steady), and `(Z3w, H)` is a 2-D overdamped slow manifold
(eigenvalues -0.0331/-0.0051). The tail refit with t=180 keeps algebraic as AIC/BIC
winner on t>=72 (`A=0.99594`, `p=1.5595`, predicts 0.990042) with `Z3w(200)=
0.9908-0.9911`, `Z3w(300)=0.9927-0.9933`; stretched and algebraic separate after
t~260. Energy crossed below the 3300 estimate (exp-plateau A=3006; 1/E gamma
falling 1.54e-6 -> 1.38e-6; `E ~ (1-Z3w)^0.77` with `E_inf -> 0`), and the wall
fell below 0.5779 (late plateau ~0.5752, `wall(210) ~ 0.5754`). The vacuum drift is
linear (`d0 = 0.0044 + 1.18e-4 t`), refuting the tanh saturation map; the wall drop
150->180 is discrete label flips at amplitude-suppressed polar sites (5.27% of
sites, mean rho 0.185, 0.76% of rho^2 weight), not domain motion. nz is a slow
spectator mode decoupled from H. Ratio sector: no positive-definite non-circulant
CKM spurion; DH-4 g=0 identical by construction; DH-3 is conditional on Q_nu (the
model determines `r_nu = 0.6117 +- 0.002`, `Q_nu*=0.5828`, and degrades 32x in
inverted ordering). Data: `results/z3_quench_periodic.csv`, `results/z3_hopf_ext.csv`.

**t=210 extension (ADR-358).** `H(210) = -19.5897` (numpy port exact at chunks 650 and 700).
The negative branch accelerates: dH/dt per 3-unit bin goes -0.38 (180-183) -> -0.75
(204-207); quadratic in (t-195) has RMS 0.10 on 180..210, and on t>=150 quadratic RMS
0.470 / cubic 0.150 / linear 0.887. The pre-registered coarse region H<-12 is hit but
the linear prediction -15.2 is missed by 4.4 (28-sigma of the 0.154 holdout RMSE); the
fixed-period cosine (period 339) fits worse (RMS 2.16) and puts the steepest slope at the
zero crossing, contradicted by the data (slope smallest there). Quadratic prediction:
H(240) -40.9, H(300) -99.8; cosine: trough ~-31 at t~260. `Z3w(210) = 0.991424` and
`d0(210) = 0.02917` hit; `wall(210) = 0.5760` (+0.0004, decline stalled, plateau
~0.5758-0.5760); `E(210) = 2932.2` favours the 1/E law (2849 vs exp-plateau 3197) with
gamma 1.54e-6 -> 1.38e-6 -> 1.23e-6. Data: `results/z3_hopf_ext210.csv`,
`results/z3_quench_periodic.csv`.

**Swarm6 on the t=180 data (ADR-359).** H is seed-specific: H(36)=+0.41, -2.03,
+7.73 for seeds 1, 3, 4 though Z3w agrees to 4.2e-4, with only non-monotonicity and
zero-crossings generic. The Z3 defect is the psi=3phi clock vortex: 18086 +/- pairs
at t=36 falling to 1984 at t=180 (density/(1-Z3w) 0.51-0.68, cores at rho~0.39,
97% paired within <=2 by t=180). Site defect u=1-cos3phi is nearly uncorrelated
(nn r=0.007). Potential mu=20 gives tau0=1/sqrt(2mu)=41.45, matching E tau=43.1
and wall tau~50. The m=4 shell peaks +15.8 near t~115-120, then reverses by 20
mode sign-flips and negative-side deepening (positive side holds, amplitudes grow).
Local helicity cancels +-800 to net 10 and its sign flip is a bulk planar-pattern
rebalancing (polar mean stays positive, planar mean flips). The analytic seed has
H=+1.0 (smooth Hopfion) vs the quench's -5.6 at t=0.3 (high-k, mean|B|^2 ~ 7000
vs 0.32). After t=180 the acceleration is driven by the fundamental mode m=1:
S1 = -2.43 -> -14.33 from t=180 to 210. Structured rotation spurions for CKM are
parametrizations only (2-param Vub +21..+135%, 3 angles exact).
`results/z3_quench_periodic.csv` (to chunk 700), `results/z3_hopf_ext210.csv`.

**Swarm7, t=240 and t=270 (ADR-360).** The Hopf twist is a bounded excursion, not
a runaway or a one-sided relaxation: peak +33.13 at t=90, zero at 174.85, slope
maximum -0.7473 at 204-207, minimum -29.02897 at t=245.4 (chunk 818), then a
rebound to -24.79395 at t=270 with accelerating slope (+0.336/unit at 267-270).
Pre-registered extrapolations that assumed a continued fall missed the rebound by
+4..+13 (Riccati -29.6, stretched+offset -30.1, linear -34.1); the best H(240)
forecast was a Riccati fit on t>=180 (-28.5, error +0.26). Shell sums: S1
saturates at -22.8 (does not reverse), S2 rises +1.44 (210) -> +14.22 (270) and
carries the rebound; m=1 is a 1/k^2-weighted alignment mode (B^2 in the shell grows
only +8% from 175 to 240; the 6 axis modes flip sign) and N=128 at L=10 cannot
test it (k_min = 2pi/L; a box test needs L=20). Small numpy lattice quenches
(N=16/24) show no run-up. H is not slaved to E, Z3w or wall (best dH/dt fit R^2
0.57; the affine 2-D closure gives -37.1 at t=270). The wall rose back to 0.5779
at t=270 (minimum 0.57595 at 210-222); clock-vortex pairs stalled at ~1470
(222-240) then fell to 1348; Z3w(270)=0.99283, E(270)=2489.2 and d0(270)=0.03517
hit their predictions; gamma keeps falling (0.985e-6). Data:
`results/z3_hopf_ext240.csv`, `results/z3_hopf_ext270.csv`,
`results/z3_quench_periodic.csv`.

**Swarm8 and t=300 (ADR-361).** H(300) = -14.6246. The rebound from the floor -29.0290
(t=245.4) decelerates: slope +0.384..+0.395 over 270-288, then +0.347, +0.283, +0.223,
+0.193 (297-300). The pre-registered linear 267-270 extrapolation (-14.66, err -0.04)
and member 08's weighted forecast (-14.503 +- 3.027) hit; quadratic acceleration
(-6.92), undamped cosine T=334 (-20.18) and the Hopf normal form (-24.5) missed.
Shells: S2 = +22.98 now exceeds |S1| = 21.33; S1 has recovered slightly from -22.77
(270); S4 and S6 recover; S30+ turns -0.36. m=1 axis phases are nearly static
(0.01-0.02 rad over 60 units) and amplitudes grow only +6%, so the swing is not a
rotating m=1 phase. The update is explicit Euler gradient descent (E monotone
28426 -> 2318.6), so no limit cycle is possible; the twist is a transient nonlocal
(1/k^2) alignment functional, and the linearized phase-mode frequency (~41.6) is
~300x faster than the observed 0.0188. Microstructure at 300: Z3w 0.993414, wall
0.57811, <cos3phi> 0.9475, <rho> 0.5367, |nz|>0.8 0.5578, xi_1e 12.94, psi clock-vortex
pairs 1033 (annihilation restarted: 1348 -> 1033, density/(1-Z3w) 0.399). E(300)
= 2318.6 hits the 1/E law (pred 2318.9); gamma plateaus ~0.985e-6. Data:
`results/z3_hopf_ext300.csv`, `results/z3_quench_periodic.csv`.

**Swarm9 and t=330 (ADR-362).** H(330) = -6.6334. The slope dip at 294-300 was
transient: the rebound re-accelerated (slope +0.22 at 300-309 to +0.30..+0.32 at
324-330) and no crest has occurred. The pre-registered "slope holding positive"
region [-12,-7] was hit at its edge; the linear 288-300 extrapolation (-6.80, err
-0.17) was the best pre-registered number and member 02's shell extrapolation
(-6.3, err +0.33) the best member; the slope-fade crest class [-17,-13] is
falsified. Shells at 330: S2 = +29.36 (largest, still growing; alignment-driven,
|B|^2 +7% while S2 +61% in 270-300) and S6 = -0.10 (recovered from -5.37 at 210)
drive the rise; S1 plateaus ~-21.5; S4/S5 recover; S30+ = -0.70. The next zero
crossing is projected at t ~ 348-356 (linear 355.7, quadratic 347.7, cubic 349.5,
undamped cosine t>=48 344.3; the damped cosine t>=150 would instead crest before
360 but has rms 0.76 vs 0.02-0.15). Microstructure: Z3w 0.993930, wall 0.57763
(down 0.0005), <cos3phi> 0.9493, <rho> 0.5326, |nz|>0.8 0.5629, xi_1e 12.96, psi
clock-vortex pairs 1069 (up from 1033; ratio 0.448). E(330) = 2169.6 hits the 1/E
law (2168.5); gamma plateau ~0.987e-6; the Z3w tail refits are low by 2-3e-4
(A=0.99582 stretched / 0.99621 algebraic through 330). Data:
`results/z3_hopf_ext330.csv`, `results/z3_quench_periodic.csv`.

**t=360, seed 5 and swarm10 (ADR-363).** H(360) = -1.9140: the zero crossing is
delayed past 360. Slopes per 3-unit bin: +0.2652 (330-333), +0.2385, +0.2192, +0.1733,
+0.1454, +0.1257, +0.1025, +0.0843, +0.0682 (354-357), then +0.1485 (357-360). The
slope is modulated (dips at 297-300 ~+0.19 and 354-357 ~+0.07, each recovered after);
the pre-registered delayed-crossing region [-5,+1] was hit and the crossing class
[+1,+6] missed; quadratic t>=270 (-2.61, err -0.70) was the best forecast. Shells
at 360: S2 = +34.56 (largest, still rising), S6 = +0.90 (positive), low1-6 = +0.60
(positive), S4 = -12.57 (deepened). E(360)=2045.4 (+7.3 vs 1/E), Z3w 0.994314
(+2.3e-4 above tail refits), wall 0.5772 (easing), d0(360)=0.04137 - the drift
deceleration is significant (quadratic curvature -7.62e-8 +- 0.86e-8, t-stat -8.89,
AIC winner; exp-approach/rational closest at 0.0415-0.0416; d0(420)=0.0475,
d0(500)=0.0529). Seed 5 (fresh run to t=36): d(36) = (+0.01407,-0.02193,+0.00787)
at the upper edge of the saturating band (tanh +0.0117, d0-only 0.0083-0.0085,
superlinear 0.029); d0 and d1 signs follow the initial bias, d2 flips (as in seeds
1 and 4); the ratio d0(36)/d0(0)=8.71 fits positive-d0 saturation order
18.2 (0.42e-3), 8.7 (1.62e-3), 5.3 (2.10e-3). H(36)=+1.092111278 (numpy port
matches), with an early trajectory unlike seed 1 (starts +3.64, dips -2.53, peaks
+7.99 at t~24.3, ends +1.09) while Z3w(18/27/36)=0.87667/0.91059/0.93195 matches
seed 1 to 3e-5/3e-5/2.6e-4 and wall/E agree to ~1%: H is seed-specific, the
Z3w/wall/E backbone is seed-universal. Swarm10 (04): clock-vortex turnover 300->330
is 97.7% (48/2066 persistent; 2090 appeared, 2018 disappeared), birth 69.7/30t,
death 67.3/30t; all vortices sit on label boundaries in polar/low-rho regions,
but Nv/(1-Z3w) drops 188.8k -> 156.8k (300) -> 176.1k (330): vortex kinetics is a
correlated symptom, not the H driver. Data: `results/z3_hopf_ext360.csv`,
`results/z3_quench_periodic.csv`, `results/z3_seed5_quench.csv`,
`results/z3_seed5_hopf.csv`.

**t=390, seed-3 extension and swarm11 (ADR-364).** The Hopf twist crossed zero at
t=367.53 (chunk 1225/1226) and reached H(390)=+8.0826; after the crossing the slope
accelerated (+0.218 at 360-363 -> +0.433 at 372-375) then eased to +0.32..+0.35.
The pre-registered crossing class [+1,+6] was exceeded (the >+6 region hit); the
long-window linear fits t>=300/312/318 were closest (crossing 362-365, H(390)
+4.8..+6.4); short-window and polynomial fits under-predicted. The 58-unit slope
modulation had no third dip: the 354-357 dip was the last before the crossing.
Shells 360->390: S2 +34.56 -> +37.13 -> +40.02 (rate 0.173 -> 0.182, NOT
saturating), S3 +9.41 -> +11.12, S5 +1.51, S1 recovery +0.84, S6 +0.81, S4
-12.57 -> -13.31 (deepening). Seed-3 extension (chunks 121-220): H(36)=-2.03 ->
zero at 39.60 -> H(42)=2.67, H(48)=9.17, H(54)=13.65, H(60)=18.18, H(66)=+24.573
(slopes up to +1.21 at 42-45); seed 1 at t=66 was +9.29, so the large positive
swing is generic, about 12-14 t earlier and steeper in seed 3. Z3w(48/54/60/66)
matches seed 1 to 2.5e-4/-6e-5/-1.2e-4/-1e-5, E +0.2%, wall -0.0035. Aux at 390:
Z3w 0.994670 (+2.8e-4 above single-form tail refits; 05's two-exponential
predicted 0.9946, hit; its two-population model gives Z3w(450)=0.9952,
Z3w(600)=0.9962), E 1937.12 (+11.5 vs 1/E; gamma 9.88/9.32/9.09e-7 over 30-unit
windows), wall 0.57830 (rose +0.0011; 06's flip-rate extrapolation 0.5760 missed),
d0 0.04277 (local slope 5.29e-5, deceleration continues). Swarm11 (05/06/08
solid; 01/02/04 thin; 03 failed; 07 cancelled): tail exponent p~0.81 stable,
finite-size cutoff not supported, vortex-density driver rejected, two-population
(fast tau 24-46 + slow algebraic p 0.73-0.81) supported; polar drift saturating
(f_inf 0.5908, r_inf 0.4998); MC crossing 377.8 [375.4-380.8] and H(390)=+1.60
missed (t<=360 ceiling). Data: `results/z3_hopf_ext390.csv`,
`results/z3_seed3_hopf_ext.csv`, `results/z3_seed3_quench.csv`,
`results/z3_quench_periodic.csv`.

**t=420, seed-3 peak and swarm12 (ADR-365).** H(420) = +18.4830, still rising with a
steady slope ~+0.34-0.38 through 390-420 (no crest in the window). The pre-registered
[+10,+20] steady-rise region was hit; the linear forecasts t>=360/375/381 (+18.66/
+17.90/+18.10) and poly2 t>=360 (+19.14) hit; poly2 t>=300 (+14.67), the damped
cosines (+1.34/-1.15), the seed-1-lobe analogy (~+33 at 424.5) and the shape-copy
forecast (+30.38) missed: the second positive lobe is slower and lower than the first
so far. Shells 390->420 (chunks 1300/1350/1400): S1 -21.106 -> -19.787 -> -18.288
(+2.82, recovery of the negative carrier now strong); S2 +40.024 -> +42.764 -> +44.622
(+4.60, rate slowing 0.19->0.15); S3 +13.933 (+2.81); S4 -15.267 (-1.96, deepening);
S5 -6.294 (+1.96); S6 +1.546; S30+ -1.585. Member 02: dH/dt modulation is not from
dS2/dt (steady ~0.15-0.21, corr 0.18); the 354-357 dip was S1/S4, the 372-375
acceleration came from S1/S3/S5/S6 turning positive; its two-shell closure under-predicted
S1's recovery (S1(420) ~-21.2 vs -18.29) and H(420) (+10.3..+10.9). Seed-3 peak run
(chunks 221-300): H(90) = +45.769311098, still rising (slope +0.178 at 87-90), slope max
+1.470 at 72-75, crest ~+45.8 at ~91. Seed 3 is 1.38x seed 1's +33.13 at 90; it reaches
levels 5/10/20/30 at 43.9/49.1/61.9/70.5 vs seed 1 at 62.0/66.5/73.4/83.0 (11-18 t
earlier), with the same max rising slope (~1.49 vs ~1.52) - the twist amplitude is
seed-specific while the rise rate is shared. Seed-3 shells at 90: S1 +5.879, S2 +21.389,
S3 -3.278, S4 +15.497, S5 +3.423, S6 +6.397, S30+ -4.251; the +12.6 amplitude gap vs
seed 1 sits in S2 (+21.4 vs +5.3), S6 (+6.4 vs +1.1) and S30+ (-4.25 vs +7.04); S1, S3,
S4, S5 are common. Seed-1 early scan: first zero-up 33.44 is a wiggle; the sustained
upward crossing is 48.85 (dip -1.05 at 43.5). Aux 420: Z3w 0.994940 (single-form tail
refits low by 2.5-2.7e-4; local exponent keeps falling 0.806/0.801/0.783/0.758 for
>=150/250/300/350), E 1846.39 (+2.4..+11.0 vs 1/E; gamma 9.32/9.08/8.46e-7), wall
0.57840 (flat; 390-420 net flips -67 bonds), d0 0.04407 (slope 4.42e-5). Microstructure
1300/1400: |nz|>0.8 0.5708->0.5740, rho 0.5255->0.5226, cos3phi 0.9531->0.9554, psi
pairs 838->782 (ratio 0.393), xi 12.99->14.91. Data: `results/z3_hopf_ext420.csv`,
`results/z3_seed3_hopf_peak.csv`, `results/z3_seed3_quench.csv`,
`results/z3_quench_periodic.csv`.

**t=450, seed-3 crest and swarm13 (ADR-366).** H(450) = +27.803. The slope peaked at +0.363
(429-432) and faded to +0.226 (447-450): the second positive lobe is cresting. Linear
extrapolation of the slope fade gives zero slope at t~481 and a crest H~+31.3; a quadratic on
420-450 gives t~515, H~+36.3. The pre-registered [+20,+30] steady-rise region was hit; the
linear forecasts (+28.8..+29.1) were 1.0-1.3 high; member 02's shell-based +31 was high by 3.2.
Shells 420->450 (1400/1450/1500): S1 -18.288/-17.314/-16.381 (rate 0.094->0.064); S2
+44.622/+46.055/+47.216 (rate 0.153->0.086, S2 nearly stopped); S3 +13.933/+15.764/+17.299
(rate 0.094->0.112, now the largest contributor); S4 -15.267/-15.567/-16.109; S5
-6.294/-5.717/-5.416; S6 +1.546/+1.912/+2.381; S30+ -1.585/-1.860/-1.923. Seed-3 crest
extension (chunks 301-340): H = +46.0964 at chunk 322 (t=96.6), 1.39x seed 1's +33.13; the
rise flattened into a 6-unit plateau (45.80 at 90.3 -> 46.10 at 96.6) then decayed slowly
(-0.036 at 96-99, -0.160 at 99-102), H(102)=45.4445. The pre-registered height band [45.5,46.5]
hit; the time band [90.5,94] missed (+4.8 late); seed-1's post-peak drop was 3.6% in 6 units
vs seed 3's 1.4% in 5.4. Seed-3 shells at the crest (322): S1 +3.620, S2 +22.874, S3 -3.334,
S4 +17.898, S5 +3.283, S6 +5.920, S30+ -5.389; at 102: S4 +20.067 (still rising), S2
+23.142, S1 +1.887. Seed 1 at its peak shows the same pattern (chunks 300/320/340: S4
+13.940/+14.531/+15.034 rising; S2 +5.291/+3.270/+1.106 fading). Backbone universal through
the seed-3 crest: Z3w 0.98038 vs 0.98022 (96), E 5676.7 vs 5718.1, wall 0.5836 vs 0.5852.
Aux 450: Z3w 0.995210 hit member 04's two-population consensus exactly (0.99518-0.99521;
single-form refits low by ~3e-4); E 1769.411 vs member 04's linear-gamma 1767.4 (+2.0);
gamma 7.86e-7 (from 8.46e-7, -14%/30); wall 0.57860 (slowly rising); d0 0.04497 (slope
3.91e-5). Member 04: two-population wins AIC at cuts 48/72, two-exponential at 100/150, is
the only form with ~zero leave-out-420 residual (3e-6..2e-5), no exponential cutoff, local p
oscillates 0.73-0.87. Member 03: logistic A1=33.89 tau=5.47, A3=45.96 tau=6.06; second-lobe
crest predicted below the first (+28..30). Data: `results/z3_hopf_ext450.csv`,
`results/z3_seed3_hopf_crest.csv`, `results/z3_seed3_quench.csv`,
`results/z3_quench_periodic.csv`.

**t=480, seed-3 decay and swarm14 (ADR-367).** The second positive lobe of seed 1 crests
at H = +29.192264 at chunk 1563 (t=468.9) and falls to H(480) = +28.477657 (-0.084/unit and
steepening; local quadratic on the peak t=468.90 H=29.19215, rms 2.7e-4). The lobe is 0.881x
the first (+33.128 at 90); the intervening trough was -29.029 at 245.4 (0.876x the first
lobe, 1.006x the second peak), so the swing loses 12% from peak 1 to the trough and almost
nothing from the trough to peak 2. Pre-registered scoring: H(480)<+30 ("crest before 480")
hit; the four forecasts (quadratic 435-450 +31.6/crest 482.7, slope linear-fade +32.4/crest
490, quadratic 420-450 +33.9/crest 515, linear 444-450 +35.3) were all high by 3.1-6.8; the
crest came 14-46 units early and 2.4-7.1 low. The slope fade accelerates (+0.22 at 449 to
zero at 468.9), so wide-window extrapolation overshoots. Shell carriage 1500/1550/1600:
S1 -16.381/-16.802/-18.327; S2 +47.216/+48.952/+51.077; S3 +17.299/+18.033/+18.455; S4
-16.109/-17.364/-18.879; S5 -5.416/-5.171/-5.087; S6 +2.381/+2.706/+2.977; S30+
-1.923/-2.239/-3.046. Rates (420-450 | 450-465 | 465-480): S1 +0.064 | -0.028 | -0.102;
S2 +0.087 | +0.116 | +0.142 (re-accelerates); S3 +0.112 | +0.049 | +0.028 (collapses);
S4 -0.028 | -0.084 | -0.101; S5 +0.029 | +0.016 | +0.006; S6 +0.028 | +0.022 | +0.018;
S30+ -0.011 | -0.021 | -0.054. S2 did not stall: the crest is S1 reversing into deepening
plus S4/S30+ deepening overcoming S2's larger growth (450->480: S2 +3.86, S3 +1.16, S6
+0.60, S5 +0.33 vs S4 -2.77, S1 -1.95, S30+ -1.12). Seed-3 post-crest decay (chunks
341-380): H(102.3)=45.3686 falls (bins -0.2716, -0.1921, -0.0111) to a local minimum
+43.9052 at chunk 367 (t=110.1; quadratic vertex 110.03/43.900, rms 0.006), then rebounds
(+0.1425/unit) to H(114)=+44.328946; drop from the crest 46.0964 is 2.191 (4.75%) over 13.5
units. Band [43,46] hit; seed-1 amplitude-scaled shape (+38.0) missed by +6.3. Seed-3 shells
340/360/380: S1 +1.887/+0.341/-0.495; S2 +23.142/+22.894/+23.191; S3 -3.102/-2.828/-3.161;
S4 +20.067/+22.024/+23.366 (keeps rising through the dip); S5 +2.730/+1.932/+0.834; S6
+5.798/+6.064/+6.830; S30+ -6.487/-7.652/-8.205. Backbone at matched t: seed 3 at 114 vs
seed 1 at 114.9: Z3w 0.98403 vs 0.98405, E 4808.98 vs 4814.00, wall 0.5834 vs 0.5811; the
twist oscillates about the universal backbone. Aux 480: Z3w 0.995419 (pre-reg 0.99535-0.99545
hit; increment +0.000210 vs +0.000270); E 1700.649 (pre-reg 1710-1730 miss; linear-gamma
~1700 hit); gamma 7.62e-7 (from 7.86e-7); wall 0.5782 (pre-reg 0.5788-0.5792 miss;
non-monotone, peaked 0.5787 at 456-459); d0 0.04557 (pre-reg 0.0458-0.0460 miss; slope
2.0e-5 from 3.9e-5). Member 04: two-exp vs power-law unresolved; local p oscillates
0.73-0.87; E(480) 1701 (1694-1704) hit; Z3w 0.99544 high by 2e-5; d0 0.0463 high. Member 02:
shells verified, closure H(480) 34.3-36.2 high; decisive S2(1600) test failed in premise.
Data: `results/z3_hopf_ext480.csv`, `results/z3_seed3_hopf_decay.csv`,
`results/z3_seed3_quench.csv`, `results/z3_quench_periodic.csv`.

**Unification routes wave (ADR-368).** Route 1: the DH-4 spectator response is linear in
the mean local texture contrast from g=0.001 to 0.005, across t=3..480 and both seeds:
delta r = g [1.39 delta<Z3w> + 1.44 delta<wall> + 0.0163 delta<grad2>] (K z3w smooth 1.374,
clean_t3 0.858, clean_t480 1.396, s3_t3 0.857; wall 0.0250/0.9086/0.8120/0.9095; grad2
0.0000/0.00541/0.00508/0.00542); K ~ 1/mu2 within 5-6% (mu2*K 0.805/0.850/0.858); u leaves
the linear slope flat (-0.7% at u=10) while the softening grows (quadratic fraction 12% ->
23%). At finite g the op1 response is concave (17-27% quadratic at g=0.05) and op2 is
superlinear (clean_t3 K(0.01)=0.0233 vs linear 0.00541; K(0.05)=0.187); the pre-registered
<10% linearity band was missed. The z3w slope difference flips sign where the quench Z3w
crosses the smooth reference (~0.977): -0.4965 (t=3), -0.0587 (36), -0.0024 (90), +0.0130
(180), +0.0178 (300), +0.0202 (450), +0.0206 (480), regression 1.341 d<Z3w> (corr 1.0000);
wall dK01 +0.8748 -> +0.7801 (regression 1.428 d<wall>, corr 0.9978, within -11.4%);
seed 3 replicates. ADR-338's quoted coefficients (-0.497/+0.875/+0.023 per unit g) are the
operator coefficients times the t=3 contrasts. Moving r by the observed spread 0.2965 needs
g ~ 0.30-0.38 (wall, nonlinear); if the bare lepton shape is 1/sqrt2 and the texture is its
only perturbation, the 3.9e-6 precision bounds g <= 5.0e-6 (wall contrast 0.546). Route 2:
the exact doublet-law audit gives free rms 0.00107034 with kappa = 0.0712672 and alpha
pinned at 1/(2 sqrt 2) (profile flat, rms 0.001070597 at alpha=1/(2 sqrt 2), +0.024%); the
hypothesis kappa=alpha/5=0.070711 raises rms to 0.00115082 (+7.5%; residuals +0.000763,
-0.000888, -0.001295, +0.001499) and is disfavoured; with alpha fixed, kappa=0.071267190
(+0.79% over alpha/5); the additive form is 7.3x worse; the residual is the 4.1% splitting
non-universality (kappa_L 0.069455, kappa_Q 0.072363) and the free fit misses lepton r by
1.1e-3 (Q_lep 0.6666645 vs 2/3). kappa/alpha = 0.20162 (0.81% from 1/5 = 1/(2d-1)). Route 3:
with x=sqrt(m), Q = S2/S1^2 = 1/(3 cos^2 theta), so Q=2/3 is the 45-degree cone (theta:
lepton 44.9999 deg, neutrino 41.0268, down 48.1234, up 52.2058); Vhat = (2 S1^2 - 3 S2)^2 /
(4 S2^2) = (9/4) cos^2(2 theta) is non-negative, vanishes at rho=1 for every delta
(Hessian +4.5 in rho, 0 in delta), an S3-symmetric quartic attractor form whose 3/2 is
equivalent to Q=2/3 and which is sector-blind. Routes 4/5 unchanged. Data:
results/dh4_trajectory.csv, results/flavor_route_audit.csv.

**t=510, seed-3 rebound and swarm15 (ADR-369).** Seed-1 post-crest decay (crest 29.1923
at 468.9): local minimum 27.34851 at chunk 1635 (t=490.5; quad refine 490.71/27.34816),
local maximum 27.48963 at chunk 1657 (t=497.1; refine 496.97/27.48958), then descent to
H(510)=+26.338985486; 3-unit-bin slopes -0.1071 (480.3-483.3), -0.1418, -0.1065,
-0.0022, +0.0225, +0.0033, -0.0688, -0.0892, -0.1036; last 3 units -0.1221; 480-510 mean
-0.0713; drop from peak 2.8533 (9.8%); H(510)/peak2=0.9023. Pre-registered band
[+25.5,+27.5] slow decay HIT; parent models constant +26.0 (err -0.34), linear 465-480
+27.2, quadratic +23.0, first-lobe-scaled +20.4; swarm01 consensus [24.9,27.3] hit
(damped cosine +27.30, constant 26.48, pure exp 26.58, shell-constant 27.16, scaled
+27.09, stretched 24.86, quad 22.98, shell-accelerating 23.17). Shells 1500/1550/1600/
1650/1700: S1 -16.381/-16.802/-18.327/-19.939/-21.036; S2 +47.216/+48.952/+51.077/
+53.768/+57.027; S3 +17.299/+18.033/+18.455/+18.115/+17.672; S4 -16.109/-17.364/-18.879/
-20.430/-21.915; S5 -5.416/-5.171/-5.087/-5.225/-5.432; S6 +2.381/+2.706/+2.977/+3.118/
+3.000; S30+ -1.923/-2.239/-3.046/-3.738/-4.516; mid7-29 rem +0.737/+0.966/+1.307/
+1.765/+1.539. Rates 420-450|450-465|465-480|480-495|495-510: S1 +0.064|-0.028|-0.102|
-0.108|-0.073; S2 +0.087|+0.116|+0.142|+0.179|+0.217; S3 +0.112|+0.049|+0.028|-0.023|
-0.030; S4 -0.028|-0.084|-0.101|-0.103|-0.099; S5 +0.029|+0.016|+0.006|-0.009|-0.014;
S6 +0.028|+0.022|+0.018|+0.009|-0.008; S30+ -0.011|-0.021|-0.054|-0.046|-0.052; mid
+0.023|+0.031|-0.015; total -0.0695|-0.0731. S2 acceleration offsets the negative deepening.
Aux 510: Z3w 0.995627 (increment +0.000210, same as 450-480; pre-reg 0.99555-0.99562 +7e-6;
power-law t>=360 point 0.995627 exact; p 480-510 0.774 from 0.695); E 1634.244 (pre-reg
1630-1648 hit; nearest const-gamma 1634.6; gamma 480-510 7.964e-7 up from 7.617e-7;
dlnE/dt flat 0.001321->0.001328; delta E -66.405); wall 0.5779 (pre-reg 0.5778-0.5784 hit;
slide 0.5782->0.5783->0.5779; 02 oscillation-in-band); d0=wvac0-1/3 0.046467 (pre-reg
0.0459-0.0461 miss +0.00037; slope 3.0e-5 rebound from 2.0e-5; steady +0.0001 per 3 units
from 1620); weighted vacua 0.3798/0.3222/0.2980. Seed-3 rebound (chunks 381-420):
H(114.3)=44.3844 -> H(126)=+48.475493452, monotone with bins +0.2323 (114.3-117.3),
+0.3716, +0.4174 (120.3-123.3), last 3 units +0.3825; crosses the old crest 46.0964 at
t~120.1 (chunk 400 46.0700, 401 46.1963); rebound from the trough 43.9052 (110.1) +4.5703
over 15.9 units. Second crest >=1.0516x the first crest; vs seed 1's second crest 29.1923
the ratio is >=1.660 while seed-1 peak2/peak1=0.881, so the seed-1/seed-3 twist amplitudes
are not a single scale. Pre-reg band >47 (new higher crest) HIT; parent forecasts 46.0/
45.2/46.7 low; swarm03 ensemble 47.23 [45.18,50.82], damped cosine 48.412 nearly exact.
Seed-3 shells 380/400/420: S1 -0.495/-0.582/-0.662; S2 +23.191/+23.670/+24.019;
S3 -3.161/-3.239/-3.463; S4 +23.366/+24.101/+25.104; S5 +0.834/-0.165/-0.482;
S6 +6.830/+7.790/+8.577; S30+ -8.205/-8.510/-8.345; mid7-29 +1.969/+3.004/+3.727. Rates
380-400|400-420: S1 -0.0146|-0.0133; S2 +0.0798|+0.0581; S3 -0.0130|-0.0373; S4
+0.1225|+0.1672; S5 -0.1664|-0.0528; S6 +0.1601|+0.1311; S30+ -0.0507|+0.0274; mid
+0.1725|+0.1206; total +0.2902|+0.4009. Rebound 114->126 carried by S4 (+1.738), S6
(+1.747), S2 (+0.827), mid7-29 (+1.759) vs S5 (-1.315), S3 (-0.302), S1 (-0.167), S30+
(-0.140). Backbone at 126: Z3w 0.98573 vs ~0.98561, E 4381.64 vs ~4422 (-0.9%), wall
0.5828 vs ~0.5796 (+0.0032); seed-3 gamma 114-126 1.672e-6. Data:
`results/z3_hopf_ext510.csv`, `results/z3_seed3_hopf_rebound.csv`,
`results/z3_seed3_quench.csv`, `results/z3_quench_periodic.csv`.

**Unification routes wave 2 (ADR-370).** Route 4: the exact mass-preserving non-circulant
spurion for the measured CKM (s12=0.2243, s13=0.00394, s23=0.0422, delta=1.144 rad,
J=3.3054e-5; masses M_Z) is dense and effectively rank 2. Up-only (down circulant)
G_u = V^dag D_u V - D_u: ||G_u||_F = 10.051 GeV = 5.9735% of ||D_u||_F, max entry 6.9507
GeV at (2,3), singular values 7.1173/7.09696/0.02029 (rank-1 captures 50.1%). Down-only
(up circulant) G_d = V D_d V^dag - D_d: ||G_d||_F = 0.167822 GeV = 5.9103%, max entry
0.117545 GeV, singular values 0.11949/0.11783/0.001664 (rank-1 50.7%). The relative norms
agree within 1.1%; the estimate sqrt(2) s23 (m3-m2) gives 10.0047 (up, -0.46%) and
0.166258 (down, -0.93%). G_d mass-basis diagonal (0.002584, 0.002424, -0.005008) GeV and
off-diagonals 0.011230, 0.010971, 0.117545 GeV; generation-basis E_d max 0.088612 GeV;
E_u max 5.0931 GeV at (2,3); all entries nonzero. Norms and entry magnitudes are
phase-convention invariant. (||G_u||/||G_d||)^2 = 3586.9 -> the optimal rotation share in
the up sector is 0.0279% (down-only; m_t/m_b = 59.27). A two-real-angle model
R12(theta12) R23(theta23) gives |V_cb|=0.041125 (-2.55%), |V_ub|=0.009465 (2.402x the
target) and J=0. Delta sensitivity <0.01% over delta in {0, 1.015, 1.144, pi/2}.
Route 2: exact solve of the three charged-fermion shapes: r0=0.8025414674,
alpha=0.3567481645 (+0.90362% vs 1/(2sqrt2)), kappa=0.0723626566, kappa/alpha=0.20283960
(+1.41980% vs 1/5), predicted r_nu*=0.6116737394 (residual -0.00358526 vs the 0.615259
input). Fixed-input fits: A r0=0.8030179215, alpha=0.3534699973, kappa=0.0712671843,
rms 0.0010703371; C (alpha fixed) kappa=0.0712672278, rms 0.0010705972; D (one-scale)
r0=0.8030581164, rms 0.0011510664; E (kappa=alpha/5) alpha=0.3541104405, rms 0.0011370910;
F-test A vs E F=0.12862385, p=0.78078. The ADR-368 "alpha pin to 0.02%" and the 4.1%
splitting non-universality are conditional on the fixed neutrino input; with r_nu free
the law is exact at the model-B values (agreeing with ADR-357 item 15, r_nu=0.6117).
CSV rounding of 2Y_q=1/3 to 0.333 moves alpha by 0.02% (A) / 0.016% (E). Neutrino:
Q_nu*=0.5827631756; set A (7.42e-5, 2.517e-3 eV^2): Q(0)=0.5857249, m1*=6.49218e-7 eV =
0.649 ueV = 649 neV (unit corrected 2026-12-22, ADR-392; the earlier 0.65 neV label was
1000x low), masses [0.649 ueV, 8.6139 meV, 50.1697 meV], sum m_nu=58.784 meV; set B
(7.41e-5, 2.507e-3): m1*=5.99676e-7 eV, sum 58.679 meV; rms(m1) 0.00108092 at 0,
0.00025993 at 1e-6 eV, 0.00313553 at 1e-5 eV; rms=0.002 at m1=5.315394e-6 eV =
0.005315 meV. Inverted ordering Q=0.500006995, r=0.5000104925; fit rms 0.03433095
(32.07x), alpha=0.45639190, kappa=0.10582914, kappa/alpha=0.23188217.
Route 1: DH-4 coupling energy budget of the literal combined action (O_Koide=-7.406055):
texture energy per site smooth 0.003985, clean_t3 0.129792, clean_t480 0.006487,
s3_t384 0.018164; mean local measures z3w/wall/grad2 0.7530/0.0318/0.00423,
0.6087/0.6449/1.99448, 0.9946/0.5782/1.87239, 0.9828/0.5832/1.89645. At g=0.005 the z3w
coupling per site is -0.027886 (smooth, 7.00x texture total), -0.022540 (t3, 0.174x),
-0.036830 (t480, 5.677x), -0.036394 (s3, 2.004x); at g=0.001: 1.400x smooth, 1.135x t480,
0.401x s3. Threshold g* (|coupling|=texture total): smooth z3w 0.00071, wall 0.01690,
grad2 0.12716; t3 0.02879/0.02717/0.00879; t480 0.00088/0.00151/0.00047;
s3 0.00250/0.00421/0.00129. Force ratio g|O|/(mu vol)=0.09707 (g=0.001), 0.48536 (0.005),
0.97073 (0.01). Pre-registered bands: coupling/total>1 at g=0.005 hit for z3w (7.00, 5.68)
and grad2 on t480 (10.69), partial for wall (t480 3.30, smooth 0.296); t480 threshold
ratio <0.2 hit for z3w (0.176) and grad2 (0.094), miss wall (0.303); force bands hit.
The frozen-texture response is valid only below g ~ 1e-3 (z3w) or ~1.5e-3 (wall on
clean_t480); a two-way back-reaction calculation is the next step. Routes 3 and 5
unchanged. Data: `results/ckm_spurion_geometry.csv`, `results/doublet_exact_solution.csv`,
`results/dh4_coupling_budget.csv`.

**Routes follow-up (ADR-371).** Route 4: in the circulant family basis (D_s = diag(m_k),
F the Fourier eigenbasis), the exact mass-preserving spurions H_u = V^dag D_u V - D_u and
H_d = V D_d V^dag - D_d are almost purely off-diagonal: ||H_u||_F = 10.051001390 GeV with
diagonal 0.398656484 GeV (3.9663360%) and off-diagonal 10.043092251 GeV (99.9213099%;
99.8426818% of the squared norm), largest off-diagonal 6.950716191 GeV at (2,1),
diagonal (0.043586792, 0.257560573, -0.301147365) GeV; ||H_d||_F = 0.167821989 GeV with
diagonal 0.006134635 GeV (3.6554415%) and off-diagonal 0.167709828 GeV (99.9331664%;
99.8663775% squared), largest off-diagonal 0.117545037 GeV at (2,1), diagonal
(0.002584167, 0.002423886, -0.005008053) GeV. Generation-basis F H F^dag: up max |entry|
5.093054234 GeV (max diagonal 3.880380181), down max |entry| 0.088612335 GeV. Eigen
residuals 2.84e-14 / 4.44e-16; |V| recovery 1.11e-16 in both sectors. The k-diagonal-only
spurion diag(H) leaves the mass matrix diagonal in family space, so CKM = identity exactly
(deviation 0); the diagonal family space reaches only 0.1573182% (up) / 0.1336225% (down)
of ||H||^2. The DH-4 operator quadratic forms Q1 = diag(-2,1,1) (op1) and Q2 = I (op2) are
family-diagonal: inner product with the off-diagonal part 0.0 exactly; best Q1 fit
alpha = -0.021793396 (up; residual fraction 0.999985896) and -0.001292084 (down;
0.999822154); Q2 gives alpha = 0 and residual 1.0. Since every DH-4 coupling is a local
scalar T(n) times Q, it is circulant and cannot generate CKM: a structural no-go for
route 4 in the present operator set. Route 1: the two-way coupled relaxation (op2
coupling E_c = g sum grad2(n) S(lambda), S0 = 3.868990; 40 rounds x (5 lambda sweeps +
5 normalised-GD n steps dt_n = 0.05), g in {0.005, 0.02, 0.05}) screens the frozen family
response: clean_t3 frozen delta_r 3.2692e-5 / 1.398318e-3 / 9.361887e-3 vs coupled
3.2636e-5 / 1.391531e-3 / 9.313011e-3, ratios 0.998287 / 0.995146 / 0.994779 (screening
0.171% / 0.485% / 0.522%), grad2(coupled) - grad2(ctrl) = -0.082% / -0.207% / -0.296%;
clean_t480 frozen 3.0700e-5 / 1.286356e-3 / 8.550299e-3 vs coupled 3.0281e-5 / 1.268054e-3
/ 8.451573e-3, ratios 0.986352 / 0.985772 / 0.988454 (screening 1.365% / 1.423% / 1.155%),
grad2 -0.556% / -0.653% / -0.678%; smooth control drifts (grad2 +3.876% to 0.004395),
ratio 0.994129 at g = 0.05 with grad2 -2.708%. Op2 coupling energy per site at
g = 0.005 / 0.02 / 0.05 is 2.1% / 8.2% / 20.5% of the smooth texture energy, 29.7% /
118.9% / 297.3% for clean_t3 and 558.4% / 2233.5% / 5583.7% for clean_t480; force ratio
g c_rms/g0_rms is 0.2375 / 0.9499 / 2.3747 (clean_t3), 2.8045 / 11.2180 / 28.0449
(clean_t480), 0.0209 / 0.0836 / 0.2089 (smooth). The feedback is negative and small
because 200 normalised-GD steps are a short arc in the 3N-dimensional field space (grad2
moves 0.1-0.7% on the quench backgrounds); it is a short-time back-reaction bound, not
the long-time fixed point. Pre-registered scoring: (a) partial (t3 0.171% hit, t480 1.365%
miss for <0.2% at g=0.005); (b) hit both ((0.980,0.999)); (c) hit both (grad2 down with
|delta|/grad2 > 5e-4); (d) hit (monotone on clean_t3 0.001713 < 0.004854 < 0.005221);
(e) hit (delta_r > 0); (f) miss (smooth; the plan's "1e-4 coupling energy" parenthetical
was an arithmetic slip; op2 coupling at g=0.05 is 20.5% of the smooth texture energy and
the smooth snapshot is not stationary under E_n). Correction to ADR-370: the regenerated
atan2-form budget CSV gives smooth <z3w> = 0.9790 (not 0.7530), smooth z3w coupling at
g = 0.001 / 0.005 = -0.007251 / -0.036253 (1.8195x / 9.0976x texture total), threshold
g* = 0.00055 (0.1099); all other rows unchanged. Data:
`results/spurion_family_basis.csv`, `results/dh4_two_way.csv`,
`results/dh4_coupling_budget.csv`.

**Routes wave (ADR-372).** Route 4 template decomposition: in the family basis k=0,1,2
(R_kl = real symmetric pair template, I_kl = imaginary antisymmetric pair template) the
exact CKM spurions are nearly real pair blocks. UP: ||H_u||_F = 10.051001390 GeV, ||H||^2
split diagonal 0.001573182, real-symmetric off 0.991229939, imaginary off 0.007196879;
pair (0,1) Re -0.189572117, Im -0.025350247 (explained 0.000724199); pair (0,2) Re
+1.318404614, Im +0.587047243 (0.041234627); pair (1,2) Re -6.949402768, Im +0.135117470
(0.956467993); pair sums 01+02 0.041958825, 01+12 0.957192191, 02+12 0.997702619;
eigenvalues 7.117255473, -7.096963556, -0.020291917, rank-1 0.501425532, rank-2
0.999995924. DOWN: ||H_d||_F = 0.167821989 GeV, split diagonal 0.001336225, real off
0.991328343, imag off 0.007335432; pair (0,1) Re +0.011221475, Im -0.000428900
(0.008955011); pair (0,2) Re +0.004151997, Im -0.010154449 (0.008546440); pair (1,2) Re
+0.117545031, Im +0.000039583 (0.981162323); pair sums 0.017501452, 0.990117334,
0.989708763; eigenvalues -0.119491328, +0.117827304, +0.001664024, rank-1 0.506961579,
rank-2 0.999901685. Real lambda_k lambda_l cross terms give R_kl Hessians, imaginary parts
need a CP phase; an S3-invariant potential gives equal off-diagonals, so the pair-selective
R_12 breaks S3 to the 1<->2 exchange. Alignment: overlap -0.970303019 (imag 6.939e-18,
purely real by the trace identity), H_d ~ -0.016201190 H_u, residual squared 0.058512052
(24.2% norm), norm ratio 0.016697042; |c| is 3.99% below m_b/m_t = 0.016873. Mass
compensation: eigenvalues of diag(m) + offdiag(H) shift up (+0.300162868, -0.240770949,
-0.059391919) GeV (relative +0.001784, -0.388340, -48.286113 on t, c, u) and down
(+0.004994736, -0.002419158, -0.002575578) GeV (relative +0.001759, -0.045507, -0.964636
on b, s, d); the diagonal entries of H (up +0.043586792, +0.257560573, -0.301147365; down
+0.002584167, +0.002423886, -0.005008053 GeV) equal minus the second-order estimate
sum_j |H_ij|^2/(m_i-m_j) for down to <=1.7% (up (-0.071496284, -0.229074053, +0.300570337)
GeV; residual (-0.0279, +0.0285, -5.77e-4)). The diagonal part is only 0.13-0.16% of
||H||^2 yet obligatory: a pure off-diagonal template shifts m_u by -48.3x and m_d by
-96.5%. Single-site templates P_j = F^dag e_j e_j^T F have coefficients equal to the
generation-basis diagonal of E = F H F^dag (up -3.880380181, 1.664632343, 2.215747839;
down 0.088612335, -0.038668266, -0.049944069) and capture only 0.225077192 / 0.420455128
of ||H||^2, the rest being the generation off-diagonal part (0.774922808 / 0.579544872).
Route 1: the 2000-step long two-way run (400 blocks x (2 lambda sweeps + 5 normalised-GD
n steps), op2 coupling) gives, on clean_t3 at g=0.05: control grad2 1.993151, z3w 0.6431,
wall 0.6442, E_n 0.124165; frozen_initial delta_r +9.361887e-3, frozen_final_ctrl
+9.350494e-3, frozen_final_coupled +8.931553e-3, coupled +8.931716e-3 at grad2 1.941337,
z3w 0.6254, wall 0.6369, E_n 0.128250; ratios 0.954051 / 0.955213 / 1.000018; grad2 vs
control -2.60%. clean_t480 g=0.05: control grad2 1.871944, z3w 0.9946, wall 0.5781, E_n
0.006432; frozen_initial +8.550299e-3, frozen_final_ctrl +8.546836e-3,
frozen_final_coupled +7.573878e-3, coupled +7.574066e-3 at grad2 1.744674, z3w 0.9736,
wall 0.5389, E_n 0.007026; ratios 0.885825 / 0.886184 / 1.000025; grad2 -6.80%.
clean_t480 g=0.02: frozen_initial +1.286356e-3, frozen_final_ctrl +1.285698e-3,
frozen_final_coupled +1.112139e-3, coupled +1.112364e-3 at grad2 1.752951, z3w 0.9779,
wall 0.5413, E_n 0.006898; ratios 0.864741 / 0.865183 / 1.000202; grad2 -6.36%. Coupled =
frozen on the final texture to 2e-4 relative: no family hysteresis; the screening is
texture smoothing. Effective exponent d ln(delta_r)/d ln(grad2): 1.71 (t3), 1.72 (t480
g=0.05), 2.21 (t480 g=0.02). Both g values converge to nearly the same smoothed state
(grad2 0.47% apart). Pre-registered scoring: (a) hit, (b) hit, (c) hit (0.885825 <
0.9425), (d) miss (0.864741 below [0.93,0.995]), (e) hit, (f) hit. Data:
`results/spurion_templates.csv`, `results/dh4_two_way_long.csv`.

**Routes wave 3 (ADR-373).** Seed-1 post-crest descent: H(510)=+26.338985 to
H(540)=+22.707753547, monotone (no extrema), 3-unit-bin slopes -0.0899, -0.0614, -0.0721,
-0.1212, -0.1341, -0.1386, -0.1443, -0.1467, -0.1464; last 3 units -0.1600; 510-540 mean
-0.1210; pre-registered accelerating band [+22,+24.5] hit; parent constant-last-slope
forecast +22.7 exact; drop from the crest 6.4845 (22.2%) over 71.1 units. Shells
1700/1750/1800: S1 -21.0363/-22.9983/-25.3152; S2 +57.0267/+59.6350/+62.1817; S3
+17.6725/+17.1753/+15.7657; S4 -21.9147/-22.4894/-22.4456; S5 -5.4324/-5.4613/-5.5245;
S6 +2.9997/+2.7308/+2.3468; S30+ -4.5157/-4.8028/-5.0656; mid7-29 +1.5393/+1.1235/+0.7645.
Rates 510-525|525-540: S1 -0.1308|-0.1545; S2 +0.1739|+0.1698; S3 -0.0331|-0.0940; S4
-0.0383|+0.0029; S5 -0.0019|-0.0042; S6 -0.0179|-0.0256; S30+ -0.0191|-0.0175; mid
-0.0277|-0.0239; total -0.0951|-0.1470. Aux 540: Z3w 0.995822 (increment +0.000190; band
0.99580-0.99590 hit; p 0.778 from 0.774); E 1572.818 (band 1560-1590 hit; gamma 7.9659e-7,
flat vs 7.9643e-7); wall 0.5774 (band 0.5775-0.5782, miss by 0.0001); d0=wvac0-1/3 =
0.047467 (band 0.0468-0.0474, miss +0.000067; slope 3.333e-5); weighted vacua
0.3808/0.3223/0.2969. Seed-3 extension (chunks 421-460): H rises from 48.4755 to a second
crest +50.956734 at chunk 452 (t=135.6; quadratic vertex t=135.68, H=50.9566, rms 0.0010)
then turns down to H(138)=+50.650164 (last 3 units -0.0933); bins +0.3419, +0.2869,
+0.1599, -0.0933; pre-registered band [48,52] crest-then-turn hit; the second crest is
1.10545x the first (46.0964) and 1.74547x seed 1's second crest (29.1923); half-swings:
peak1->trough 2.1912, trough->peak2 7.0515 (growing 3.22x); peak spacing 39.0 units.
Seed-3 shells 420/440/460: S1 -0.6622/-1.3920/-3.0505; S2 +24.0186/+24.5144/+24.9070;
S3 -3.4625/-3.4128/-2.6926; S4 +25.1040/+25.9029/+26.2554; S5 -0.4818/-0.3724/-0.4687;
S6 +8.5769/+8.8288/+8.7522; S30+ -8.3450/-7.7393/-7.2173; mid7-29 +3.7275/+4.0650/+4.1647;
rates 420-440|440-460: S1 -0.0608|-0.2764; S2 +0.0413|+0.0654; S3 +0.0041|+0.1200;
S4 +0.0666|+0.0587; S5 +0.0091|-0.0160; S6 +0.0210|-0.0128; S30+ +0.0505|+0.0870; mid
+0.0281|+0.0166; total +0.1599|+0.0426. The turn is S1 plunging while S2, S3, S4 and
S30+ still rise. Seed-3 backbone at matched t: t=132 Z3w 0.98645 vs 0.98636, wall 0.5826
vs 0.5790, E 4205.1 vs 4247.5; t=138 Z3w 0.98705 vs 0.98704, wall 0.5828 vs 0.5784,
E 4048.7 vs 4085.8. Seed-3 gamma 1.7385e-6 (360-380), 1.7082e-6 (380-400), 1.6719e-6
(400-420), 1.5965e-6 (420-440), 1.5315e-6 (440-460). Route 1 high-g sweep (2000 steps):
clean_t480 control grad2 1.871944, z3w 0.9946, wall 0.5781, E_n 0.006432; g=0.1 coupled
grad2 1.740795 (-7.01%), z3w 0.9715, wall 0.5375, E_n 0.007086, frozen_initial
+2.4321794e-2, ratios 0.906405/0.906693/1.000002, force ratio 56.09; g=0.2 coupled grad2
1.737838 (-7.16%), z3w 0.9701, wall 0.5365, E_n 0.007127, frozen_initial +5.2270879e-2,
ratios 0.925208/0.925434/1.000000, force ratio 112.18; clean_t3 g=0.1 coupled grad2
1.929731 (-3.18%), z3w 0.6219, wall 0.6354, E_n 0.129487, frozen_initial +2.6501749e-2,
ratios 0.957913/0.958930/1.000001. Pre-registered drop bands (a) t480 g=0.2 >20% and
z3w<0.90 and (b) t480 g=0.1 >10% and z3w<0.94 MISS; (c) saturation HIT; (d) t3 g=0.1
3-10% and z3w in (0.58,0.64) HIT; (e) quasi-static HIT; (f) z3w(g=0.2) within 0.01 of
z3w(g=0.1) HIT (0.0014). The trajectories nearly coincide across g (grad2 at 2000 steps
1.744674/1.740795/1.737838 at g=0.05/0.1/0.2): the normalised-GD path converges to the
g->infinity pure-coupling direction, so the state saturates while the frozen-response
ratio rises (0.8858/0.9064/0.9252) because the frozen delta_r is strongly nonlinear in g.
Route 4 truncation ladder (one-sector-deformed convention): full H reproduces the CKM
(drift 2.3e-11 up, 3.6e-13 down); R12 only: V_cb 0.041356 (up)/0.042082 (down), V_us =
V_ub = V_td = 0; R12+R02+diag: V_us 0.105353/0.010192; R12+R01+diag: V_us
0.301162/0.227658; real off-diagonals + exact diagonal: V_us 0.224300/0.224452, V_cb
0.042200, V_ub 0.001631, J ~0, drift 1.757/0.0130; diagonal only: CKM = identity.
Dropping one imaginary part at a time (up): noIm_01 V_ub 0.005545, J 4.609e-5; noIm_02
V_ub 0.002220, J 1.138e-5; noIm_12 V_ub 0.003698, J 3.102e-5. Down: noIm_01 V_ub
0.003934, J 3.357e-5; noIm_02 V_ub 0.001631, J 5.203e-7; noIm_12 V_ub 0.003940, J
3.305e-5. Imaginary off-diagonals only: up V_us 0.030334, V_ub 0.003495, V_cb 0.000813;
down V_us 0.008515, V_ub 0.003590, V_cb 0.000014. So V_cb maps to R12, V_us to R02/R01,
V_ub and J to the CP-odd Im H_02. Heavy-mass scaling: H12 vs +/-s23 c23 (m3-m2): ratio
0.983206 (up) / 1.000743 (down); H12/m3 -0.041301574/+0.041403674; Re H12 ratio
-0.016914408 vs -m_b/m_t -0.016872697 (0.247%); Im H01/m3 -0.000150661/-0.000151074
(0.27%); diag22/m3 -0.001789774/-0.001764020 (1.5%); Im H02/m3 +0.003488929/-0.003576770
(2.5%, opposite sign); other real entries do not match. Koide quartic Vhat =
(2S1^2-3S2)^2/(4S2^2) at lambda = (1.938646, 0.235204, 0.235204): Hessian eigenvalues
(0, 0, 278.567305), direction w = (-0.169097, 0.696924, 0.696924); overlap with the
exact spurion eigenvectors 0.996328 (up, eigenvalue -7.096964) and 0.963095 (down,
eigenvalue +0.117827): the Koide radial direction aligns with the symmetric (1+2)
eigenvector of the pair block. Implied c_12 = Re H_12/T: grad2 -3.711509/+0.062778;
wall -12.019029/+0.203295; z3w -6.987133/+0.118183; c_12/m3 -0.022058/+0.022113; H12
up/down ratio -59.121196 vs m_t/m_b 59.267. Data: `results/z3_hopf_ext540.csv`,
`results/z3_seed3_hopf_rebound2.csv`, `results/spurion_inverse.csv`,
`results/dh4_two_way_highg.csv`.

**Routes wave 4 (ADR-374).** Seed-1 post-crest descent: H(540)=+22.7078 to
H(570)=+15.507958432, monotone; 3-unit-bin slopes -0.1920 (540.3-543.3), -0.2372,
-0.2675, -0.3129, -0.3334 (552.3-555.3), -0.3056, -0.2548, -0.1935, -0.1577; last 3 units
-0.1426; 540-570 mean -0.2400; the descent steepened to -0.333 and then eased by 2.3x;
pre-registered "<+16 collapse" band HIT, parent forecasts +17.9/+18.3/+19.1/+17.2 all
high; drop from crest 13.6843 (46.88%) over 101.1 units; H(570)/peak2 0.5312. First-lobe
contrast: 71.1 units after the first peak (t=161.1) H was ~6.03 (zero crossing at age
84.85); the second lobe at age 71.1 was +22.71. Shells 1800/1850/1900: S1
-25.3152/-27.9271/-30.2707; S2 +62.1817/+63.5826/+64.5309; S3 +15.7657/+14.1009/+12.5842;
S4 -22.4456/-22.3311/-21.9794; S5 -5.5245/-5.5868/-5.4993; S6 +2.3468/+1.9708/+1.6622;
S30+ -5.0656/-5.4469/-5.7609; mid7-29 +0.7645/+0.3634/+0.2409. Rates 540-555|555-570: S1
-0.1741|-0.1562; S2 +0.0934|+0.0632; S3 -0.1110|-0.1011; S4 +0.0076|+0.0234; S5
-0.0042|+0.0058; S6 -0.0251|-0.0206; S30+ -0.0254|-0.0209; mid -0.0267|-0.0082; total
-0.2655|-0.2145. 540->570 changes: S1 -4.956, S2 +2.349, S3 -3.181, S4 +0.466, S5
+0.025, S6 -0.685, S30+ -0.695, mid -0.524. Aux 570: Z3w 0.995964584 (increment
+0.000140; band 0.99595-0.99605 hit; p 0.630 from 0.778), E 1523.131 (band 1508-1522,
miss +1.1; gamma 6.9136e-7 vs 7.9659e-7, dE -49.687), wall 0.5771 (band 0.5766-0.5772
hit), d0 = wvac0-1/3 0.048467 (band 0.0482-0.0487 hit; slope 3.333e-5); weighted vacua
0.3818/0.3222/0.2961. Seed-3 extension (chunks 461-500): H(150)=+44.340217035; bins
-0.4348, -0.5597, -0.6000, last 3 units -0.5397; mean -0.5258; no extrema; band
[44,48] decay-continues HIT; parents (50.0-50.5, 49.5, 48.9, 48-49) all high; drop from
crest 2 6.6165 (12.99%) over 14.4 units. Shells 460/480/500: S1 -3.0505/-5.4070/-8.1229;
S2 +24.9070/+25.4147/+26.2103; S3 -2.6926/-2.1946/-2.0287; S4
+26.2554/+26.3734/+26.9192; S5 -0.4687/-1.2260/-2.3294; S6 +8.7522/+7.8994/+6.9955;
S30+ -7.2173/-6.9966/-7.1578; mid +4.1647/+3.8944/+3.8541. Rates 460-480|480-500: S1
-0.3927|-0.4527; S2 +0.0846|+0.1326; S3 +0.0830|+0.0277; S4 +0.0197|+0.0910; S5
-0.1262|-0.1839; S6 -0.1421|-0.1507; S30+ +0.0368|-0.0269; mid -0.0451|-0.0067; total
-0.4821|-0.5696. Backbone at matched t: 144: Z3w 0.98762 vs 0.98762, E 3907.17 vs
3940.05 (-0.83%), wall 0.5831 vs 0.5780 (+0.0051); 150: Z3w 0.98809 vs 0.98813, E
3779.33 vs 3808.39 (-0.76%), wall 0.5836 vs 0.5774 (+0.0062). Seed-3 aux at 150: Z3w
0.98809 (hit), E 3779.330 (hit), wall 0.5836 (miss +0.0004), d0 0.01987 (hit); gamma
1.4911e-6 (460-480), 1.4429e-6 (480-500). Route 1 8000 steps (g=0.05, 1600 blocks):
clean_t480 control final grad2 1.870599, z3w 0.9948, wall 0.5779, E_n 0.006267; coupled
grad2 1.350310 (-27.8% vs control), z3w 0.8684, wall 0.4186, E_n 0.011933 (1.90x
control); frozen_initial delta_r +8.550299e-3, frozen_final_ctrl +8.536774e-3,
frozen_final_coupled +4.822754e-3, coupled +4.822977e-3; ratios 0.564071 / 0.564965 /
1.000046; trajectory grad2 1.808650, 1.744674, 1.680302, 1.615426, 1.549985, 1.483960,
1.417378, 1.350310 at 1000..8000 steps (slowly steepening), z3w 0.9877 -> 0.8684, wall
0.5618 -> 0.4186. clean_t3: control final grad2 1.988177, z3w 0.7303 (from 0.6087),
wall 0.6422, E_n 0.111212 (-14.3%); coupled grad2 1.820218 (-8.45% vs control), z3w
0.6579, wall 0.6148, E_n 0.124893; frozen_initial +9.361887e-3, frozen_final_ctrl
+9.309012e-3, frozen_final_coupled +7.969152e-3, coupled +7.969330e-3; ratios 0.851253
/ 0.856088 / 1.000022; trajectory grad2 1.966193, 1.941337, 1.918615, 1.897344,
1.877107, 1.857627, 1.838712, 1.820218 (decelerating), z3w 0.6177 -> 0.6579. All six
pre-registered bands hit. Route 4 S3 decomposition (3A1 + 3E): up fractions realoff_A1
0.223573924, imag_A1 0.003204235, diag_E1 0.001346576, diag_E2 0.000226607, realoff_E1
0.745146268, realoff_E2 0.022509747, imag_E1 0.000280301, imag_E2 0.003712343 (A1
0.226778159 / E 0.773221841); down realoff_A1 0.418197942, imag_A1 0.002631495, diag_E1
0.001335769, diag_E2 0.000000456, realoff_E1 0.571355897, realoff_E2 0.001774504,
imag_E1 0.001345551, imag_E2 0.003358385 (A1 0.420829437 / E 0.579170563); trace 0;
Gram 2.2e-16. Copy scales up/down: diagonal +0.014126582 (cos +0.918010, res2 0.157258),
realoff -0.016248217 (cos -0.973071, res2 0.053132), imag -0.016353591 (cos -0.970137,
res2 0.058835). Irrep scales: A1 -0.022727132 (cos -0.999201, res2 0.001598), E
-0.014287197 (cos -0.988681, res2 0.022509). Projections: A1-only up (0.650046, 0.016179,
0.001617, J 7.85e-6), down (0.499908, 0.015911, 0.016195, 8.69e-6); E-only up (0.633384,
0.033465, 0.011488, 6.33e-5), down (0.443802, 0.014673, 0.026526, 3.22e-5); full
0.224298/0.003940/0.042200/3.305353e-5. Data: `results/z3_hopf_ext570.csv`,
`results/z3_seed3_hopf_rebound3.csv`, `results/dh4_two_way_8k.csv`,
`results/spurion_s3_decomposition.csv`.

**Routes wave 5 (ADR-375).** Seed-1 post-crest descent: H(570)=+15.507958432 to
H(600)=+13.006367306 with a local minimum 12.999037 at chunk 1995 (t=598.5; quadratic
refine t=598.61, H=12.99898, rms 8e-5) then a slight uptick (last 3 units -0.0018);
3-unit-bin slopes -0.1276 (570.3-573.3), -0.1191, -0.1022, -0.1067, -0.1121, -0.0878,
-0.0709, -0.0581, -0.0358 (594.3-597.3); 570-600 mean -0.0834. Pre-registered ">+12.5
flattening or turn" band hit; parents (+11.2, +12.5, +8.6, +8.3) low. Drop from crest
29.192264: 16.1859 (55.45%) over 131.1 units; H(600)/peak2 = 0.4455. First-lobe
contrast: at the same post-peak age (t=221.1, 131.1 units after the peak at 90.0) the
first lobe was at -24.995 (zero-down 174.85, trough -29.029 at 245.4): the second lobe
is strongly damped and turns positive-side. Shells 1900/1950/2000: S1
-30.2707/-31.6063/-32.4813; S2 +64.5309/+65.2027/+65.5765; S3 +12.5842/+10.9718/+9.4743;
S4 -21.9794/-21.6102/-20.8355; S5 -5.4993/-5.1706/-4.5406; S6 +1.6622/+1.4405/+1.3500;
S30+ -5.7609/-5.8518/-6.0492; mid7-29 +0.2409/+0.4186/+0.5120. Rates 570-585|585-600:
S1 -0.0890|-0.0583; S2 +0.0448|+0.0249; S3 -0.1075|-0.0998; S4 +0.0246|+0.0516; S5
+0.0219|+0.0420; S6 -0.0148|-0.0060; S30+ -0.0061|-0.0132; mid +0.0118|+0.0062; total
-0.1142|-0.0526. 570->600 changes: S1 -2.210, S2 +1.046, S3 -3.110, S4 +1.144, S5
+0.959, S6 -0.312, S30+ -0.288, mid +0.271 (net -2.502). Aux 600 (all four bands hit):
Z3w 0.996080402 (increment +0.000120; p 0.588 from 0.630), E 1479.300 (gamma
6.4844e-7 from 6.9136e-7; dE -43.831), wall 0.5770 (from 0.5771), d0 = wvac0-1/3
0.049167 (slope 2.333e-5 from 3.333e-5); weighted vacua 0.3825/0.3223/0.2952.
Seed-3 extension (chunks 501-540): H(162)=+39.077521852; bins -0.3584, -0.3678, -0.4837,
last 3 units -0.5567; mean -0.4386; band [37,40] hit; parents 38.3/37.9/39.9/36.3;
drop from crest 2 (50.956734 at 135.6) 11.8792 (23.31%) over 26.4 units. Aux at 162:
Z3w 0.98887 (hit), E 3555.581 (pre-reg 3580-3640, miss below by 24.4; gamma 1.4071e-6
then 1.3680e-6), wall 0.5844 (hit), d0ex 0.01967 (miss by 3e-5); wvac
0.3530/0.3054/0.3416. Backbone at matched t: 156: Z3w 0.98849 vs 0.98856, E 3662.47 vs
3688.81 (-0.71%), wall 0.5842 vs 0.5772 (+0.0070); 162: Z3w 0.98887 vs 0.98900, E
3555.58 vs 3578.00 (-0.63%), wall 0.5844 vs 0.5767 (+0.0077). Seed-3 shells 500/520/540:
S1 -8.1229/-10.6987/-13.0140; S2 +26.2103/+27.0768/+27.4409; S3 -2.0287/-2.1439/-2.8348;
S4 +26.9192/+27.8011/+28.0768; S5 -2.3294/-2.9980/-3.2507; S6 +6.9955/+6.1932/+5.3921;
S30+ -7.1578/-7.0905/-6.9086; mid +3.8541/+4.0172/+4.1759. Rates 500-520|520-540: S1
-0.4293|-0.3859; S2 +0.1444|+0.0607; S3 -0.0192|-0.1152; S4 +0.1470|+0.0459; S5
-0.1114|-0.0421; S6 -0.1337|-0.1335; S30+ +0.0112|+0.0303; mid +0.0272|+0.0265; total
-0.3638|-0.5133. Route 4 irrep model (spurion_irrep_model.rs): coefficient matrix
M=[c_u;c_d] singular values 10.052320411 and 0.040589578, row cosine -0.970303019,
rank-1 fraction 0.999983696. One shared multiplet: k=-0.016201190, residual 0.058512052
squared (0.241892645 in norm). Irrep-split: A1 scale -0.022727132 (cos -0.999200526,
res2 0.001598308; norms 4.786410533/0.108868420), E scale -0.014287197 (cos -0.988681305,
res2 0.022509277; norms 8.838150437/0.127717999); combined residual 0.013709326 (down) /
0.017767126 (up). A1/E norm ratios 0.541562465 (up) and 0.852412512 (down), ratio
1.573987430: a fixed-ratio single multiplet coincides with rank-1 and is excluded at
5.85% squared. Two real templates R12 + R_A1: up alpha -10.988520400-0.078172292i, beta
4.039117632+0.213289763i, residual 0.252625469 of ||H||^2 (0.502618612 of offdiag); down
alpha 0.168630810+0.005351048i, beta -0.051085779-0.005311466i, residual 0.248188661
(0.498185369 of offdiag). Diagonal compensation: second order reproduces down to 1.7%
(pred 0.002540065, 0.002462034, -0.005002098 vs actual 0.002584167, 0.002423886,
-0.005008053) and up's third diagonal to 0.2%, but up's first two by +64%/-11.1% (tiny
m_u). Post-hoc rational scales: A1 -1/44 (-6.2e-6), E 1/70 (+1.04e-4), k -1/62
(+4.45e-3). Data: `results/z3_hopf_ext600.csv`, `results/z3_seed3_hopf_rebound4.csv`,
`results/spurion_irrep_model.csv`.

**Routes wave 6 (ADR-376).** Seed-1 post-crest descent: the turn at +12.999 was a
brief bump - local maximum 13.016121875 at chunk 2006 (t=601.8; quadratic refine
t=601.85, H=13.01619) - and the descent resumed to H(630)=+10.637230717; 3-unit-bin
slopes +0.0004 (600.3-603.3), -0.0261, -0.0603, -0.0858, -0.0917, -0.1103, -0.1103,
-0.1108, -0.1198 (624.3-627.3), last 3 units -0.0867; mean -0.0790. Pre-registered
[+10.5,+12.5] renewed-slow-descent band HIT; parents (+13.6, +13.0, +11.5, +8.5): the
renewed-slow parent (+11.5) closest. Drop from crest 18.5550 (63.56%) over 161.1
units; H(630)/peak2 = 0.3644. First-lobe contrast: at the same age (t=251.1) the first
lobe was -28.916 (trough -29.029 at 245.4): the second lobe stays positive at +10.64.
Shells 2000/2050/2100: S1 -32.4813/-33.6065/-35.3439; S2 +65.5765/+66.1500/+66.3480;
S3 +9.4743/+7.9144/+6.6033; S4 -20.8355/-19.8433/-18.6238; S5
-4.5406/-3.7415/-3.2490; S6 +1.3500/+1.1328/+0.8670; S30+ -6.0492/-5.8274/-5.5752;
mid7-29 +0.5120/+0.0703/-0.3893. Rates 600-615|615-630: S1 -0.0750|-0.1158; S2
+0.0382|+0.0132; S3 -0.1040|-0.0874; S4 +0.0661|+0.0813; S5 +0.0533|+0.0328; S6
-0.0145|-0.0177; S30+ +0.0148|+0.0168; mid -0.0294|-0.0306; total -0.0505|-0.1074.
600->630 changes: S1 -2.863, S2 +0.772, S3 -2.871, S4 +2.212, S5 +1.292, S6 -0.483,
S30+ +0.474, mid -0.901 (net -2.369). Aux 630: Z3w 0.996197471 (increment +0.000120;
band 0.99617-0.99625 hit; p 0.637 from 0.588); E 1435.781 (band 1435-1450 hit;
gamma 6.8299e-7 from 6.4844e-7; dE -43.519); wall 0.5772 (band 0.5767-0.5770 miss
+0.0002; the slide reversed); d0 = wvac0-1/3 0.049467 (band 0.0496-0.0500 miss
-0.000133; slope 1.000e-5 from 2.333e-5); weighted vacua 0.3828/0.3224/0.2948.
Seed-3 extension (chunks 541-580): H(174)=+31.010483070; bins -0.6890 (162.3-165.3),
-0.7101, -0.6677, last 3 units -0.6257; mean -0.6723; band [30,34] hit; parents
33.1/33.8/34.9/31.9; drop from crest 2 (50.956734 at 135.6) 19.9463 (39.14%) over
38.4 units. Aux at 174: Z3w 0.98957 (hit; increments +0.00036, +0.00034), E 3365.168
(hit; gamma 1.3332e-6, 1.3192e-6), wall 0.5853 (hit), d0ex 0.01937 (miss -0.00013);
wvac 0.3527/0.3047/0.3426. Backbone at matched t: 168: Z3w 0.98923 vs 0.98936, E
3457.25 vs 3476.41 (-0.55%), wall 0.5848 vs 0.5765 (+0.0083); 174: Z3w 0.98957 vs
0.98970, E 3365.17 vs 3381.22 (-0.47%), wall 0.5853 vs 0.5763 (+0.0090). Seed-3
shells 540/560/580: S1 -13.0140/-14.7803/-15.9147; S2 +27.4409/+26.9901/+26.5814; S3
-2.8348/-3.7260/-4.8600; S4 +28.0768/+27.5001/+26.4122; S5 -3.2507/-3.5203/-3.5737;
S6 +5.3921/+4.9660/+4.6693; S30+ -6.9086/-6.6632/-6.3294; mid +4.1759/+4.1346/+4.0254.
Rates 540-560|560-580: S1 -0.2944|-0.1891; S2 -0.0751|-0.0681; S3 -0.1485|-0.1890;
S4 -0.0961|-0.1813; S5 -0.0449|-0.0089; S6 -0.0710|-0.0494; S30+ +0.0409|+0.0556;
mid -0.0069|-0.0182; total -0.6961|-0.6484. Every shell except S30+ now falls.
Route 4 two-multiplet test (spurion_two_multiplet.rs): shapes shared across sectors
within each irrep: A1 cosine -0.999200526, E -0.988681305, E realoff -0.993231433,
diag +0.918009571, imag -0.956467604. E unit shapes up (0.041731, -0.017119,
0.981677, -0.170621, 0.019040, -0.069290) and down (0.048024, 0.000887, -0.993231,
0.055352, -0.048200, 0.076149). A1 scale -0.022727132, E -0.014287197, ratio
1.590734103 (inverse 0.628640574); none of 12 simple mass-hierarchy functions is
within 25% (nearest m_b/m_c 4.5790, inverse 0.2184, 65% off the inverse ratio). Real
two-template model alpha R_A1 + beta R_E1 plus second-order diagonal: up alpha
0.564416248, beta -7.513819016, residual 0.011254874 of ||H||^2 (0.150150640 of
offdiag), reconstructed |V_us| 0.814715, |V_ub| 0.035586, |V_cb| 0.021308, J = 0,
mass drift 254.1; down alpha 0.007686736, beta 0.109858295, residual 0.000887252
(0.042153033 of offdiag), |V_us| 0.147729, |V_ub| 0.002823, |V_cb| 0.042221, J = 0,
drift 0.0262. Shared-shape irrep-split residual 0.017767126 (up) / 0.013709326
(down). Real templates give J = 0 identically and wrong V_us: imaginary and E2
components are essential. Data: `results/z3_hopf_ext630.csv`,
`results/z3_seed3_hopf_rebound5.csv`, `results/spurion_two_multiplet.csv`.

**Routes wave 7 (ADR-377).** Seed-1 post-crest descent: H(630)=+10.637230717 to
H(660)=+9.561205442 with a fast wiggle (local minimum 9.81468 at chunk 2156, t=646.87;
local maximum 9.84274 at chunk 2174, t=652.26) then resumed descent; 3-unit-bin slopes
-0.0665 (630.3-633.3), -0.0698, -0.0614, -0.0428, -0.0240, -0.0013, +0.0068, -0.0031,
-0.0319 (651.3-654.3), last 3 units -0.0632; mean -0.0359. Pre-registered
[+8.0,+10.5] slow-descent band hit; parents +7.3/+6.1/+8.5/+10.6: actual sits between
the easing and plateau forecasts. Drop from crest 19.6311 (67.25%) over 191.1 units;
H(660)/peak2 = 0.3275. Shells 2100/2150/2200: S1 -35.3439/-36.9100/-38.3041; S2
+66.3480/+66.6013/+67.0388; S3 +6.6033/+5.7369/+5.2366; S4 -18.6238/-17.2306/-15.5243;
S5 -3.2490/-2.9775/-2.6388; S6 +0.8670/+0.6514/+0.3535; S30+ -5.5752/-5.5281/-5.8857;
mid7-29 -0.3893/-0.5154/-0.7149. Rates 630-645|645-660: S1 -0.1044|-0.0929; S2
+0.0169|+0.0292; S3 -0.0578|-0.0334; S4 +0.0929|+0.1138; S5 +0.0181|+0.0226; S6
-0.0144|-0.0199; S30+ +0.0031|-0.0238; mid -0.0084|-0.0133; total -0.0540|-0.0178.
630->660 changes: S1 -2.960, S2 +0.691, S3 -1.367, S4 +3.100, S5 +0.610, S6 -0.514,
S30+ -0.311, mid -0.326 (net -1.076). S4's positive rate nearly cancels S1 and S3.
Aux 660: Z3w 0.996298278 (increment +0.000100; band 0.99629-0.99636 hit; p 0.573);
E 1393.403 (band 1395-1415 miss -1.6; gamma 7.0608e-7 from 6.8299e-7; dE -42.378);
wall 0.5770 (band 0.5770-0.5776 hit at edge); d0 = wvac0-1/3 0.049567 (band
0.0496-0.0500 miss -3e-5; slope 3.333e-6); weighted vacua 0.3829/0.3226/0.2945.
Seed-3 extension (chunks 581-620): H(186)=+24.586220960; bins -0.5557 (174.3-177.3),
-0.4941, -0.5370, last 3 units -0.5507; mean -0.5354 (eased from -0.6723); band
[22,26] hit; drop from crest 2 (50.956734 at 135.6) 26.3705 (51.75%) over 50.4 units.
Aux at 186: Z3w 0.99015 (pre-reg 0.9902-0.9908 miss below by 5e-5), E 3197.031
(pre-reg 3070-3180 miss above by 17; gamma 1.3055e-6, 1.2992e-6), wall 0.5864 (hit),
d0ex 0.01907 (hit); wvac 0.3524/0.3040/0.3436. Backbone at 180/186: Z3w 0.98987 vs
0.99004 and 0.99015 vs 0.99037, E -0.38%/-0.31%, wall +0.0097/+0.0103. Seed-3 shells
580/600/620: S1 -15.9147/-16.5236/-17.8926; S2 +26.5814/+26.0272/+25.4289; S3
-4.8600/-5.5885/-5.6742; S4 +26.4122/+25.0376/+23.2355; S5 -3.5737/-3.3224/-2.5274;
S6 +4.6693/+4.3540/+4.0695; S30+ -6.3294/-5.9722/-5.6408; mid +4.0254/+3.8235/+3.5874.
Rates 580-600|600-620: S1 -0.1015|-0.2282; S2 -0.0924|-0.0997; S3 -0.1214|-0.0143;
S4 -0.2291|-0.3003; S5 +0.0419|+0.1325; S6 -0.0526|-0.0474; S30+ +0.0595|+0.0552;
mid -0.0337|-0.0393; total -0.5291|-0.5416. Route 4 contraction models: anticomm
rank 9 (sv 3.365e2/2.460e-3), separate-S 0/0, shared-from-up down residual 0.666461,
joint 1.4009; icomm rank 6 (sv 1.683e2/0), separate 0.056048/0.051661, shared-from-up
down 0.231332, joint 1.4029; sandwich rank 6 (sv 2.831e4/1.5e-6), separate 0/0,
shared-from-up down 0.999144, joint 1.0886; combined shared-S (alternating least
squares): up a 0.999936, b -0.000155, residual 0.004977; down a -0.885262, b
0.036185, residual 0.340254. No single shared spurion S under these contractions
reproduces both sectors; the two-copy A1+E structure is irreducible. Data:
`results/z3_hopf_ext660.csv`, `results/z3_seed3_hopf_rebound6.csv`,
`results/spurion_contraction.csv`.

**Routes wave 8 (ADR-378).** Seed-1 t=690: the 630-660 wiggle ended and the descent
resumed monotonically to H(690)=+7.568117526 (bins -0.0707, -0.0751, -0.0562, -0.0381,
-0.0562, -0.0948, -0.0923, -0.0664, -0.0508; last 3 units -0.0622; mean -0.0664);
pre-registered [+6.5,+8.5] slow-descent-resumes band hit; drop from crest 21.6241
(74.07%), H/peak2 0.2593. Shells 2200/2250/2300: S1 -38.3041/-39.2028/-40.3095;
S2 +67.0388/+67.0053/+67.0567; S3 +5.2366/+4.5285/+3.7719; S4
-15.5243/-13.7321/-12.5575; S5 -2.6388/-2.3235/-1.8532; S6 +0.3535/+0.0174/-0.1497;
S30+ -5.8857/-6.5390/-7.0805; mid -0.7149/-1.0800/-1.3101. Aux 690: Z3w 0.996440003
(inc +0.000142; band hit), E 1351.344 (band 1350-1370 hit at edge; gamma 7.2962e-7),
wall 0.5769 (band hit), d0 0.049367 (band 0.0496-0.0500 miss -0.000233; slope
-3.33e-6); wvac 0.3827/0.3232/0.2941. Seed-3 ext6 (chunks 621-660): H(198)=
+21.811971304; bins -0.4330, -0.2923, -0.1166, last 3 units -0.0366; mean -0.2312
(from -0.5354); band [+18,+22] hit by value, easing [+22,+25] miss by 0.19; drop from
crest 2 29.1448 (57.20%), H/crest2 0.4280; aux 198: Z3w 0.99068 hit, E 3047.757 miss
above by 27.8 (gamma 1.2671e-6), wall 0.5879 hit, d0ex 0.018367 miss -0.00043;
backbone at 192/198: Z3w 0.99042 vs 0.99069 and 0.99068 vs 0.99095, E -0.26%/-0.30%,
wall +0.0110/+0.0118; shells 620/640/660: S1 -17.8926/-19.0609/-19.6891, S2
+25.4289/+25.0667/+24.7473, S3 -5.6742/-5.4415/-4.9817, S4 +23.2355/+21.4860/+20.2925,
S5 -2.5274/-1.5848/-0.5615, S6 +4.0695/+3.9981/+3.9793, S30+ -5.6408/-5.5371/-5.3703,
mid +3.5874/+3.3991/+3.3954. Route 4: S3 audit under the stated permutation action
gives 2A1+A2+3E (characters 9/+1/0), not 3A1+3E; legacy imag_A1 is not a singlet
(under (01) it maps to (1/3)b2 -0.471405 b7 -0.816496 b8; 8/9 squared in legacy E),
and the strict A2 singlet in legacy coordinates is (1/3)b2 -0.471405 b7 +0.816496 b8.
Strict-basis exact spurion scales: A1 -0.022835993 (cos -1), A2 -0.020459963 (cos -1),
E -0.014278713 (cos -0.988860953, res2 0.022154016); ratios A1/E 1.599303, A2/E
1.432900, A1/A2 1.116131; legacy A-block/E 1.590734103 reproduced. Two-tensor model
H_s = a_s^A {D_s,S_A} + a_s^E {D_s,S_E} (64-restart ALS, tol 1e-12): legacy traceful
normalized res2 up 0.000963794 (3.10% norm), down 0.000588781 (2.43% norm), obj
0.001552576; unnormalized up 1.9124e-5 (0.44%), down 0.016700847 (12.9%); strict
two-tensor singlet+E 0.000824084/0.000470027; strict three-tensor A1+A2+E
0.000824963/0.000360655; A2+E only 0.014133/0.026370. Fitted coupling double ratio
1.104045 (normalized) / 1.089660 (unnormalized); H-space effective A/E scale ratio
1.108385/1.092928; contraction-trace double ratio 0.992578/1.141167: all miss the
1.59 +/- 25% band, so the two-tensor model fits both spurions but does not predict the
1.59 ratio. Data: `results/z3_hopf_ext690.csv`, `results/z3_seed3_hopf_rebound7.csv`,
`results/spurion_two_tensor.csv`.

**Routes wave 9 (ADR-379).** Seed-1 t=720: descent slows to H(720)=+5.887182083
(bins -0.072624, -0.072383, -0.068121, -0.069527, -0.046921, -0.033025, -0.048868,
-0.056714, -0.049114; last 3 units -0.040615; mean -0.056031); pre-registered
[+5.5,+7.0] slow-descent band hit; drop from crest 23.3051 (79.83%), H/peak2 0.2017.
Shells 2300/2350/2400: S1 -40.3095/-41.3507/-41.9364; S2 +67.0567/+66.8785/+66.6209;
S3 +3.7719/+3.5111/+3.4151; S4 -12.5575/-12.1903/-11.9905; S5
-1.8532/-1.2648/-0.9081; S6 -0.1497/-0.1652/-0.2668; S30+ -7.0805/-7.3322/-7.4350;
mid -1.3101/-1.5183/-1.6120. Aux 720: Z3w 0.996529486 (pre-reg 0.99646-0.99650 miss
+3e-5), E 1315.523 hit (gamma 6.9017e-7), wall 0.5771 hit at edge, d0 0.049067 miss
-0.000133; wvac 0.3824/0.3238/0.2938. Seed-3 ext7 (chunks 661-700): H(210)=
+21.009853359; bins -0.027815, -0.039580, -0.079974, last 3 units -0.126781; mean
-0.066843; band [+20.5,+22.5] hit; drop from crest 2 29.9469 (58.77%), H/crest2
0.4123; aux 210: Z3w 0.991140 miss below by 6e-5, E 2915.837 hit (gamma 1.2301e-6),
wall 0.5888 hit, d0ex 0.017767 hit; shells 660/680/700: S1 -19.6891/-19.7250/-19.2420,
S2 +24.7473/+23.6733/+21.9375, S3 -4.9817/-4.3091/-3.6940, S4
+20.2925/+19.3716/+18.3262, S5 -0.5615/+0.3685/+1.0910, S6 +3.9793/+3.8716/+3.7630,
S30+ -5.3703/-5.0817/-4.7487, mid +3.3954/+3.4482/+3.5768; S2 now the main negative
driver (-0.289/unit). Route 4: strict-irrep projections of the reconstructed two-tensor
fits give A1/E 1.608377 (legacy traceful normalized), 1.605952 (legacy tracezero
normalized), 1.611300 (strict two-tensor singlet+E normalized, also A2/E 1.455490 and
A1/A2 1.107050), 1.610724 (strict three-tensor normalized) vs exact 1.599303/1.432900/
1.116131, so the normalized fits reproduce the strict A1/E ratio to <=0.8% and the raw
coupling double ratio 1.104 is not the irrep ratio (ADR-378 reading corrected). S3
invariant ring on tracezero8 has dims 1,8,21,59 (full9 2,10,31,90; quartics 36 CP-even /
23 CP-odd); exact CP-odd fractions 0.007196879 up / 0.007335432 down; E-copy strict
orientation spreads 32.355 deg (up) and 28.814 deg (down) with down-up offset spread
16.693 deg, excluding a single S3-breaking orientation parameter; S3 invariance alone
leaves too many quartic couplings to predict the ratios. Data:
`results/z3_hopf_ext720.csv`, `results/z3_seed3_hopf_rebound8.csv`,
`results/spurion_two_tensor.csv`, `results/spurion_potential.csv`.

**Routes wave 10 (ADR-380).** Seed-1 t=750: the descent turned at a local minimum
5.704450 at chunk 2425 (t=727.5; quadratic refine t=727.573, H=5.704399) and rebounded
to H(750)=+8.181292221 (bins -0.031003, -0.022325, +0.007260, +0.065156, +0.094414,
+0.113581, +0.127396, +0.137864, +0.142407; last 3 units +0.147922; mean +0.076470);
pre-registered >+6.5 rebound band hit, all descent bands missed; drop from crest
21.0110 (71.97%) at 750 and 23.4879 (80.46%) at the minimum. Shells 2400/2450/2500:
S1 -41.9364/-41.5979/-39.9440; S2 +66.6209/+66.5004/+66.3730; S3
+3.4151/+3.3770/+3.6779; S4 -11.9905/-11.7585/-11.3696; S5
-0.9081/-0.9118/-1.0327; S6 -0.2668/-0.4717/-0.6914; S30+ -7.4350/-7.4284/-7.3635;
mid -1.6120/-1.5229/-1.4685; the rebound is led by S1 (+1.992 of +2.294). Aux 750:
Z3w 0.996616101 hit at edge, E 1280.984 hit at edge (gamma 6.9187e-7), wall 0.5780
miss above by 0.0006, d0 0.049167 miss above by 0.000067. Seed-3 ext8 (chunks
701-740): H(222)=+19.311589689; bins -0.113043, -0.111726, -0.139306, last 3 units
-0.205417; mean -0.141522; band [+18,+19.5] steepening hit, [+19.5,+21.0] missed below
by 0.188; drop from crest 2 31.6451 (62.10%); aux 222: Z3w 0.991574 hit, E 2799.485
hit (gamma 1.1688e-6), wall 0.5902 hit, d0ex 0.017467 hit; shells 700/720/740: S1
-19.2420/-18.6643/-18.0932, S2 +21.9375/+20.0314/+18.1243, S3
-3.6940/-2.9173/-2.1351, S4 +18.3262/+16.9680/+15.3447, S5 +1.0910/+1.8801/+2.7032,
S6 +3.7630/+3.7492/+3.7222, S30+ -4.7487/-4.3524/-3.9721, mid +3.5768/+3.6374/+3.6177;
S2 steady main negative driver (-0.318/unit), S4 steepening (-0.271/unit). Route 4:
the sym-averaged S3-invariant gradient Gram ranks are 8 for all degrees 2-4, CP-even,
CP-odd and degree2+4 CP-even in both sectors (piv_min 2.585e-2 up / 8.823e-3 down),
so S3 + quartic cannot predict the A1/A2/E ratios or phase (and a CP-odd coupling is
not symmetry-forced). Standardized E-copy orientations (intertwiners Q_realoff/Q_imag):
up diag -22.304606, realoff -110.140151, imag -162.215242 (mods -22.304606,
69.859849, 17.784758; spread 92.164455 deg); down 1.058586, 63.189765, 32.245026
(spread 62.131180 deg); common-direction fit residual 0.006586650 up / 0.004095358
down; the single-E-multiplet band (<10 deg) misses, so the three E copies need
independent orientations. Data: `results/z3_hopf_ext750.csv`,
`results/z3_seed3_hopf_rebound9.csv`, `results/spurion_potential.csv`.

**Routes wave 11 (ADR-381).** Seed-1 t=780: rebound decelerates after a mid-window
slope maximum (+0.157) to H(780)=+11.415152050 (bins +0.149659, +0.151493, +0.151265,
+0.157442, +0.134120, +0.100062, +0.068083, +0.054461, +0.050754; last 3 units
+0.050612; mean +0.107795); pre-registered [+9.5,+11.5] slow-rebound band hit at the
upper edge; drop from crest 17.7771 (60.90%), H/peak2 0.3910. Shells 2500/2550/2600:
S1 -39.9440/-37.5487/-35.5292; S2 +66.3730/+65.6359/+64.3990; S3
+3.6779/+3.8939/+4.0363; S4 -11.3696/-10.7048/-10.3598; S5
-1.0327/-1.3363/-1.6538; S6 -0.6914/-0.8490/-0.9314; S30+ -7.3635/-7.1830/-7.2171;
mid -1.4685/-1.4844/-1.3288; S1 +4.415 leads the +3.234 rebound, S2 -1.974 offsets.
Aux 780: Z3w 0.996734591 (miss high by 1.5e-5), E 1245.662 hit at lower edge (gamma
7.2648e-7), wall 0.5786 hit, d0 0.049467 miss high by 6.7e-5. Seed-3 ext9 (chunks
741-780): H(234)=+14.627619075; bins -0.306974, -0.425440, -0.439690, last 3 units
-0.405937; mean -0.390331; pre-registered collapse band <+15 hit; drop from crest 2
36.3291 (71.29%), H/crest2 0.2871; aux 234: Z3w 0.991937 hit, E 2697.028 hit (gamma
1.1180e-6), wall 0.5909 hit, d0ex 0.017367 miss above by 1.67e-4; shells 740/760/780:
S1 -18.0932/-17.6750/-17.6912, S2 +18.1243/+16.3136/+14.8195, S3
-2.1351/-1.7036/-1.7581, S4 +15.3447/+13.6787/+12.3576, S5 +2.7032/+3.4174/+4.1605,
S6 +3.7222/+3.5242/+3.2307, S30+ -3.9721/-3.8805/-3.9414, mid +3.6177/+3.5003/+3.4500;
S2 and S4 drive, S5 offsets. Route 4 by-degree + joint ranks: single-direction ranks
up/down identical (d1 1/1/0, d2 7/6/2, d3 8/8/7, d4 8/8/8; all/even/odd); invariant
dims d1 1, d2 8 (6/2), d3 21 (14/7), d4 59 (36/23). Joint unit up+down
rank/inv/nullity: d2 8/8/0 (even 6/6/0, odd 2/2/0); d3 16/21/5 (even 14/14/0, odd
7/7/0); d4 16/59/43 (even 16/36/20, odd 16/23/7); d23 16/29/13; d24 16/67/51; d34
16/80/64; d234 16/88/72 (even 16/56/40, odd 16/32/16). Quadratic-only invariant
potentials cannot make both exact spurion shapes stationary; cubic/quartic can but
leave 43-72 couplings free after the 16 conditions. Data:
`results/z3_hopf_ext780.csv`, `results/z3_seed3_hopf_rebound10.csv`,
`results/spurion_potential.csv`.

**Routes wave 12 (ADR-382).** Seed-1 t=810: the rebound re-accelerated after the
brief deceleration at 780 to H(810)=+14.039486927 (bins +0.049411, +0.075325,
+0.092474, +0.097748, +0.084228, +0.080647, +0.092474, +0.101030, +0.105811; last 3
units +0.101863; mean +0.087478); pre-registered re-accelerating band
[+13.5,+16.0] hit; drop from crest 15.1528 (51.91%), H/peak2 0.4809. Shells
2600/2650/2700: S1 -35.5292/-33.6902/-31.5087, S2 +64.3990/+63.1014/+61.8419, S3
+4.0363/+4.2070/+4.4981, S4 -10.3598/-10.0797/-9.9908, S5
-1.6538/-1.6678/-1.6228, S6 -0.9314/-1.0135/-1.0365, S30+ -7.2171/-7.3440/-7.5417,
mid -1.3288/-0.9108/-0.6000; S1 +4.021 leads the +2.624 rise, S2 -2.557 offsets, mid
+0.729. Aux 810: all four bands hit - Z3w 0.99682 (inc +0.000084), E 1213.649 (gamma
7.0246e-7, dE -32.013), wall 0.5795, d0 0.049767. Seed-3 ext10 (chunks 781-820):
H(246)=+10.307967970; bins -0.352566, -0.348661, -0.366292, last 3 units -0.372037,
mean -0.359971; pre-registered plunge-continues band [+8.5,+11.0] hit; drop from crest
2 40.6488 (79.77%), H/crest2 0.2023; aux 246: Z3w 0.99225 hit, E 2604.062 hit (gamma
1.0966e-6, dE -45.393), wall 0.5920 hit, d0ex 0.017167 hit; backbone vs seed 1 at
240/246: dZ3 -0.00010/-0.00008, dE -1.38%/-1.55%, dwall +0.0149/+0.0152; shells
780/800/820: S1 -17.6912/-17.0890/-16.5908, S2 +14.8195/+13.4439/+12.2497, S3
-1.7581/-2.1191/-2.4526, S4 +12.3576/+11.1916/+9.8537, S5 +4.1605/+4.8166/+5.2614,
S6 +3.2307/+2.8537/+2.5253, S30+ -3.9414/-3.9754/-3.8991, mid
+3.4500/+3.3990/+3.3606; S2/S4 drive, S1/S5 rises offset. Route 4 jet ranks: single
43/43 of 44; joint 81/88 (identity-Hessian target residual 6.6e-14); degree joint
ranks/residuals d2 8/0.3065, d3 21/0.9903, d4 59/0.1650, d23 29/0.3060, d24 67/0.1542,
d34 80/2.6e-13, d234 81/6.6e-14; a cubic+quartic S3-invariant potential makes both
exact normalized shapes nondegenerate positive-definite minima; quadratic addition
adds only one rank; generic S3 potentials remain non-predictive. Data:
`results/z3_hopf_ext810.csv`, `results/z3_seed3_hopf_rebound11.csv`,
`results/spurion_potential.csv`.

**Routes wave 13 (ADR-383).** Seed-1 t=840: H(840)=+15.871099730; the numeric
re-acceleration band [+15.5,+18.0] was hit in its lower half, but the slope eased
from +0.102 to +0.050 (bins +0.073028, +0.055073, +0.049382, +0.060808, +0.061031,
+0.062344, +0.064701, +0.068544, +0.062870, last 3 units +0.049717; mean +0.061054);
drop from crest 13.3212 (45.63%), H/peak2 0.5437. Shells 2700/2750/2800: S1
-31.5087/-29.6825/-28.2837, S2 +61.8419/+60.1190/+58.3041, S3
+4.4981/+5.1885/+6.0152, S4 -9.9908/-10.0302/-9.9922, S5
-1.6228/-1.5583/-1.4763, S6 -1.0365/-0.9031/-0.6566, S30+ -7.5417/-7.8241/-7.9890,
mid -0.6000/-0.3627/-0.0504; S1 +3.225 nearly cancelled by S2 -3.538, S3 +1.517, mid
+0.550. Aux 840: Z3w 0.99690 hit, E 1182.593 hit (gamma 6.9355e-7, dE -31.056), wall
0.5801 miss low by 0.0002, d0 0.050167 hit. Seed-3 ext11 (chunks 821-860):
H(258)=+5.573382290; bins -0.390712, -0.390409, -0.380890, last 3 units -0.415897,
mean -0.394549; pre-registered plunge-continues band [+4.5,+7.5] hit; drop from crest
2 45.3834 (89.06%), H/crest2 0.1094; aux 258: Z3w 0.99254 hit, E 2517.050 hit (gamma
1.1082e-6, dE -42.842), wall 0.5937 hit, d0ex 0.016767 miss low by 0.000033; backbone
vs seed 1 at 252/258: dZ3 -0.00006/-0.00004, dE -1.70%/-1.85%, dwall +0.0161/+0.0163;
shells 820/840/860: S1 -16.5908/-16.1777/-15.9567, S2 +12.2497/+11.4007/+10.9296, S3
-2.4526/-2.9385/-3.7201, S4 +9.8537/+8.3335/+7.0230, S5 +5.2614/+5.6362/+6.0023, S6
+2.5253/+2.2890/+1.9453, S30+ -3.8991/-3.9033/-4.0589, mid
+3.3606/+3.3261/+3.4089; S4/S2/S3 drive, S5/S1 offset. Route 4 OMP sparse audit:
support 81 of 486 (d2 8, d3 20, d4 53), final residual 3.14e-14; step residuals
0.8661 (1), 0.7077 (2), 0.5600 (3), 0.4346 (4), 0.2810 (5), 0.1494 (10), 0.1270 (20),
0.1233 (50), 0.0949 (69), 0.0774 (79), 1.1067e-4 (80), 3.14e-14 (81); thresholds 0.1
at 69, 0.01/1e-3 at 80, 1e-4/1e-6/1e-10 at 81; greedy support equals full jet rank, so
no small sparse invariant subset exists; generic/sparse S3 potentials exhausted. Data:
`results/z3_hopf_ext840.csv`, `results/z3_seed3_hopf_rebound12.csv`,
`results/spurion_potential.csv`.

**Routes wave 14 (ADR-384).** Seed-1 t=870: H(870)=+17.629905370; steady-ascent
band [+16.5,+18.5] hit (bins +0.038125, +0.051656, +0.067560, +0.067988, +0.071815,
+0.070373, +0.058738, +0.056535, +0.049790; last 3 units +0.055010; mean +0.058627);
drop from crest 11.5624 (39.61%), H/peak2 0.6039. Shells 2800/2850/2900: S1
-28.2837/-26.4430/-24.9653, S2 +58.3041/+56.6723/+55.1160, S3
+6.0152/+6.6795/+7.3022, S4 -9.9922/-10.2730/-10.2429, S5
-1.4763/-1.4530/-1.5150, S6 -0.6566/-0.3185/-0.0460, S30+
-7.9890/-8.1631/-8.1930, mid -0.0504/+0.0512/+0.1739; S1 +3.318 vs S2 -3.188, S3
+1.287, S6 +0.611, mid +0.224. Aux 870: Z3w 0.99697 hit, E 1155.965 hit (gamma
6.4365e-7, dE -26.628), wall 0.5811 hit, d0 0.050867 miss high by 0.000167. Seed-3
ext12 (chunks 861-900): H(270)=+0.029143038; bins -0.458493, -0.499223, -0.456891,
last 3 units -0.434281, mean -0.462020; near-zero-positive band [0.0,+2.5] hit; no
zero crossing (extrapolated near t=270.07); drop from crest 2 50.9276 (99.943%),
H/crest2 0.000572; aux 270 all hit: Z3w 0.99276, E 2435.933 (gamma 1.0921e-6, dE
-39.512), wall 0.5948, d0ex 0.016467; backbone vs seed 1 at 264/270: dZ3
-0.00003/-0.00007, dE -2.02%/-2.14%, dwall +0.0168/+0.0169; shells 860/880/900: S1
-15.9567/-16.0295/-16.1482, S2 +10.9296/+10.1670/+9.1174, S3
-3.7201/-4.7138/-5.3672, S4 +7.0230/+5.9357/+4.7520, S5 +6.0023/+6.4738/+6.9759, S6
+1.9453/+1.5431/+1.2440, S30+ -4.0589/-4.2046/-4.3043, mid
+3.4089/+3.5463/+3.7593; S4/S2/S3 drive, S5/mid offset. Route 4 fixed-coupling
boundedness audit: OMP support 81 (d2 8, d3 20, d4 53); QR coefficient solve residual
1.79e-12; coefficient norm 5.874e6; potential up/down F2 +3.807927351, F3 -5.410569801,
F4 +2.153963675, total +0.551321225 (equal); random F4 min -2.019826e5, max
+2.960964e5, mean -2.662007e3; refined F4 min -2.283361e5 -> quartic form indefinite,
potential unbounded below; ADR-382 existence proof is a fine-tuned local interpolation,
not a stable field-theory potential. Data: `results/z3_hopf_ext870.csv`,
`results/z3_seed3_hopf_rebound13.csv`, `results/spurion_potential.csv`.

**Routes wave 15 (ADR-385).** Seed-1 t=900: H(900)=+19.094538299; steady-ascent
band [+18.0,+20.5] hit (bins +0.042599, +0.043068, +0.045310, +0.045025, +0.051413,
+0.053227, +0.058680, +0.052118, +0.050594; last 3 units +0.045547; mean +0.048821);
drop from crest 10.0977 (34.59%), H/peak2 0.6541. Shells 2900/2950/3000: S1
-24.9653/-23.4358/-21.4995, S2 +55.1160/+53.4067/+51.5292, S3
+7.3022/+7.8019/+7.9740, S4 -10.2429/-10.0175/-9.6495, S5
-1.5150/-1.5671/-1.7126, S6 -0.0460/+0.1090/+0.3471, S30+
-8.1930/-8.1870/-8.1993, mid +0.1739/+0.2034/+0.3053; S1 +3.466 vs S2 -3.587, S3
+0.672, S4 +0.593, S6 +0.393. Aux 900: Z3w 0.99701 miss low by 0.000012, E 1131.560
hit (gamma 5.9988e-7, dE -24.405), wall 0.5822 hit, d0 0.051767 miss high by 0.000067.
Seed-3 ext13 (chunks 901-940): first chunk negative H(270.3)=-0.101761713; zero
crossing at t=270.0668; H(282)=-5.008260878; bins -0.466115, -0.493553, -0.400884,
last 3 units -0.310708, mean -0.419784; band [-7.0,-4.5) hit; drop from crest 2 55.9650
(109.83%), H/crest2 -0.0983; aux 282 all hit: Z3w 0.99302, E 2360.230 (gamma 1.1037e-6,
dE -37.475), wall 0.5955, d0ex 0.016067; backbone vs seed 1 at 276/282: dZ3
-0.00006/-0.00004, dE -2.27%/-2.43%, dwall +0.0176/+0.0176; shells 900/920/940: S1
-16.1482/-16.4387/-16.6512, S2 +9.1174/+8.0301/+7.3182, S3 -5.3672/-5.8170/-6.3686,
S4 +4.7520/+3.3323/+2.2578, S5 +6.9759/+7.4818/+7.8933, S6 +1.2440/+1.0386/+0.8428,
S30+ -4.3043/-4.4289/-4.4435, mid +3.7593/+3.9581/+4.1429; S4/S2/S3 drive, S5/mid
offset. Route 4 radial positive quartic tail mu=300000 + min-norm degree-2+3 refit:
F4_new random min +9.801745e4, refined min +7.166388e4; gradient residual 2.456784e-9,
alpha norm 1.484955e6; Hessian up min -1.270077e5 max 2.395143e6, down min -1.940198e5
max 2.400051e6, psd=false; totals up -2.990309e5, down -2.999421e5. Positive tail
removes the unbounded quartic direction and restores stationarity, but both exact
shapes become saddles. Data: `results/z3_hopf_ext900.csv`,
`results/z3_seed3_hopf_rebound14.csv`, `results/spurion_potential.csv`.

**Routes wave 16 (ADR-386).** Seed-1 t=930: H(930)=+18.781188661; local max at chunk
3026 (t=907.8, H=19.274279175; refine t=907.836653, H=19.274282443); bins +0.037782,
+0.014836, +0.001561, -0.001142, -0.005307, -0.023201, -0.034868, -0.030710, -0.030961,
last 3 units -0.041236; mean -0.010445; decelerating band [+18.0,+19.5] hit; drop from
crest 10.4111 (35.66%), H/peak2 0.6434. Shells 3000/3050/3100: S1
-21.4995/-19.3215/-17.2828, S2 +51.5292/+49.3956/+47.2954, S3
+7.9740/+7.6774/+7.1951, S4 -9.6495/-9.4706/-9.4653, S5 -1.7126/-1.8138/-1.9633, S6
+0.3471/+0.4829/+0.6100, S30+ -8.1993/-8.2548/-8.4592, mid +0.3053/+0.5615/+0.8513;
S1 +4.217 vs S2 -4.234, S3 -0.779, mid +0.546. Aux 930: all four hit - Z3w 0.99705, E
1107.033 (gamma 6.8414e-7, dE -24.527), wall 0.5832, d0 0.052667. Seed-3 ext14 (chunks
941-980): local min at chunk 959 (t=287.7, H=-5.675765452; refine t=287.798282,
H=-5.675939220); H(294)=-5.287735211; bins -0.161029, -0.035139, +0.070768, last 3
units +0.066739, mean -0.023290; rebound band [-5.5,-2.0) hit; drop from crest 2
56.2445 (110.38%), H/crest2 -0.1038; aux 294: Z3w 0.99325 hit, E 2289.508 hit (gamma
1.0880e-6, dE -34.739), wall 0.5967 hit, d0ex 0.015567 miss low by 0.000033; backbone
vs seed 1 at 288/294: dZ3 -0.00003/-0.00004, dE -2.53%/-2.66%, dwall +0.0181/+0.0185;
shells 940/960/980: S1 -16.6512/-16.3663/-15.8573, S2 +7.3182/+7.0287/+7.2582, S3
-6.3686/-6.9061/-7.4133, S4 +2.2578/+1.4610/+0.9049, S5 +7.8933/+8.3677/+8.7904, S6
+0.8428/+0.7873/+0.8411, S30+ -4.4435/-4.3057/-4.1146, mid +4.1429/+4.2581/+4.3028;
S3/S4 drag, S1/S5/S30+/mid turn positive. Route 4 nullspace optimization: basis 29,
grad rank 16, null dim 13; subgradient 3x12000 finds psd=true: up min +277.0867 max
2.399837e6, down min +277.0202 max 2.396869e6; gradient residual 3.086139e-9; alpha norm
3.356841e6, beta norm 2.695958e6; potentials up -2.990041e5, down -2.990067e5; positive
tail quartic -> explicit bounded S3-invariant potential with both exact shapes as
strict local minima (condition ~8660, fine-tuned). Negative-optimum and psd=false
pre-registered bands missed favorably (prototype local search stalled). Data:
`results/z3_hopf_ext930.csv`, `results/z3_seed3_hopf_rebound15.csv`,
`results/spurion_potential.csv`.

**Routes wave 17 (ADR-387).** Seed-1 t=960: H(960)=+16.324647820; steeper-descent
band [+15.5,+17.5) hit (bins -0.036321, -0.034727, -0.047469, -0.060945, -0.077983,
-0.092502, -0.107069, -0.114829, -0.121371; last 3 units -0.133928; mean -0.081885);
drop from crest 12.8676 (44.08%), H/peak2 0.5592. Shells 3100/3150/3200: S1
-17.2828/-14.9702/-12.8433, S2 +47.2954/+44.6423/+41.7718, S3
+7.1951/+6.6420/+5.6800, S4 -9.4653/-9.6199/-9.7762, S5
-1.9633/-2.0052/-2.0512, S6 +0.6100/+0.6853/+0.7041, S30+
-8.4592/-8.5695/-8.7968, mid +0.8513/+1.2169/+1.6361; S2 -5.524 and S3 -1.515 drive,
S1 +4.439 and mid +0.785 offset. Aux 960 all four hit: Z3w 0.99712, E 1080.842 (gamma
7.6650e-7, dE -26.191), wall 0.5841, d0 0.053867. Seed-3 ext15 (chunks 981-1020):
local max at chunk 983 (t=294.9, H=-5.280654804; refine t=294.761891, H=-5.280450767);
H(306)=-6.305601654; bins -0.019323, -0.068024, -0.112705, last 3 units -0.154145, mean
-0.084822; band [-6.5,-4.8) hit numerically; drop from crest 2 57.2623 (112.37%),
H/crest2 -0.1237; aux 306 all four hit: Z3w 0.99347, E 2224.903 (gamma 1.0442e-6, dE
-31.451), wall 0.5976, d0ex 0.015267; backbone vs seed 1 at 300/306: dZ3
-0.00004/-0.00005, dE -2.69%/-2.68%, dwall +0.0190/+0.0196; shells 980/1000/1020: S1
-15.8573/-15.5344/-15.1679, S2 +7.2582/+7.4879/+7.6161, S3 -7.4133/-8.3532/-9.7204, S4
+0.9049/+0.3765/-0.1041, S5 +8.7904/+9.1612/+9.4213, S6 +0.8411/+0.9595/+1.1329, S30+
-4.1146/-3.9486/-3.8018, mid +4.3028/+4.3320/+4.3182; S3/S4 drive, S1/S5/S2/S6/S30+
offset. Route 4 landscape/robustness: 5000 random radial directions target depths up
-2.990041e5 / down -2.990067e5, random min -2.952802e5, gap +3726.5, below_target 0,
best r 0.996425; scaling d2+3 min eig s0.99 +1.2274e4, s1.0 +277, s1.01 -1.1720e4,
threshold 1.000231; mu min eig 275k -9.972e4, 300k +277, 325k +1.00277e5, threshold
299930.737. No lower radial minimum found, but positivity corridor only ~0.023% in
scaling and mu. Data: `results/z3_hopf_ext960.csv`,
`results/z3_seed3_hopf_rebound16.csv`, `results/spurion_potential.csv`.

**Routes wave 18 (ADR-388).** Seed-1 t=990: H(990)=+8.987204240; fast-collapse band
<+10.0 hit (bins -0.163998, -0.187137, -0.209289, -0.231742, -0.270215, -0.288166,
-0.288951, -0.283118, -0.269872; last 3 units -0.264967; mean -0.244581); drop from
crest 20.2051 (69.21%), H/peak2 0.3079. Shells 3200/3250/3300: S1
-12.8433/-11.3628/-11.1561, S2 +41.7718/+38.8070/+35.9526, S3
+5.6800/+4.2368/+3.0196, S4 -9.7762/-9.8316/-9.9380, S5 -2.0512/-2.1795/-2.2372, S6
+0.7041/+0.7538/+0.7161, S30+ -8.7968/-9.1085/-9.3715, mid +1.6361/+1.8625/+2.0016;
S2 -5.819 and S3 -2.660 drive, S1 +1.687 and mid +0.365 offset. Aux 990: Z3w 0.99718
hit, E 1055.857 hit (gamma 6.8561e-7, dE -24.985), wall 0.5848 miss low by 0.0001, d0
0.055267 hit. Seed-3 ext16 (chunks 1021-1060): H(318)=-8.077562052; bins -0.185733,
-0.189270, -0.137024, last 3 units -0.072097, mean -0.147663; band [-8.5,-7.0) hit; drop
from crest 2 59.0343 (115.85%), H/crest2 -0.1585; aux 318: Z3w 0.99367 miss low by
0.000009, E 2165.470 hit (gamma 1.0196e-6, dE -29.071), wall 0.5984 hit, d0ex 0.015067
hit; backbone vs seed 1 at 312/318: dZ3 -0.00007/-0.00007, dE -2.69%/-2.70%, dwall
+0.0201/+0.0203; shells 1020/1040/1060: S1 -15.1679/-14.8133/-14.0116, S2
+7.6161/+7.7954/+7.8948, S3 -9.7204/-11.2413/-12.6259, S4 -0.1041/-0.7454/-1.3326, S5
+9.4213/+9.5418/+9.4299, S6 +1.1329/+1.2937/+1.4242, S30+ -3.8018/-3.5542/-3.1536, mid
+4.3182/+4.2932/+4.2972; S3/S4 drive, S1/S30+/S6/S2 offset. Route 4 mu scan: per-mu
13-dim nullspace re-optimization gives best_min -1.997396e5 (250k, psd false),
-9.978514e4 (275k, false), +2.641093e2 (300k, true), +1.002415e5 (325k, true),
+2.002452e5 (350k, true); slope 3.999848, zero crossing 299936.792, fixed-beta
threshold 299930.737 (diff +6.055), mu_bound 228336.117. All pre-registered bands hit;
the threshold is intrinsic to the affine Hessian family. Data:
`results/z3_hopf_ext990.csv`, `results/z3_seed3_hopf_rebound17.csv`,
`results/spurion_potential.csv`.

**Routes wave 19 (ADR-389).** Seed-1 t=1020: H(1020)=+3.134790884; easing band
[2.5,5.0] hit (bins -0.257940, -0.232737, -0.205214, -0.183356, -0.182948, -0.186354,
-0.180112, -0.169363, -0.168889; last 3 units -0.174283; mean -0.195080); drop from
crest 26.0575 (89.26%), H/peak2 0.1074; new post-crest minimum 2.570 below the 5.704 at
t=727.57 (all-time record -29.029 at t=245.4). Shells 3300/3350/3400: S1
-11.1561/-11.2972/-11.6616, S2 +35.9526/+34.1001/+32.8308, S3 +3.0196/+2.1466/+1.4376,
S4 -9.9380/-10.1171/-10.6203, S5 -2.2372/-2.2161/-2.0357, S6 +0.7161/+0.6486/+0.5317,
S30+ -9.3715/-9.5969/-9.6870, mid +2.0016/+2.1081/+2.3393; S2 -3.122, S3 -1.582 and S4
-0.682 drive, mid +0.338 and S5 +0.201 offset. Aux 1020 all hit: Z3w 0.99722, E 1034.684
(gamma 6.3672e-7, dE -21.173), wall 0.5853, d0 0.056667. Seed-3 ext17 (chunks
1061-1100): H(330)=-9.764572362; bins -0.039276, -0.098817, -0.183172, last 3 units
-0.260575, mean -0.140584; band [-10.0,-8.5) hit; drop from crest 2 60.7213 (119.16%),
H/crest2 -0.1916; aux 330: Z3w 0.99382 hit at the low edge, E 2112.500 hit (gamma
9.4671e-7, dE -25.657), wall 0.5990 miss low by 0.0001, d0ex 0.015067 miss high by
0.000067; backbone vs seed 1 at 324/330: dZ3 -0.00009/-0.00011, dE -2.67%/-2.63%, dwall
+0.0207/+0.0214; shells 1060/1080/1100: S1 -14.0116/-12.9121/-12.4148, S2
+7.8948/+8.0401/+8.0560, S3 -12.6259/-13.7506/-14.7379, S4 -1.3326/-2.0821/-2.8183, S5
+9.4299/+9.2020/+8.8856, S6 +1.4242/+1.5142/+1.5145, S30+ -3.1536/-2.7682/-2.5619, mid
+4.2972/+4.2936/+4.3122; S3/S4 drive, S1/S30+/S2 offset. Route 4 log-det margin
optimization: damped Newton converged in 9 iterations (J 209.012310, grad norm 2.27e-12;
up min/max +1.376047e3/+1.590820e7; down min/max +3.392019e3/+1.173873e7; psd true;
jet-grad residual 1.93e-8); scaling threshold 1.001148 (margin 0.115%); mu threshold
299656.007 (margin 343.993). All pre-registered bands hit; minimum curvature ~5x-12x
higher and both positivity corridors ~5x wider than the subgradient solution, but
fine-tuning remains intrinsic to the affine Hessian family. Data:
`results/z3_hopf_ext1020.csv`, `results/z3_seed3_hopf_rebound18.csv`,
`results/spurion_potential.csv`.

**Routes waves 20-21 (ADR-390).** Seed-1 t=1050: H(1050)=-2.288077122; zero crossing at
t=1036.9005 (first since the crest); near-zero-crossing band [-2.5,0.0) hit; bins
-0.176213, -0.183044, -0.182985, -0.191989, -0.193859, -0.184052, -0.178169, -0.171733,
-0.172262; last 3 units -0.173051; mean -0.180762; drop from crest 31.4803 (107.84%),
H/peak2 -0.0784. Shells 3400/3450/3500: S1 -11.6616/-12.1441/-12.7243, S2
+32.8308/+31.8760/+31.1169, S3 +1.4376/+0.6197/-0.0697, S4 -10.6203/-11.2549/-11.7591,
S5 -2.0357/-1.9636/-2.0314, S6 +0.5317/+0.3828/+0.2088, S30+ -9.6870/-9.7842/-9.9346, mid
+2.3393/+2.6231/+2.9055; S2 -1.714, S3 -1.507, S4 -1.139 and S1 -1.063 drive, mid +0.566
offsets. Aux 1050: Z3w 0.99727 hit, E 1014.176 hit (gamma 6.6238e-7, dE -20.508), wall
0.5854 miss low by 0.0001, d0 0.058067 hit. Seed-3 ext18 (chunks 1101-1140):
H(342)=-13.595414106; bins -0.257223, -0.277683, -0.342246, last 3 units -0.410645,
mean -0.319237; accelerating band <-12.0 hit; drop from crest 2 64.5521 (126.68%);
aux 342: Z3w 0.99397 hit, E 2064.644 hit (gamma 9.0599e-7, dE -23.435), wall 0.5997 hit,
d0ex 0.015167 hit; backbone vs seed 1 at 336/342: dZ3 -0.00011/-0.00011, dE
-2.58%/-2.49%, dwall +0.0219/+0.0225. Seed-3 ext19 (chunks 1141-1180):
H(354)=-19.883157613; bins -0.455850, -0.496022, -0.559806, last 3 units -0.597997,
mean -0.523979; run-away band [-20.0,-17.5) hit; drop from crest 2 70.8399 (139.02%);
aux 354: Z3w 0.99411 hit, E 2020.192 hit (gamma 8.8104e-7, dE -21.807), wall 0.6004 hit,
d0ex 0.015167 miss low by 0.000033; backbone vs seed 1 at 348/354: dZ3
-0.00013/-0.00013, dE -2.39%/-2.32%, dwall +0.0229/+0.0233. Route 4 log-det audit:
negative Hessian eigenvalues 1.718652e-16 to 8.443420e-9 (psd, cond 4.912816e7);
multistart 20/20, max|dJ| 1.293643e-9; landscape target -2.930620e5, random_min
-4.110525e8, below 98, best_r 8.870233: strict locally unique maximum of J but fails the
global radial landscape. Pareto interpolation: t=0 up min +277.09/down +277.02,
scale_limit 1.000231, below 0; t=0.10 443.11/742.34, 1.000369, below 0; t=0.20
570.24/1130.70, 1.000475, below 0; t=0.30 683.63/1501.00, 1.000570, below 0, gap
+1.7749e4; t=0.40 790.39/1863.64, 1.000659, below 1, rmin -3.201250e6; t=1.00
1376.05/3392.02, 1.001148, below 98, rmin -4.110525e8. Post-hoc grid 0.28..0.40: last
clean t=0.32 (up min +705.39, down min +1573.98, gap +1.850856e4, below 0), first break
t=0.33 (below 1, rmin -4.074434e5, best_r 2.476802). Route 1 high-g sweep: g=0.5,1,2
final_coupled ratios 1.000000, 1.000000, 1.000001; grad2 1.734337, 1.731505, 1.733678;
z3w 0.9688, 0.9679, 0.9683; wall 0.5350, 0.5338, 0.5338; E_n 0.007165, 0.007189,
0.007163; g=5 NaN (fixed-step DT=0.05 integrator instability, force_ratio 2804). Data:
`results/z3_hopf_ext1050.csv`, `results/z3_seed3_hopf_rebound19.csv`,
`results/z3_seed3_hopf_rebound20.csv`, `results/spurion_potential.csv`,
`results/dh4_two_way_g5.csv`.

**Routes wave 22 (ADR-391).** Seed-1 t=1080: H(1080)=-8.836439415; bins -0.170547,
-0.169913, -0.187722, -0.192370, -0.200990, -0.218558, -0.238260, -0.266636, -0.272632;
last 3 units -0.275263; mean -0.218279; pre-registered accelerating band [-10.5,-8.5) hit;
[-8.5,-6.5) miss below by 0.336; drop from crest 38.0287 (130.27%), H/peak2 -0.3027;
shells 3500/3550/3600: S1 -12.7243/-13.6830/-15.1430, S2 +31.1169/+30.4869/+29.7138, S3
-0.0697/-0.6451/-1.2742, S4 -11.7591/-12.1904/-12.4609, S5 -2.0314/-2.1254/-2.2592, S6
+0.2088/+0.0181/-0.2669, S30+ -9.9346/-9.9823/-10.1521, mid +2.9055/+3.0789/+3.0060;
aux 1080: Z3w 0.997323326 (metric 0.99732; increment +0.000052; miss above by 3.3e-6), E
993.852 hit (gamma 6.6955e-7, dE -20.324), wall 0.5853 miss below by 0.0002, d0 0.059467
hit. Seed-3 ext20 (chunks 1181-1220): H(366)=-27.887624938; bins -0.622892, -0.637712,
-0.692704, last 3 units -0.725578; mean -0.667039; run-away band [-29.0,-26.5) hit; drop
from crest 2 78.8444 (154.73%); aux 366: Z3w 0.994232659 miss below by 1.7e-5, E 1977.275
hit (gamma 9.0097e-7, dE -21.363), wall 0.6011 hit, d0ex 0.015067 miss below by 0.000133;
backbone vs seed 1 at 360/366: dZ3 -0.00014/-0.00016, dE -2.28%/-2.26%, dwall
+0.0236/+0.0237; shells 1180/1200/1220: S1 -15.1417/-16.6001/-18.2069, S2
+8.4698/+8.6826/+8.5324, S3 -18.8467/-20.0220/-21.1805, S4 -4.8897/-5.6100/-6.4413, S5
+7.7079/+7.2560/+6.8468, S6 +1.1497/+1.0666/+1.1114, S30+ -2.7143/-2.8353/-3.0460, mid
+4.3819/+4.4087/+4.4965; S1 -3.065 now slightly exceeds S3 -2.334. Route 4 Pareto
bifurcation: bracket [0.324,0.326] width 0.002, first break t_first=0.326 (random_min
-3.197305e5, gap -2.266175e4, below 1, best_r 2.433530); the same fixed direction
x=(0.254310,-0.080187,0.402382,-0.836134,0.093630,-0.007494,0.169150,-0.174444) is deepest
at every t from 0.326 to 0.340; radial V(r)=A r^2+B r^3+C r^4 with C=2.497137e5 constant:
t=0.326 A=1.316853e6, B=-1.171000e6, r1=2.433530 v1=-3.197305e5; t=0.400 A=1.608682e6,
B=-1.399489e6, r1=3.195184 v1=-3.201250e6: a pre-existing radial minimum crossing below
target. Norm-constrained max-min at N32=1.080102e7: trial 0 min +1.137734e3/+1.138348e3,
scale 1.000949, BROKEN (below 1, gap -9.277943e4, r 2.455253); trial 1
+1.064475e3/+1.068562e3, 1.000888, CLEAN (gap +2.049289e4); trial 2
+1.113081e3/+1.113218e3, 1.000928, CLEAN (gap +2.423741e4): up 1.51-1.61x the t=0.32
bottleneck +705.39 with clean landscape in 2 of 3 restarts; the clean set is not convex.
Route 1 reduced-DT (--dt-l=0.01): no NaN at g=2,5,10; ratios 1.000172, 1.000020,
1.000008; grad2 1.728201, 1.723137, 1.719293; z3w 0.9668, 0.9651, 0.9636; frozen_initial
delta_r 0.182283824, 0.218870996, 0.237212738; dt_l=0.01 vs 0.05 at g=2 differs by 8.82e-4
in r and 5.48e-3 in grad2 (fixed-sweep finite-dt error); no back-reaction up to g=10. Data:
`results/z3_hopf_ext1080.csv`, `results/z3_seed3_hopf_rebound21.csv`,
`results/spurion_potential.csv`, `results/dh4_two_way_dtl001.csv`.

**Route 2 wave 23 (ADR-392).** The SM-doublet multiplicative law extends from
the four sector shapes to the four Koide phases: delta = delta0 (1+aY)(1+b tau)
with delta0=0.137639741, a=-2.684526768, b=-0.311109151, rms 3.299109e-4 rad,
max 5.684963e-4 (e -1.341177e-4, nu +7.046895e-5, u +5.684963e-4, d
-2.987028e-4); additive OLS rms 3.805008e-2 (115x worse, alternating signs),
exponential NLS identical rms 3.299109e-4, weighted chi2 0.103920 vs additive
1102.949891. b<0 is inverted relative to the shape law. 3-sector prediction
b3=-0.317373050, delta_nu_pred=0.428861956 vs observed 0.422616077 (+1.4779%);
NH phase max 0.425033247 at m1=0, excess 0.003828709 rad, no NH m1>=0 solution
(0/20001); set B 0.423020981, IH 1.040907422; prediction sigma 0.019356 rad
(down-dominated), z vs observed 0.3227, z over NH max 0.1978. Complex
c = r exp(i delta): multiplicative rms 1.971878e-2 (4.079/5.410/2.458/3.279%),
additive rms 1.149759e-2 (2.300/2.643/1.783/2.062%). Constants |b|/kappa
4.365391369, |a| alpha 0.948899669, |b| sqrt10 0.983813519, delta0/((sqrt2-1)/3)
0.996875189 (none within 0.31% of a candidate closed form). Common-scale M_Z
lepton phase 0.221129392 (-0.492849%): multiplicative delta0=0.137471727,
a=-2.682439261, b=-0.313222446, rms 2.184876e-4 (0.6622625x pole), max
3.768527e-4; additive rms 3.832389e-2 (175.4x); pred3 0.426748316 (+0.9778%),
excess over NH max 0.001715069, 0 solutions. ADR-370 unit correction:
m1*=6.49218e-7 eV = 0.649218 ueV = 649.218 neV, not 0.65 neV. Data:
`results/flavor_phase_doublet.csv`.

**Route 2 wave 24 (ADR-393).** The joint shape+phase doublet prediction for the
neutrino sector: rho_nu* = sqrt(2) r_nu* = 0.864747 (r_nu*=0.6116737394) with
delta_nu from the phase law gives R = dm31/dm21 = 32.574888 for delta=0.428861956
(pole, -3.9707% vs observed 33.921832884) and 33.023919 for delta=0.426748316
(M_Z, -2.6470%); the observed phase 0.422616077 gives R=33.921833 (ratio-exact),
m1=0 (0.425033247) gives 33.393342 (-1.5580%), and the exact d=3 rational
substitution delta_nu = (2/9)(1/10)/(2/39) = 13/30 = 0.433333333 (b3=-19/59)
gives R=31.647185 (-6.7056%), sitting 0.008300086 rad (+1.95%) above the NH
m1=0 ceiling and +2.54% above the observed phase. All pre-registered bands hit;
the neutrino sector is the consistent weak side of both doublet laws (soft,
down-dominated 0.019 rad uncertainty). Data: `results/flavor_phase_doublet.csv`.

**Route 2 wave 25 (ADR-394).** Precision audit of the SM-doublet laws.
Weighted fits (PDG widths, oscillation-propagated neutrino sigmas): shapes F0
0.80434247, a 0.35667650, b 0.06991573, chi2 0.8068 (p 0.369); phases delta0
0.13706448, a -2.70617911, b -0.31098481, chi2 0.1007 (p 0.751). The
unweighted rank-1 projections (ADR-368/392 headlines) leave +153 sigma (shape)
and -15.96 sigma (phase) charged-lepton residuals and are superseded. Fixing
alpha = 1/(2 sqrt2) costs dchi2 11.88 (assumed) / 14.71 (pdg) / 3.52 (hz) =
3.45 / 3.84 / 1.88 sigma; the one-scale model has chi2 14.63 / 16.22 / 4.79
(p 0.0022 / 0.0010 / 0.188). 3-point predictions: r_nu 0.611674227 (-0.583%)
/ 0.612737090 (-0.410% M_Z); delta_nu 0.428861956 (+1.478%) / 0.426748316
(+0.978% M_Z); NH ceiling excess 0.003828709 rad (1.06 sigma osc, 0.194 sigma
combined), implied m1* 6.4904e-7 eV and sum m_nu 58.7843 meV. R = 33.921833:
pole 32.574957 (z -1.306), M_Z-phase 33.023989 (z -0.870), M_Z-both 33.176019
(z -0.723). Cross-ratio: shape z -0.894, MC p 0.459, 4/24 permutations; phase
z +0.322, MC p 0.238, 8/24. 3-sigma targets: phase sigma_rel 0.493% (9.3x),
shape 0.194% (3.36x), ceiling combined sigma 0.001276 rad. Data:
`results/flavor_doublet_precision.csv`.

**Routes wave 26 (ADR-395).** Route 4: in the committed Rust endpoint the
clean-landscape region is narrow. Validation trials 0-2 reproduce ADR-391
exactly; extra N32 restarts 3-9 (amps 0.10-1.00) all have positive Hessians
but broken landscapes (below 1,3,5,19,16,3,3; best_r 2.61..3.49), so only
2/10 restarts are clean. The scaled beta(0.32) norm scan is clean only for
caps 0.80-0.98 N32 (min 926.9, 1033.2, 1089.2, 1119.112; 0.98 N32 has
scale_limit 1.000933, gap +1.8355e4, best_r 0.995390, norm 1.0585e7) and
breaks at 1.02 N32 (min 1160.310, gap -2.211e5, below 1, best_r 2.524, norm
1.1017e7) in the same fixed breaking direction as at t=0.326
(x=(0.254310,-0.080187,0.402382,-0.836134,0.093630,-0.007494,0.169150,
-0.174444)); min rises to +1355.4 (1.20), +1672.5 (1.50, scale 1.001396),
+1885.0 (1.70, below 14, gap -2.925e7) with below_target 1..14 at all caps
>=1.02 N32; hi-cap restarts at 1.50 N32 are all broken (below 8,2,2,2). The
Python prototype's clean branch to 1.62 N32 was an endpoint artifact. Best
clean point +1119.112 (marginally above ADR-391 trial 2 +1113.081); logdet
(+1376/+3392, 1.001148) unreachable cleanly. Route 1: frozen relaxation on
the fixed chunk-1600 texture: g=2 delta_r 0.183139350 (dt 0.05/200),
0.183134962 (0.05/1000), 0.182283824 (0.01/200), 0.182293992 (0.01/1000 and
0.01/3000); g=10 dt=0.05 NaN, dt=0.01 0.237212738/0.237212836/0.237212836.
Under-relaxation 1.02e-5; dt=0.05 vs 0.01 differ 8.41e-4 = first-order O(dt)
error of explicit Euler (Richardson dt->0 +0.182084), correcting ADR-391
control (e). Data: `results/spurion_potential.csv`,
`results/dh4_relax_audit.csv`.

**Routes wave 27 (ADR-396).** Seed-1 t=1110: H(1110)=-16.878171667; bins
-0.278179, -0.301339, -0.293353, -0.273667, -0.264498, -0.265357, -0.253207,
-0.249275, -0.249277; last-3 -0.250266; mean -0.268058; band [-19.0,-16.0)
accelerating descent hit ([-16.0,-14.0) miss below by 0.878); brief
acceleration to -0.301 then easing to -0.250/unit; drop from crest 46.0704
(157.82%), H/peak2 -0.5782; shells 3600/3650/3700: S1 -15.1430/-16.4862/
-18.1227, S2 +29.7138/+28.6296/+27.7544, S3 -1.2742/-2.0314/-2.8237, S4
-12.4609/-12.7196/-12.7975, S5 -2.2592/-2.3551/-2.2374, S6
-0.2669/-0.5823/-0.8653, S30+ -10.1521/-10.3060/-10.3299, mid
+3.0060/+2.7807/+2.5439; aux 1110 all hit: Z3w 0.997372289, E 975.074
(gamma 6.4591e-7), wall 0.5852, d0 0.060667. Seed-3 ext21 (chunks 1221-1260):
H(378)=-35.231211440; bins -0.691902, -0.652981, -0.562659, last-3 -0.522420;
mean -0.611966; easing band [-35.5,-32.5) hit; run-away band [-39,-35.5) miss
above by 0.269; drop from crest 2 86.1879 (169.14%), H/crest2 -0.6914; aux
378: Z3w 0.994366837 hit, E 1935.674 hit (gamma 9.0578e-7), wall 0.6014 miss
low by 0.0001, d0ex 0.015067 hit; backbone vs seed 1 at 372/378: dZ3
-0.00018/-0.00019, dE -2.22%/-2.16%, dwall +0.0234/+0.0236; shells
1220/1240/1260: S1 -18.2069/-19.6029/-20.6239, S2 +8.5324/+8.1006/+8.0337, S3
-21.1805/-22.1529/-23.0303, S4 -6.4413/-7.2774/-8.0748, S5
+6.8468/+6.5291/+6.2490, S6 +1.1114/+1.1833/+1.1917, S30+
-3.0460/-3.2708/-3.5238, mid +4.4965/+4.5378/+4.5473; S1 -2.417, S4 -1.634,
S3 -1.850, S5 -0.598 drive; S2 -0.499. Route 1 dt ladder: at g=2 every stable
dt (0.0025..0.042) gives exactly delta_r=+0.182293992; dt=0.05 is a period-2
limit cycle (sweeps 201/202 +0.182065772/+0.183139277); at g=10 dt>=0.02 NaN,
dt<=0.01 exactly +0.237212836. No O(dt) error inside the stable range;
ADR-395's Richardson +0.1820838 invalid; stability boundaries 0.045-0.05
(g=2), 0.01-0.02 (g=10). Data: `results/z3_hopf_ext1110.csv`,
`results/z3_seed3_hopf_rebound22.csv`, `results/dh4_relax_audit.csv`.

**Routes wave 28 (ADR-397).** Seed-1 t=1140: H(1140)=-25.601796225; bins
-0.258365..-0.326086, last-3 -0.319762, mean -0.290787; band
[-26.5,-23.5) steady descent hit (easing MISS below by 2.102, record bands
MISS): flat ~-0.26 for four bins then monotone re-acceleration; drop from
crest 54.7941 (187.70%), H/peak2 -0.8770, still 3.427 above the record
-29.028971 at t=245.4 (reachable near t~1151 at -0.32/unit); shells
3700/3750/3800: S1 -18.1227/-20.3120/-22.8997, S2 +27.7544/+26.8391/+25.7479,
S3 -2.8237/-3.6670/-4.3537, S4 -12.7975/-12.8927/-13.2062, S5
-2.2374/-1.9787/-1.9525, S6 -0.8653/-1.0575/-1.1903, S30+
-10.3299/-10.1778/-9.9835, mid +2.5439/+2.4148/+2.2362; S1 -4.777, S2
-2.007, S3 -1.530 drive, S30+ +0.346 and S5 +0.285 offset; aux 1140: Z3w
0.997417622 hit, E 955.488 hit (gamma 7.0076e-7 misses the 6.2-6.6e-7 pre-reg
above), wall 0.5852 hit, d0 0.061967 hit. Seed-3 ext22 (chunks 1261-1300):
H(390)=-40.426497313; bins -0.468168, -0.430806, -0.419753, last-3 -0.405949,
mean -0.432940; easing-continues band [-41.0,-38.5) hit (run-away band
[-43.5,-41.0) miss above by 0.574); drop from crest 2 91.3832 (179.33%),
H/crest2 -0.7933; aux 390: Z3w 0.994476078 hit, E 1896.765 hit (gamma
8.8313e-7), wall 0.6024 hit, d0ex 0.015167 hit; backbone vs seed 1 at 384/390:
dZ3 -0.00020/-0.00019, dE -2.12%/-2.08%, dwall +0.0240/+0.0241; shells
1260/1280/1300: S1 -20.6239/-21.4400/-22.1447, S2 +8.0337/+8.4497/+8.8242, S3
-23.0303/-23.8778/-24.6611, S4 -8.0748/-8.8397/-9.4947, S5
+6.2490/+5.9485/+5.6428, S6 +1.1917/+1.1228/+1.0720, S30+
-3.5238/-3.9148/-4.3728, mid +4.5473/+4.5985/+4.7079; S3 -1.631, S1 -1.521,
S4 -1.420 drive; S2 +0.791, S30+ -0.849. Route 1 stability boundary:
dt_c(2)=0.045356, dt_c(5)=0.025875, dt_c(10)=0.016115; hyperbola
dt_c=2/(a+b g) fit a=25.524, b=9.940, R^2=0.997941 (miss vs >0.999);
dt_l=0.01 safe to g~17.5, 0.02 to g~7.5, 0.05 to g~1.46. Data:
`results/z3_hopf_ext1140.csv`, `results/z3_seed3_hopf_rebound23.csv`,
`results/dh4_relax_boundary.csv`.

**Routes wave 29 (ADR-398).** Seed-1 t=1170: H(1170)=-33.559804729, a new
all-time minimum; the old record -29.028971 was crossed at t=1151.6633. Bins
-0.301192..-0.233770, last-3 -0.236442, mean -0.265267; band [-36.5,-33.5)
descent continues hit; 1.63 above the last-3 parent (-35.19), 0.77 above the
mean parent (-34.33); drop from crest 62.7521 (214.96%), H/peak2 -1.1496;
shells 3800/3850/3900: S1 -22.8997/-25.1730/-26.7282, S2
+25.7479/+24.7209/+23.4275, S3 -4.3537/-4.7025/-4.7835, S4
-13.2062/-13.5069/-13.5804, S5 -1.9525/-1.9034/-1.8607, S6
-1.1903/-1.3761/-1.5717, S30+ -9.9835/-9.8394/-9.8790, mid
+2.2362/+1.8690/+1.4163; S1 -3.828, S2 -2.320 drive, mid -0.820 drag;
aux 1170: Z3w 0.997466337 hit, E 937.023 hit (gamma 6.8746e-7), wall 0.5851
hit, d0 0.062966667 miss low by 3.3e-5. Seed-3 ext23 (chunks 1301-1340):
H(402)=-45.127930304; bins -0.405153, -0.406290, -0.388910, last-3 -0.366571,
mean -0.391786; band [-45.5,-42.0) descent continues hit; drop from crest 2
96.0847 (188.56%), H/crest2 -0.8856; aux 402: Z3w 0.994586292 hit, E 1860.884
hit (gamma 8.4713e-7), wall 0.6031 hit, d0ex 0.015267 hit; backbone vs seed 1
at 396/402: dZ3 -0.00019/-0.00018, dE -2.04%/-2.00%, dwall +0.0244/+0.0246;
shells 1300/1320/1340: S1 -22.1447/-22.8864/-23.5449, S2
+8.8242/+8.9851/+8.9433, S3 -24.6611/-25.2969/-25.8880, S4
-9.4947/-10.0754/-10.4752, S5 +5.6428/+5.3299/+5.0235, S6
+1.0720/+1.0546/+1.0798, S30+ -4.3728/-4.8228/-5.2319, mid
+4.7079/+4.8545/+4.9656; S1 -1.400, S3 -1.227, S4 -0.981 drive. Route-2
look-elsewhere audit: 40,019-value formula family; hits at 1s/2s: alpha
19/40, kappa 37/70, delta0 26/50, |a| 89/195, |b| 94/178; null p at 1s/2s
0.34/0.21, 0.31/0.21, 0.32/0.35, 0.92/0.69, 0.16/0.30 (all noise-like); named
z: alpha vs 1/(2sqrt2) -3.8429, kappa vs (1/(2sqrt2))/5 +0.6735, kappa vs
alpha_obs/5 +1.2028, |a| vs 6/sqrt5 -1.6703, |b| vs 0.88/(2sqrt2) +0.0376,
delta0 vs (sqrt2-1)/3 +1.1962; only 2s paired candidate (5/14, 1/14) (null p
0.042; exact version with F0 from r_e gives r_nu 0.612824, -0.396%). Data:
`results/z3_hopf_ext1170.csv`, `results/z3_seed3_hopf_rebound24.csv`,
`results/flavor_doublet_constants.csv`.

**Routes wave 30 (ADR-399).** Seed-1 extended the record to
H(1200)=-40.291452481 (band [-43.0,-40.0) hit at the lower edge; bins
-0.235..-0.202 then -0.226, last-3 -0.251, mean -0.220; drop 238%, H/peak2
-1.3802; S2 -4.027 and S1 -2.846 drive, S30+ +0.464, S5 +0.497, S4 +0.269
offset, mid -0.562 and S3 -0.400 drag; aux all hit). Seed-3 eased to
H(414)=-48.583635309 (band [-50.5,-48.0) hit; bins -0.315, -0.275, -0.282,
last-3 -0.272; drop 195.34%, H/crest2 -0.9534; aux d0ex misses low by
3.3e-5). DH-4 transfer law validated on the late new-record texture: all
seven bands hit; smooth wall/z3w 0.0318/0.9790 reproduced; late quench
0.5851/0.9969; op1 z3w delta_r +0.000932 at g=0.10 (sign flip; K_z3w 0.521
vs 0.570), op1 wall +0.055207 (K_wall 0.998 vs 0.978), op2 grad2 +0.024764
(6.5% below early); K is texture-independent at the 10% level. Dynamical
Z3-breaking spurion: 136 vacua; best score 0.0034577 at c=0, g=1.5, eig
(-0.814,-0.575,-0.078), y_u 1.7357, y_d 0.3613, commutator ratio 0.9199,
all negative; second 0.0268349, median 1.0616; one cell <0.05, two <0.15;
all seven bands hit (new example z3_breaking_mixing_dynamics.rs). N=160
stationarity rerun reproduces chunks 1-3 exactly and continues in the
background. Data: `results/z3_hopf_ext1200.csv`,
`results/z3_seed3_hopf_rebound25.csv`, `results/dh4_spectator_realtexture.csv`,
`results/z3_breaking_mixing_dynamics.csv`, `results/z3_ordering_n160_stat_series.csv`.

**Routes wave 31 (ADR-400).** Seed-1 re-accelerated to H(1230)=-48.759515140
(band [-50.0,-47.0) hit; bins -0.264..-0.295, last-3 -0.292, mean -0.282;
drop 267.03%, H/peak2 -1.6703; S2 -4.977 and S1 -3.228 drive, S30+ +0.719 and
S5 +0.471 offset; aux all hit). Seed-3 eased monotonically to
H(426)=-51.444205617 (band [-53.0,-50.5) hit; bins -0.260, -0.247, -0.226,
last-3 -0.215; drop 200.96%, H/crest2 -1.0096; Z3w misses low by 8.5e-6,
d0ex low by 3.3e-5). DH-4 spread inversion: the texture-coupling route is
closed: the full up-neutrino spread 0.296527 needs g_wall 0.537118 (K_end) or
0.375091 (small-g) (z3w 31.82/19.01), 248-356x the late-texture wall
threshold g_star=0.00151 and 179-256x the DH-3 bound 2.1e-3; at the threshold
the shift is 0.001543 (0.52% of the spread); only a sub-0.7% perturbation
survives. Fine Z3 spurion scan: 121 vacua, best 0.0004567 at (0,2.0), median
0.9215; the c=0 success is generic on the flat orientation manifold (cell
bests 0.1686/0.00601/0.08191/0.06939/0.000457), c!=0 best 0.8037 with none
<0.15. PMNS: corrected scoring (|J| vs |J|) gives best 0.0044368 at (-0.25,1.5)
rank-1 (y_e 4.82e18 eV, unphysical scale), 12/136 <0.05, 24 <0.15, median
0.7880; the CKM-best vacuum gives PMNS 0.1950 (residuals +27%, -26%, -4%,
-23%); no vacuum fits both (<0.15: 0; best joint max 0.1950). The single
spurion orientation does not fit quarks and leptons together. N=160
stationarity run resumed detached (chunk 16, t=8.0 at fold; no plateau).
Data: `results/z3_hopf_ext1230.csv`, `results/z3_seed3_hopf_rebound26.csv`,
`results/dh4_spread_inversion.csv`, `results/z3_breaking_mixing_fine.csv`,
`results/z3_breaking_mixing_pmns.csv`,
`results/z3_ordering_n160_stat_series.csv`.

**Routes wave 32 (ADR-401).** Seed-1 deepened to H(1260)=-57.707601588
(band [-59.0,-56.5) hit; bins -0.269..-0.341, last-3 -0.357, mean -0.298;
drop 297.68%, H/peak2 -1.9768; S1 -4.069 now leads, S2 -3.231, S3 -1.092,
S4 -0.546, mid -0.600 deepen, S30+ +0.592 offsets; aux all hit). Seed-3
descended to H(438)=-54.070885990 (band [-55.5,-53.5) hit; bins -0.208,
-0.206, -0.232, last-3 -0.232, mean -0.219; drop 206.11%, H/crest2 -1.0611;
Z3w/E/wall hit, d0ex falls and misses low by 2.3e-4). Mass-preserving PMNS:
the single Z3 spurion cannot fit the PMNS with the six doublet masses
preserved: best total 0.754146, PMNS part 0.543371 at (0,1.5), y_e=1e-6 eV
(zero), y_nu=0.0374 eV, residuals +51%, -42%, -29%, -15%, charged-lepton
masses untouched; 0 vacua below 0.5 and 1 below 0.8 mass-preserving PMNS
part; medians 3.2499/3.2499. Every unconstrained PMNS fit distorts the
masses (median 2.5e7, min 718); the ADR-400 PMNS-best fit has deviation
3.07e9; the CKM-best vacuum gives mass-preserving PMNS part 3.24997. The
ADR-400 PMNS success was a mass-blind artefact; the single-spurion lepton
route is closed. N=160 detached run at chunk 24 (t=12.0; no plateau).
Data: `results/z3_hopf_ext1260.csv`, `results/z3_seed3_hopf_rebound27.csv`,
`results/z3_pmns_mass_test.csv`, `results/z3_ordering_n160_stat_series.csv`.

**Routes wave 33 (ADR-402).** Seed-1 deepened to H(1290)=-67.735222371
(band [-70.5,-67.5) hit; the first four bins steepened to -0.369 then the
last five eased monotonically to -0.297; last-3 -0.297, mean -0.334; drop
332.03%, H/peak2 -2.3203; S1 -5.487 leads, S2 -4.181, S3/S4 nearly stalled,
S30+ +0.664 offsets; aux all hit). Seed-3 eased to H(450)=-55.855223710
(easing band [-56.0,-54.0) hit; descent-continues missed above by 0.145;
bins -0.175, -0.121, -0.137, last-3 -0.157, mean -0.149; eased past the
easing parent; drop 209.61%, H/crest2 -1.0961; all four aux hit; S4 -0.591
leads, S2 +0.332 offsets). Two-spurion lepton PMNS: 18,496 ordered pairs of
independent charged-lepton/neutrino spurion orientations; best total
0.752509 / PMNS part 0.540156 vs single-spurion 0.754146 / 0.543371 (0.2%
and 0.6% improvement); the best neutrino spurion is the same (0,1.5)
vacuum, residuals +51%, -42%, -28%, -15%; the lepton failure is the
neutrino spurion's shape, not orientation compatibility. 2 of 5
sub-bands missed via the prototype's weaker LM. N=160 detached run at chunk
55 (t=27.5; no plateau). Data: `results/z3_hopf_ext1290.csv`,
`results/z3_seed3_hopf_rebound28.csv`, `results/z3_two_spurion_lepton.csv`,
`results/z3_ordering_n160_stat_series.csv`.

**Routes wave 34 (ADR-403).** N=160 FN+Z3 run completed (chunks 1-90,
t=45) and scored: 16/19 items HIT; 3 MISS (t=40 max_bond 0.9397 vs
[0.45,0.75]; t=45 max_bond 1.6046 vs [0.50,1.10]; t=45 full-band H 0.6759 vs
[0.85,0.99]); chunks 1-60 reproduce the registered series exactly; no plateau
(max plateau run 0); non-stationary at t=40..45; max_bond crosses 0.5 at
chunk 69 t=34.5; topology min_pre_norm 1.0. Resolved low-pass Hopf charge
(hopf_charge_lowpass on field_60/field_90): unit charge INTACT through t=45:
t=30 kc=4..64 all 1.000000 (full-band 0.995327); t=45 kc=4 0.999999, kc=6..24
1.000000, kc=32 0.999998, kc=48 0.999964, kc=64 0.998515, full-band 0.675935:
7/8 bands HIT, band (d) MISS above (charge survives even at kc=64); the
full-band decay is the top band beyond kc=64. Seed-1 deepened to
H(1320)=-76.375382550 (easing band [-78.5,-75.5) hit; bins -0.308..-0.331..
-0.234, last-3 -0.240, mean -0.288; drop 361.63%, H/peak2 -2.6163; S1 -5.367,
S2 -4.096 with S2 collapsing toward zero, S3 +0.602 positive, S30+ +0.269
offsets, mid -0.402; Z3w/E hit, wall misses low by 1e-4, d0 low by 3.3e-5).
Seed-3 slowly descended to H(462)=-57.143604793 (slow-descent band
[-58.0,-56.5) hit; bins -0.096, -0.091, -0.115, last-3 -0.126, mean -0.107;
drop 212.14%, H/crest2 -1.1214; S1 turned positive +0.345, S4 -0.561 sole
large driver, S30+ -0.504; Z3w/wall/d0ex hit, E misses low by 2.5). Data:
`results/z3_ordering_n160_final_summary.csv`,
`results/z3_ordering_n160_lowpass.csv`, `results/z3_hopf_ext1320.csv`,
`results/z3_seed3_hopf_rebound29.csv`.

**Routes wave 35 (ADR-404).** N=160 stationarity is resolved-carried: with
field and tangential force low-passed at kc=48, E48/E_full = 1.0000-1.0022
(99.8-100% of energy resolved), |Z3_48-Z3_full| <= 3.5e-5, force_48/force_full
= 0.9997-0.9775, drift_48 = 0.0318-0.0243 per unit t (within 2.1% of the
full-band drift), bond48(45)=0.416; force_48(45)=1.536e-3 and drift_48(45)
=0.0243, 15-24x the plateau thresholds: the ADR-403 no-plateau verdict is
resolution-robust. c=0 lepton manifold closed in the continuum: best total
0.332279 (PMNS part 0.262245, y_e->0, y_nu=0.0314 eV, eig -0.510, 0.062,
0.858; residuals +6.9%, -50.4%, +1.5%, -5.9% | 0,0,0 | 0, -3.4%, +26.2%;
CKM score 0.667; 35/48 starts < 0.35; 5/6 bands hit). Structural obstruction:
the c=0 manifold has a constant F-basis diagonal (Phi_F = tI + H) while the
exact target T = U diag(m_nu) U^dag - diag(m_nu) has diag spread 0.046248 eV
(vs m3-m2 0.0416), row-norm ratio 14.5679, TrT3 -0.105924. Quartic anisotropy
|Tr(Phi^2 P)|^2 (equal F-basis row norms) is even farther: best 0.9158,
median 3.2493, 0 below 0.15 (48/48 converge; constraints <= 1.6e-10; all
bands hit). Seed-1 deepened to H(1350)=-83.807746503 (band [-85.0,-82.0) hit;
bins -0.246..-0.264..-0.233, last-3 -0.225, mean -0.248; drop 387.09%,
H/peak2 -2.8709; S1 -5.549 sole large driver, mid -1.031 second, S30+/S6/S3
offset; Z3w/E/wall/d0 hit). Seed-3 stalled at H(474)=-57.921979299 (registered
near-turn band hit; ADR-403 seed-3 parents erratum recorded; corrected
reading: on the easing parent -57.98, a stall; bins -0.082, -0.039, -0.055;
drop 213.67%; S4 -0.860 largest negative, S1 +0.804, S2 +0.551 offset).
Data: `results/z3_ordering_n160_resolved.csv`, `results/z3_manifold_wide.csv`,
`results/z3_hopf_ext1350.csv`, `results/z3_seed3_hopf_rebound30.csv`.

**Routes wave 36 (ADR-405).** A free Hermitian spurion (Tr Phi^2 = 1, no
anisotropy) fits the mass-preserving lepton PMNS exactly: total 0.000000000
(max residual 1.6e-7), y_nu = 0.046247 eV, y_e at its start value (flat
direction, y_e << m_e), eigenvalues (-0.740073, 0.071342, 0.668731) = the
exact target Ts; 168/200 starts reach < 1e-3. Joint CKM+lepton fit: total
0.026730571 (CKM 0.005553, lepton 0.021178; J_PMNS -26.9%, the rest <= 4.7%).
Target Ts invariants: Tr Ts^3 -0.105924, |Tr(Ts P)| 0.874283,
|Tr(Ts^2 P)| 0.452929; tangent gradients against the three natural Z3 terms
have singular values 0.748, 0.948, 1.242 (rank 3) -> no (a, g, h) makes Ts a
critical point. The lepton no-gos of ADR-400/401/402/404 are orientation
selection, not framework. Seed-1 eased into the strong-easing regime:
H(1380)=-88.418684595 (strong-easing band [-89.5,-86.5) hit; bins
-0.206..-0.124, last-3 -0.105, mean -0.154; drop 402.88%, H/peak2 -3.0288;
S1 -3.415 largest single negative, mid -0.679, S3 -0.502; Z3w misses low by
8e-6, E/wall/d0 hit). Seed-3 re-steepened then eased: H(486)=-59.395609290
(slow-descent band [-59.8,-58.3) hit; bins -0.117, -0.152, -0.141, last-3
-0.081; drop 216.56%, H/crest2 -1.1656; all four aux hit). Data:
`results/z3_free_spurion.csv`, `results/z3_hopf_ext1380.csv`,
`results/z3_seed3_hopf_rebound31.csv`.

**Routes wave 37 (ADR-406).** A degree-4 Z3-invariant trace-ring potential
with the PMNS spurion Ts as a strict local minimum exists: generators L1 =
Tr Phi, L2/L3 = Re/Im Tr(Phi P), x1..x3 = |(Phi_F)_01|^2, |(Phi_F)_02|^2,
|(Phi_F)_12|^2, u+iv = (Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02); 78 monomials
of degree <= 4; gradient matrix at Ts rank 7, kernel 71; all invariants
exactly invariant under the U(1)^2 torus of F-basis diagonal phase rotations.
The recorded a (||a|| = 1) gives Vtotal(Ts) = -0.401926539, ||grad|| =
6.8e-12, Hessian 2 torus zeros + 7 positive (min 0.097359, max 3.024508);
flow returns to the torus orbit (gen dist 3.5e-11); quartic growth at R=20
>= 3.8e4; 7/7 bands HIT. Non-unique (71-dim family), local only (a deeper
minimum at V = -0.50119 exists). Seed-1 eased into the strong-easing band:
H(1410)=-90.534095145 (band [-91.0,-88.0) hit; descent-continues missed above
by 0.47; bins -0.103..-0.0423, last-3 -0.0292, mean -0.0705; drop 410.13%,
H/peak2 -3.1013; Z3w/E/wall/d0 hit). Seed-3 resumed descent:
H(498)=-60.904660963 (descent band [-61.2,-59.6) hit; bins -0.113, -0.143,
-0.134, last-3 -0.117, mean -0.126; drop 219.52%, H/crest2 -1.1952; all aux
hit). Data: `results/z3_invariant_potential.csv`,
`examples/z3_potential_coeffs.txt`, `results/z3_hopf_ext1410.csv`,
`results/z3_seed3_hopf_rebound32.csv`.

**Routes wave 38 (ADR-407).** A 12-term sparse degree-4 Z3-invariant
trace-ring potential has Ts as a strict local minimum: support [7, 8, 14, 19,
25, 37, 51, 62, 69, 72, 74, 77] (L2L3, L3L3, L1L1L3, L2L2L3, L2x1, L1L1L2L3,
L1L2x1, L2L3x3, x2x2, L1u, L2u, L3v) with lmin 0.001492965, transverse
eigenvalues 0.001493..2.287602, full Hessian 2 torus zeros + 7 positive,
FD gradient 3.4e-10, Vtotal(Ts) -0.251426485, growth R=20 >= 2.2e4. No PD
support found for k<=11 (4000 random supports each). Seed-1 turned a corner:
H(1440)=-90.819121732 (decelerating-descent band [-92.5,-90.5) hit; local min
-90.61574 at t=1416.47, local max -90.54789 at t=1425.06, then renewed
descent; bins -0.016..+0.012..-0.023, last-3 -0.0141, mean -0.0095; new
all-time minimum; drop 411.11%, H/peak2 -3.1111; aux hit). Seed-3 nearly
stalled: H(510)=-61.228981132 (strong-easing band [-61.6,-60.5) hit;
steady-descent missed above by 0.37; local min -61.13636 at t=504.27, local
max -61.11980 at t=506.20; bins -0.056, -0.012, -0.003, last-3 -0.032; new
all-time minimum; drop 220.16%; Z3w/E/wall hit, d0ex miss high by 6.7e-5).
Data: `results/z3_sparse_potential.csv`, `results/z3_hopf_ext1440.csv`,
`results/z3_seed3_hopf_rebound33.csv`.

**Routes wave 39 (ADR-408).** Degree 3 is the minimal degree for a trace-ring
potential with Ts as strict local minimum. Degree <= 2 (12 monomials): gradient
rank 6, transverse lmin6 <= 0 (20000 samples, best 1e-9) -> impossible.
Degree <= 3 (33 monomials): rank 7, kernel 26; recorded fixture b gives
Vtotal(Ts) = -0.339469750, grad 1.2e-10, full 9x9 Hessian 2 torus zeros + 7
positive (min 0.041852, max 2.331284; transverse 0.041852..0.477931; radial
2.307037), growth R=20 >= 3.9e4; random cubic kernel samples reach lmin6
0.0163 and total lmin7 0.0162. The radial term Hessian 2 u u^T is essential
(Vpoly-only has -0.08514). Seed-1 rebounded after a new record minimum:
H(1470)=-90.617810236 (easing-to-a-stall band [-91.0,-90.0) hit; local min
-90.836397 at t=1443.29, local max -90.565444 at t=1463.73, then renewed
descent; bins -0.005..+0.023..-0.004, last-3 -0.0138, mean +0.0067; drop
410.42%; S1 -1.817 only large negative, S3 +0.608, S30+ +0.572, S4 +0.492
offset; Z3w/E/wall hit, d0 misses low by 3.3e-5). Seed-3 turned up sharply
after a new record minimum: H(522)=-59.720290948 (rebound band >-59.9 hit;
local min -61.243147 at t=511.2, then +1.509 rise; bins +0.028, +0.121,
+0.177, last-3 +0.198, mean +0.126; drop 217.20%; S3 +1.041, S2 +1.002 drive,
S30+ -0.306, mid -0.288 drag; all aux hit). Data:
`results/z3_cubic_potential.csv`, `results/z3_hopf_ext1470.csv`,
`results/z3_seed3_hopf_rebound34.csv`, `examples/z3_cubic_coeffs.txt`.

**Routes wave 40 (ADR-409).** The joint CKM+lepton optimal spurion orientation
u_j (joint total 0.026730570 = CKM 0.005552567 + lepton 0.021178004; |J_PMNS|
27% low) is a strict local minimum of a degree-3 Z3-invariant trace-ring
potential: 33 monomials, recorded b, grad 7.9e-11, full 9x9 Hessian 2 torus
zeros + 7 positive (min 0.027320, max 2.335639), radial 2.276622, Vtotal(u_j)
-0.320403775, growth R=20 >= 3.76e4; G3 rank 7 at u_j (sv 3.608646..0.059899);
random kernel samples best lmin7 0.009442. Sparse cubic potential: search
k=5..12 none (best <= 3.1e-7), k=13 0.003603; drop/swap hill-climb reaches 9
terms [3,6,7,9,20,27,29,31,32] = L1L1, L2L2, L2L3, x1, L2L3L3, L2x3, L3x2, u, v
with lmin7 0.004756830 (drop-only 10 terms 0.0311); verify 2 zeros + 7
positive (min 0.004757, max 2.549970), Vtotal -0.261713723; growth R=20 >=
3.95e4. Seed-1 deepened monotonically to H(1500)=-91.760977379
(descent-continues band [-92.3,-90.8) hit; crossed the old record -90.836397
at t=1476.3; bins -0.030..-0.046..-0.043, last-3 -0.0474, mean -0.0381; drop
414.33%; S2 -1.094 now the largest negative driver, S4 +0.375, S30+ +0.275
offset, S5 -0.345, mid -0.316 drag; Z3w/E/d0 hit, wall misses low by 1e-4).
Seed-3 rebounded to H(534)=-57.865280651 (rebound-continues band [-58.0,-56.5)
hit; bins +0.182, +0.165, +0.123, last-3 +0.140, mean +0.155; drop 213.56%;
S2 +1.430 and S3 +1.145 drive, S30+ -0.299 and mid -0.442 drag; E/wall/d0ex
hit, Z3w misses low by 1.7e-6). Data: `results/z3_joint_cubic.csv`,
`results/z3_cubic_sparse.csv`, `results/z3_hopf_ext1500.csv`,
`results/z3_seed3_hopf_rebound35.csv`, `examples/z3_joint_cubic_fixture.txt`.

**Routes wave 41 (ADR-410).** A 10-term sparse cubic trace-ring potential has
the joint CKM+lepton optimal orientation u_j as a strict local minimum: search
k=5..11 none (best <= 2.2e-8), k=12 first hit 0.002016; drop/swap reduction
reaches support [4, 6, 7, 9, 10, 13, 20, 27, 31, 32] = L1L2, L2L2, L2L3, x1,
x2, L1L1L2, L2L3L3, L2x3, u, v, lmin7 0.011736256 (the numpy prototype found
the sibling support with 16 instead of 4); full 9x9 Hessian 2 torus zeros + 7
positive (0.011736..2.252975), Vtotal(u_j) -0.263064570, growth R=20 >= 3.96e4.
Landscape of the recorded Ts cubic: 200 xorshift flows (3000 steps, lr 0.05):
192 within 1e-4 of V(Ts), 199 within 1e-3, 0 deeper, 163 within generator
distance 1e-3, 190 within 1e-2; 8 outliers all still descending at the cap
(gap 1.1e-3..6.7e-3); min V = -0.339469750 (no deeper minimum). Seed-1
accelerated to H(1530)=-94.678549413 (re-acceleration band [-95.2,-93.8) hit;
bins -0.056..-0.128, last-3 -0.1401, mean -0.0973; drop 424.33%, H/peak2
-3.2433; S2 -1.518 largest negative, S3 -0.585, mid -0.364, S1 -0.272, S30+
-0.204; aux hit: Z3w +0.000020830, E 759.153, gamma 6.0160e-7, wall 0.5881,
d0 0.074267). Seed-3 accelerated to H(546)=-54.729648342 (accelerating-rebound
band [-55.5,-54.0) hit; bins +0.180, +0.237, +0.286, last-3 +0.3589, mean
+0.2613; drop 207.40%, H/crest2 -1.0740; S2 +1.591, S3 +1.411, S1 +0.358,
S4 +0.318 drive; all four aux hit). Data: `results/z3_joint_cubic_sparse.csv`,
`results/z3_cubic_landscape.csv`, `results/z3_hopf_ext1530.csv`,
`results/z3_seed3_hopf_rebound36.csv`.

**Routes wave 42 (ADR-411).** Globality audit of the four recorded cubic
potentials. 33-term joint u_j cubic: u_j is local only: 168/200 random flows
reach deeper minima (V = -1.005591 n=104, V = -0.988971 n=64; ~3.1x deeper
than V(u_j) = -0.3204), u_j basin 32/200 (all still descending at the cap).
Sparse 9-term Ts: deeper minimum V = -0.472347 at 101/200 flows (Ts region
99/200). Sparse 10-term u_j: deeper minimum V = -0.508025 at 98/200 flows
(u_j region 102/200). Only the 33-term Ts cubic (ADR-410) has its target as
the global minimum in the sampled flows; parsimony and the joint-orientation
potential cost globality. Seed-1 accelerated to H(1560)=-98.424321022
(re-acceleration-continues band [-100.5,-97.5) hit; bins -0.141..-0.124,
last-3 -0.1231, mean -0.1249; drop 437.16%, H/peak2 -3.3716; S1 -1.863,
S3 -0.996, S2 -0.881 drive, S4 +0.183, S5 +0.163 offset; all four aux hit).
Seed-3 accelerated to H(558)=-49.648327607 (accelerating-rebound band
[-50.0,-48.5) hit; strong-rebound missed above by 0.352; bins +0.403, +0.434,
+0.441, last-3 +0.4217, mean +0.4234; drop 197.43%, H/crest2 -0.9743; S2
+1.870, S1 +1.272, S3 +1.135, S4 +0.585; E/wall/d0ex hit, Z3w misses low by
3.3e-6). Data: `results/z3_joint_landscape.csv`,
`results/z3_sparse_landscape.csv`, `results/z3_hopf_ext1560.csv`,
`results/z3_seed3_hopf_rebound37.csv`.

**Routes wave 43 (ADR-412).** Global-minimum cubic at the joint orientation
u_j. The ADR-411 iterative lift candidate b (examples/z3_joint_global_coeffs.txt,
||b|| = 1, 33-term support) has Vtotal(u_j) = -0.401352713 and u_j as its
global minimum in 3 x 200 flows (0 deeper / 600): 430/600 starts within 1e-4
of V(u_j), 73/600 at a shallow secondary minimum V = -0.382054 (4.8% above,
all converged), 97/600 still slowly descending in the u_j basin at the cap;
the two flat directions are the structural U(1)^2 rephasing torus. Both
optimal orientations now have an explicit 33-term cubic whose sampled-flow
global minimum is the target (Ts: ADR-408/410). Seed-1 eased to
H(1590)=-101.374102138 (easing band [-101.5,-99.0) hit; all other bands
missed; bins -0.124..-0.067, last-3 -0.0502, mean -0.0983; drop 447.26%,
H/peak2 -3.4726; S1 -2.887 the only large driver, S3 -0.191, S4 +0.124,
S30+ +0.216 offset; all four aux hit). Seed-3 rebound decelerated to
H(570)=-44.893364248 (rebound-continues band [-45.5,-43.8) hit; bins +0.421,
+0.392, +0.373, last-3 +0.3962; drop 188.10%, H/crest2 -0.8810; S2 +1.597,
S1 +1.381 lead, S3 +0.717, S4 +0.407; E/wall/d0ex hit, Z3w hit, last-6 gamma
8.9079e-7 just above the 7.8-8.8e-7 guide). Data: `results/z3_joint_global.csv`,
`results/z3_hopf_ext1590.csv`, `results/z3_seed3_hopf_rebound38.csv`.

**Routes wave 44 (ADR-413).** Robustness of the u_j global cubic under a 10x
flow budget and sparse lifts. Long budget (ITERS 30000): the 475 stragglers of
the three ADR-412 seeds all converge within 1e-4 of V(u_j) (0 deeper); fresh
seeds f1 0x3333 and f2 0x4444 give 167 and 179 within 1e-4 (secondary cluster
-0.382054 n=33/21), 0 deeper. All 1000 long-budget flows: 873/1000 within 1e-4
of V(u_j) = -0.401352713, 127/1000 at the shallow minimum -0.382054, 0 deeper.
That minimum is a Z3-symmetric (circulant) point (x1=x2=x3=0, hol=0; the
U(1)^2 torus orbit collapses) with 8 positive constrained tangential
eigenvalues (0.130149..2.702429): a strict local minimum on the sphere. Sparse
lifts: the recorded 9-term Ts support admits no PD critical point at u_j (best
lmin7 0.000000), the recorded 10-term u_j support fails the lift at round 1
(round-0 candidate has 116/200 deeper flows); three sparse cubic candidates
with u_j as sampled-flow global minimum are recorded at support sizes 14, 15
and 16 (V(u_j) = -0.522246003, -0.501897218, -0.677477424; Hessian 0/2/7;
0 deeper in 600 flows each). Seed-1 reached H(1620)=-103.864690370
(steady-descent band [-105.0,-102.5) hit; bins -0.0515..-0.1063, last-3
-0.1039, mean -0.0830; drop 455.80%; all four aux hit). Seed-3 decelerated to
H(582)=-40.714013572 (rebound-continues band [-41.2,-39.4) hit; bins +0.3923,
+0.3576, +0.3208, last-3 +0.3128; drop 179.90%; aux hit). Data:
`results/z3_global_robust.csv`, `results/z3_sparse_lift.csv`,
`results/z3_hopf_ext1620.csv`, `results/z3_seed3_hopf_rebound39.csv`.

**Routes wave 45 (ADR-414).** Minimum sparse support at u_j. Six new sparse
cubic lifts with u_j as sampled-flow global minimum at support sizes 11 (k11),
12 (k12a, k12b, k12c) and 13 (k13a, k13b); all have Hessian 0 negative / 2
structural zeros / 7 positive and 0 deeper in 600 flows each (V(u_j) from
-0.761643307 to -0.492289272; k11 and k12b have a competing minimum at
positive V, +0.088138 and +0.047343). Survey (3000 supports x 512 directions
per k): 0 PD supports at k=8..10 (9000 supports), 8/9/33 at k=11/12/13; the
prototype (same design) found 4/17/20 PD supports and lifts on 1/4, 3/17 and
2/20 of them. Over sampled supports the smallest sparse cubic potential with
u_j as sampled-flow global minimum has 11 terms; sparse lifts now span 11..16.
Seed-1 eased to H(1650)=-105.233896108 after a local minimum at t=1645.93
(H=-105.246553473, new record) and a turn up (easing band [-105.5,-103.0) hit;
drop 460.49%; Z3w/E/d0 hit, wall 0.5889 misses high by 0.0003). Seed-3
rebound re-accelerated to H(594)=-36.550096533 (rebound-continues band
[-38.0,-36.2) hit; bins +0.3246, +0.3336, +0.3517, last-3 +0.3829; drop
171.73%; all four aux hit). Data: `results/z3_min_support.csv`,
`results/z3_hopf_ext1650.csv`, `results/z3_seed3_hopf_rebound40.csv`.

**Routes wave 46 (ADR-415).** Sparse cubic lifts at the leptonic orientation
Ts. Four candidates at effective support sizes 10, 11, 12 and 13 (ts10 V(Ts)
= -0.750847514, ts11 -0.773062396, ts12 -0.775323406, ts13 -0.352494284;
Hessian 0 negative / 2 structural zeros / 7 positive; 0 deeper in 600 flows
each; margins positive against 23 representatives). The recorded 9-term ts9
support family at Ts (dim 3, 12421/400000 PD, best lmin7 0.004959, best PD
margin -0.005557) and the degenerate 9-term family from the nominal k=10
support [5,7,13,19,21,26,27,28,31,32] (effective support
[7,13,19,21,26,27,28,31,32], dim 3, best PD margin -0.017233) do not lift.
The Ts survey (3000 supports x 512 directions for k<=13, 1000 for k>=14)
finds 0 PD supports at k=8..10, degenerate PD supports from k=11 (min
effective size 10) and PD supports at k=12..16; forced-zero coordinates mean
a nominal support size can overstate the effective support - three of the
four lifts came from degenerate nominal supports. Both optimal orientations
now have explicit sparse cubic potentials with their target as sampled-flow
global minimum: u_j at 11..16 terms (ADR-413/414), Ts at 10..13 terms.
Seed-1 turned up without a new record to H(1680)=-104.948797408 (flat-stall
band [-106.0,-104.5) hit; local max t=1655.33 H=-105.216517, local min
t=1659.61 H=-105.223355; bins +0.0043..+0.0234, last-3 +0.0216, mean +0.0095;
drop 459.51%; all four aux hit, gamma 6.5502e-7 above the 5.4-6.4e-7 guide).
Seed-3 rebound held pace to H(606)=-31.890131155 (rebound-continues band
[-33.6,-31.8) hit by 0.090; bins +0.3933, +0.3536, +0.3786, last-3 +0.4288;
drop 162.58%; all four aux hit). Data: `results/z3_ts_sparse_lift.csv`,
`results/z3_hopf_ext1680.csv`, `results/z3_seed3_hopf_rebound41.csv`.

**Routes wave 47 (ADR-416).** u_j under effective-support bookkeeping. The
Rust survey (3000 supports x 512 directions for k<=13, 1000 for k>=14) finds
no PD support at k=8..10 (k=10 best lmin7 0.000014) and no degenerate PD
support at any k=8..16 (18000 supports), unlike Ts. The first 10-term PD
support at u_j, UJ10 = [7,9,14,16,19,20,29,30,31,32] (non-degenerate, family
dim 3; found in a separate numpy survey, 1 of 12800 sampled k=10 supports),
has 46/200000 PD directions with positive margin against the 4 ADR-412
representatives, but its best candidate (V(u_j) = -0.265432113, lmin7
0.000393, margins 0.0016..0.153) flows to deeper minima (114/121/120 of 200
endpoints; new deep minima V = -1.254074 and -0.567791), and after adding
those two endpoints the 6-rep scan finds n_ok = 0 (best PD margin -0.740409).
The minimum sparse lift at u_j therefore stays 11 terms; Ts stays at 10.
Seed-1 resumed its descent to H(1710)=-106.917396006 (descent-resumes band
[-108.0,-106.0) hit; local max at t=1681.69 H=-104.931133 then bins to
-0.0890; last-3 -0.0704, mean -0.0656; a new all-time record by 1.671 over
-105.246553; drop 466.25%; all four aux hit: Z3w 0.998049764, E 701.418, gamma
6.8148e-7, wall 0.5902, d0 0.078267). Seed-3 rebound accelerated to
H(618)=-25.393584190 (accelerating-rebound band [-26.0,-24.0) hit; bins
+0.4541, +0.5305, +0.5988, last-3 +0.5989; drop 149.83%; all four aux hit).
Data: `results/z3_uj_survey_eff.csv`, `results/z3_hopf_ext1710.csv`,
`results/z3_seed3_hopf_rebound42.csv`.

**Routes wave 48 (ADR-417).** One-term support reductions of the recorded
sparse lifts. Dropping one monomial from a recorded lift and lifting on the
drop support: the two smallest lifts are one-term irreducible (u_j k11's 11
drop supports and Ts ts10's 10 drop supports are 3-dim families with no PD
direction, best lmin7 0, despite unrestricted margins up to +0.4447/+0.0254);
every larger lift (u_j k12a..k16, Ts ts11..ts13) has 2..9 drop supports with
PD directions and positive margins, and the prototype lift on them gives 41
one-term reductions (33 at u_j: effective sizes 11 (4), 12 (8), 13 (7), 14 (6),
15 (8); 8 at Ts: 10 (2), 11 (5), 12 (1)). The six minimum-size reductions are
recorded and flow-verified (0 deeper in 600 flows each): u_j 11-term k12a_d18
(-0.409564966), k12b_d18 (-0.715669838, competing min +0.047133), k12c_d25
(-0.598096855), k12c_d28 (-0.604419701); Ts 10-term ts11_d9 (-0.328143309),
ts11_d28 (-0.300203158). Minimum sparse support unchanged: 11 (u_j), 10 (Ts).
Seed-1 eased to a local minimum at t=1726.62 (H=-107.460823771, new record by
0.543) then turned up to H(1740)=-107.051495540 (easing band [-108.5,-106.5)
hit; bins -0.057..+0.041; last-3 +0.0474; drop 466.71%; all four aux hit).
Seed-3 rebound held pace to H(630)=-18.743361899 (rebound-continues band
[-20.4,-18.4) hit; bins +0.5717, +0.5379, +0.5450, last-3 +0.5593; drop
136.78%; all four aux hit). Data: `results/z3_drop_reduce.csv`,
`results/z3_hopf_ext1740.csv`, `results/z3_seed3_hopf_rebound43.csv`.

**Routes wave 49 (ADR-418).** Second-generation drop scan. Drops of the 41
first-generation reductions give 140 second-generation reductions in the
prototype (522 drop supports scanned: 140 GLOBAL, 323 no PD, 20 PD without
positive margin, 34 no PD+margin, 5 exhausted): 132 at u_j (effective sizes
11 (16), 12 (28), 13 (29), 14 (59)) and 8 at Ts (10). The 24 minimum-size ones
(16 u_j 11-term, 8 Ts 10-term) are two-term reductions of the recorded lifts;
all verified (||G b|| <= 3.4e-11, Hessian 0/2/7, margins positive, 0 deeper in
600 flows each). The four 11-term u_j reductions (k12a_d18, k12b_d18, k12c_d25,
k12c_d28) are one-term irreducible: all 44 of their drop supports have no PD
direction (best lmin7 0; unrestricted margins 0.166..0.767). At Ts two drops of
the 10-term reductions have 9-term PD directions with positive margins
(ts11_d9 drop 2: n_pd 78/8192, best lmin7 0.001729, best PD margin 0.003654;
ts11_d28 drop 2: n_pd 146, 0.002760, 0.005329) but fail to lift: four 9-term
PD families known at Ts (ts9, eff9, these two), none liftable. Minimum sparse
support stays 11 (u_j) / 10 (Ts). Seed-1 rebound accelerated to
H(1770)=-104.072507082 (accelerating-rebound band [-104.5,-101.5) hit; bins
+0.0537..+0.1267, last-3 +0.1322, mean +0.0993; no new record; drop 456.51%;
all four aux hit). Seed-3 rebound decelerated to H(642)=-12.870696740
(rebound-continues band [-12.9,-11.1) hit by 0.029; bins +0.5441, +0.4933,
+0.4698, last-3 +0.4404; drop 125.26%; all four aux hit). Data:
`results/z3_drop2.csv`, `results/z3_hopf_ext1770.csv`,
`results/z3_seed3_hopf_rebound44.csv`.

**Routes wave 50 (ADR-419).** Third-generation drop scan. Drops of the 24
minimum-size second-generation reductions (16 u_j 11-term, 8 Ts 10-term; 256
drop supports): 0 GLOBAL lifts in the prototype; 10 drops have PD directions
with positive margins, all at u_j and all at drop 2 of the ten k13a_*
reductions, giving five distinct 10-term supports
[3,7,8,19,22,25,26,27,31,32], [3,7,8,9,19,22,26,27,31,32],
[3,4,7,8,19,25,26,27,31,32], [3,4,7,8,19,22,26,27,31,32],
[3,4,7,8,9,19,26,27,31,32] (Rust best PD margins 0.075..0.148; prototype
n_pd up to 7953), all failing at round 1. The six k13b_* u_j reductions are
one-term irreducible (66 drops, n_pd 0) and the eight Ts reductions have no
PD drop (80 drops, n_pd 0). Six 10-term PD supports are now known at u_j
(UJ10 + these five) and four 9-term PD families at Ts, none liftable; the
minimum sparse support stays 11 (u_j) / 10 (Ts) and the reduction lattice is
saturated (41/164, 140/522, 0/256). Seed-1 rebound decelerated to
H(1800)=-101.709762071 (rebound-continues band [-103.5,-101.0) hit; bins
+0.1344..+0.0205, last-3 +0.0215, mean +0.0788; no new record; drop 448.41%;
all four aux hit). Seed-3 rebound held pace to H(654)=-7.465960128
(rebound-continues band [-8.9,-7.1) hit; bins +0.4498, +0.4750, +0.4522,
last-3 +0.4242; drop 114.65%; E misses low by 0.361). Data:
`results/z3_drop3.csv`, `results/z3_hopf_ext1800.csv`,
`results/z3_seed3_hopf_rebound45.csv`.

**Routes wave 51 (ADR-420).** Candidate-choice flow scan of the frontier.
Twelve positive-definite families at u_j and Ts (6 u_j 10-term, 4 Ts 9-term,
2 controls) and 120 candidates (12 per family: 6 top by margin + 6 quantiles;
ts9 and eff9 have no PD positive-margin direction and contribute none): all 96
candidates of the 8 frontier families with candidates have 114..188 deeper
endpoints of 200 (min V -1.254..-0.276), while the controls contain 23 clean
candidates of 24 (ctl_k11 11/12, ctl_ts10 12/12). No candidate-choice lift:
the failure at the positive-definite frontier is a property of the family, not
of the sampled candidate; minimum sparse support stays 11 (u_j) / 10 (Ts).
Seed-1 rebound re-accelerated to H(1830)=-100.299702081 (rebound-continues
band [-100.8,-99.0) hit; bins +0.0291..+0.0596, last-3 +0.0591, mean +0.0470;
no new record; drop 443.58%; all four aux hit). Seed-3 rebound decelerated
but held to H(666)=-3.157943909 (rebound-continues band [-3.7,-1.9) hit; bins
+0.4015, +0.3691, +0.3467, last-3 +0.3111; drop 106.20%; all four aux hit).
Data: `results/z3_frontier_flow.csv`, `results/z3_hopf_ext1830.csv`,
`results/z3_seed3_hopf_rebound46.csv`.

**Routes wave 52 (ADR-421).** Constrained margin optimisation over the
positive-definite cone with accumulated representatives. Twelve families at
u_j and Ts (6 u_j 10-term, 4 Ts 9-term, 2 controls): both controls lift at
round 0 (ctl_k11 margin 0.444564, ctl_ts10 0.025409, n_deeper 0), while all 8
frontier families with a positive-margin PD direction fail round 0 (113..180
deeper endpoints of 200, min V -1.254..-0.295) and turn no_positive_margin at
round 1 (margins -0.738..-0.0017; reps added 2 each u_j family, 20 ts9a, 14
ts9b); ts9 and eff9 are no_positive_margin at round 0 (margins -0.004113,
-0.013125). No lift at the frontier under any of the three tested protocols;
minimum sparse support stays 11 (u_j) / 10 (Ts). Seed-1 rebound decelerated to
H(1860)=-98.782936241 (rebound-continues band [-99.5,-98.0) hit; bins
+0.0586..+0.0621 then down to +0.0259, last-3 +0.0166, mean +0.0506; no new
record; drop 438.39%; all four aux hit). Seed-3 rebound crossed zero at
t=677.4464 and reached H(678)=+0.161620747 (rebound-continues band
[-1.5,+0.2) hit; bins +0.2757, +0.2637, +0.2759, last-3 +0.2914; drop 99.68%
of crest 2; all four aux hit; backbone vs seed 1 at 672/678 dZ3 -0.00016/
-0.00017, dE -5.92%/-5.85%, dwall +0.0452/+0.0456, dd0 -0.034500/-0.034300).
Data: `results/z3_frontier_opt.csv`, `results/z3_hopf_ext1860.csv`,
`results/z3_seed3_hopf_rebound47.csv`.

**Routes wave 53 (ADR-422).** Exact interval branch-and-bound certificate at
the positive-definite frontier: with K(z) = W^T H(z) W (7x7 quotient by the
common kernel of H0 and the family Hessians) and outward interval enclosures
over the six cube-map faces of the critical sphere, all 10 frontier families
with their final accumulated representatives are certified (1348 boxes, 0
leaf, 0 counterexample; 22..290 boxes per family): no positive-margin
positive-definite direction exists against the accumulated representatives.
Both controls remain positive checks (round-0 optimiser witnesses margin
0.444564 / 0.025409). Together with ADR-421 the minimum sparse support stays
11 (u_j) / 10 (Ts). Seed-1 decelerated to a near-stall then re-accelerated to
H(1890)=-98.240633112 (stall/oscillation band [-99.5,-98.0) hit; bins
+0.0118..+0.0042 then +0.0312..+0.0272, last-3 +0.0278, mean +0.0181; no new
record; drop 436.53%; all four aux hit; parenthetical gamma band missed as
gamma rose to 6.46e-7). Seed-3 accelerated to H(690)=+3.920548950
(re-acceleration band [+3.2,+4.5) hit; bins +0.2959, +0.3152, +0.3245,
last-3 +0.3208; drop 92.31% of crest 2; all four aux and gamma hit; backbone
vs seed 1 at 684/690 dZ3 -0.00018/-0.00019, dE -5.80%/-5.76%, dwall
+0.0460/+0.0461, dd0 -0.034300/-0.034100). Data:
`results/z3_frontier_cert.csv`, `results/z3_hopf_ext1890.csv`,
`results/z3_seed3_hopf_rebound48.csv`.

**Routes wave 54 (ADR-423).** Chain-only wave. Seed-1 decelerated to a trough
bin +0.013523 (1908.3-1911.3) then revived to H(1920)=-97.577498184
(rebound-continues band [-98.0,-96.0) hit; last-3 +0.0315, mean +0.0221; no
new record, 9.883 above -107.460823771; drop 434.26%; all four aux and gamma
band hit; S4 +0.429 is now the largest driver). Seed-3 decelerated slightly to
H(702)=+7.321830019 (re-acceleration band [+7.0,+8.5) hit; bins +0.3031,
+0.2803, +0.2792, last-3 +0.2666, mean +0.2834; drop 85.63% of crest 2; S2
+1.525 still the largest driver; Z3w, E, wall aux hit; d0ex 0.015267 and gamma
6.73e-7 miss their pre-registered bands; backbone vs seed 1 at 696/702:
dZ3 -0.00019, dE -5.74%/-5.71%, dwall +0.0467/+0.0474, dd0 -0.034000).
Data: `results/z3_hopf_ext1920.csv`, `results/z3_seed3_hopf_rebound49.csv`.

**Routes wave 55 (ADR-424).** Chain-only wave. Seed-1 rebound accelerated
bin by bin from +0.0201 (1923.3-1926.3) to +0.0735 (1944.3-1947.3) and reached
H(1950)=-96.169041026 (rebound-continues band [-98.0,-96.0) hit; last-3 +0.0765,
mean +0.0469; no new record, 11.292 above -107.460823771; drop 429.43%; all
four aux and gamma band hit; S1 +0.750 is now the largest driver, S4 +0.520,
S5 +0.313). Seed-3 decelerated for a fourth window (bins +0.2705, +0.2536,
+0.2268; last-3 +0.2114, mean +0.2419) to H(714)=+10.224574523, landing 0.025
inside the re-acceleration band [+10.2,+11.8); drop 79.93% of crest 2; S2
+1.911 still the largest driver; all four aux and gamma band hit; backbone vs
seed 1 at 708/714: dZ3 -0.00020/-0.00019, dE -5.66%/-5.62%, dwall
+0.0475/+0.0481, dd0 -0.033800/-0.033700.
Data: `results/z3_hopf_ext1950.csv`, `results/z3_seed3_hopf_rebound50.csv`.

**Routes wave 56 (ADR-425).** Chain-only wave. Seed-1 rebound accelerated
further (bins +0.0801 to +0.1113, last-3 +0.1053, mean +0.0982) to
H(1980)=-93.223861428 (accelerating-rebound band [-93.5,-91.0) hit; no new
record, 14.237 above -107.460823771; drop 419.34%; all four aux and gamma band
hit; S1 +1.326 remains the largest driver, S3 +0.553, S4 +0.479, S2 +0.294).
Seed-3 decelerated for a fifth window on average (bins +0.1972, +0.2203,
+0.2144; last-3 +0.1790, mean +0.2027) to H(726)=+12.656753504 (re-acceleration
band [+11.5,+13.0) hit; drop 75.16% of crest 2; S2 +1.858 still the largest
driver; all four aux and gamma band hit; backbone vs seed 1 at 720/726: dZ3
-0.00019/-0.00017, dE -5.59%/-5.59%, dwall +0.0484/+0.0488, dd0
-0.033700/-0.033700).
Data: `results/z3_hopf_ext1980.csv`, `results/z3_seed3_hopf_rebound51.csv`.

**Routes wave 57 (ADR-426).** Chain-only wave. Seed-1 rebound eased on
average (bins +0.0993 to +0.0819 and back to +0.1019 then +0.0957, last-3
+0.0918, mean +0.0934 vs +0.0982) yet kept rising to H(2010)=-90.421644196
(accelerating-rebound band [-91.0,-89.0) hit; no new record, 17.039 above
-107.460823771; drop 409.75%; all four aux and gamma band hit; S1 +0.698 the
largest driver, S3 +0.684, S4 +0.633, S2 +0.471). Seed-3 decelerated for a
sixth window on average (bins +0.1861, +0.1609, +0.1275; last-3 +0.1188, mean
+0.1496) to H(738)=+14.451404320 (easing-rebound band [+13.8,+14.5) hit, 0.049
below the rebound-continues band; drop 71.64% of crest 2; S2 +1.521 still the
largest driver; E, wall and d0ex hit, Z3w borderline at the lower edge, gamma
6.29e-7 missed the 6.5-7.8e-7 band; backbone vs seed 1 at 732/738: dZ3
-0.00018/-0.00019, dE -5.53%/-5.45%, dwall +0.0492/+0.0495, dd0
-0.033700/-0.033700).
Data: `results/z3_hopf_ext2010.csv`, `results/z3_seed3_hopf_rebound52.csv`.

**Routes wave 58 (ADR-427).** Chain-only wave. Seed-1 accelerated again:
bins +0.0871 to +0.1084 (last-3 +0.1186, mean +0.0964 vs +0.0934) to
H(2040)=-87.529173712 (continuing-rebound band [-89.0,-87.0) hit; no new record,
19.932 above -107.460823771; drop 399.84%; all four aux and gamma band hit; S3
+0.828 now the largest driver, S1 +0.614, S4 +0.530, S2 +0.484, S30+ +0.299).
Seed-3 decelerated for a seventh window on average (bins +0.1016, +0.0899,
+0.0976; last-3 +0.1240, mean +0.1033) to H(750)=+15.691226272
(rebound-continues band [+15.0,+16.0) hit; drop 69.21% of crest 2; S2 +0.928
still the largest driver; all four aux and gamma band hit; backbone vs seed 1 at
744/750: dZ3 -0.00019/-0.00020, dE -5.37%/-5.30%, dwall +0.0496/+0.0498, dd0
-0.033900/-0.033900).
Data: `results/z3_hopf_ext2040.csv`, `results/z3_seed3_hopf_rebound53.csv`.

**Routes wave 59 (ADR-428).** Chain-only wave. Seed-1 accelerated on average
(bins +0.1262 peaking +0.1267 then easing to +0.1064; last-3 +0.1089, mean
+0.1182 vs +0.0964) to H(2070)=-83.982693085 (accelerating-rebound band
[-84.0,-83.0) hit 0.017 above the rebound-continues edge; no new record, 23.478
above -107.460823771; drop 387.69%; all four aux and gamma band hit; S3 +1.256
the largest driver, S2 +0.812, S4 +0.594, S1 +0.452, S30+ +0.246). Seed-3
re-accelerated after seven decelerating windows (bins +0.1428, +0.1611, +0.1762;
last-3 +0.1572, mean +0.1585) to H(762)=+17.592737150 (re-acceleration band
[+17.3,+18.3) hit; drop 65.48% of crest 2; S2 +1.215 still the largest driver, S1
+0.913; Z3w, E and wall hit, d0ex 0.015167 borderline below the 0.0152 edge;
gamma band 6.0-7.5e-7 hit; backbone vs seed 1 at 756/762: dZ3 -0.00021/-0.00022,
dE -5.21%/-5.12%, dwall +0.0501/+0.0503, dd0 -0.034100/-0.034200).
Data: `results/z3_hopf_ext2070.csv`, `results/z3_seed3_hopf_rebound54.csv`.

**Routes wave 60 (ADR-429).** Chain-only wave. Seed-1 accelerated bin by bin
(+0.1186 to +0.1896, last-3 +0.1946, mean +0.1534 vs +0.1182) to
H(2100)=-79.380372397 (strong-rebound band >-80.0 hit; no new record, 28.080
above -107.460823771; drop 371.92%; all four aux and gamma band hit; S3 +1.455
the largest driver, S1 +0.992, S2 +0.955, S4 +0.782, S30+ +0.196). Seed-3
re-accelerated again (bins +0.1444, +0.1590, +0.2170; last-3 +0.2665, mean
+0.1943) to H(774)=+19.924220149 (re-acceleration band [+19.8,+20.8) hit 0.124
above the accelerating-rebound edge; drop 60.90% of crest 2; S2 +1.367 still the
largest driver, S1 +1.058; all four aux and gamma band hit; backbone vs seed 1
at 768/774: dZ3 -0.00023/-0.00024, dE -5.02%/-4.94%, dwall +0.0505/+0.0509, dd0
-0.034300/-0.034400).
Data: `results/z3_hopf_ext2100.csv`, `results/z3_seed3_hopf_rebound55.csv`.

**Routes wave 61 (ADR-430).** Chain-only wave. Seed-1's slope peaked early at
+0.1984 and eased monotonically to +0.1122 (last-3 +0.1093, mean +0.1558 vs
+0.1534) yet the level kept rising to H(2130)=-74.707661204 (accelerating-rebound
band [-76.0,-74.0) hit, 0.708 below the strong-rebound boundary; no new record,
32.753 above -107.460823771; drop 355.92%; all four aux and gamma band hit; S1
+1.520 now the largest driver, S3 +1.239, S4 +0.874, S2 +0.437, mid +0.275).
Seed-3 accelerated for a third consecutive window (bins +0.3180, +0.3526,
+0.3857; last-3 +0.4155, mean +0.3653) to H(786)=+24.308302685 (strong-rebound
band >+23.5 hit, 0.808 above the re-acceleration boundary; drop 52.30% of crest
2; S1 +1.995 now the largest driver, S2 +1.661; all four aux and gamma band hit;
backbone vs seed 1 at 780/786: dZ3 -0.00023/-0.00024, dE -4.85%/-4.76%, dwall
+0.0512/+0.0511, dd0 -0.034500/-0.034500).
Data: `results/z3_hopf_ext2130.csv`, `results/z3_seed3_hopf_rebound56.csv`.

**Routes wave 62 (ADR-431).** Chain-only wave. Seed-1's slope slowed to a
near-constant ~+0.10 (bins +0.1058 to +0.0978, last-3 +0.0986, mean +0.1004 vs
+0.1558) and the level rose to H(2160)=-71.696496208 (rebound-continues band
[-73.5,-71.5) hit, 0.196 below the accelerating-rebound band; no new record,
35.764 above -107.460823771; drop 345.60%; all four aux and gamma band hit; S1
+1.584 the largest driver, S4 +0.700, S3 +0.452, S30+ +0.280, mid +0.180, S5
+0.157, S2 -0.316 now declining throughout, S6 -0.025; 15 slow chunks under
host load, all passes under the 900 s gate). Seed-3 accelerated for a fourth
consecutive window (bins +0.4268, +0.4443, +0.4572; last-3 +0.4454, mean +0.4426)
to H(798)=+29.619635092 (strong-rebound band >+26.5 hit, 3.120 above the
re-acceleration band; drop 41.87% of crest 2, H/crest2 +0.5813; S1 +2.388 and S2
+2.301 nearly equal largest drivers; all four aux and gamma band hit; backbone
vs seed 1 at 792/798: dZ3 -0.00024/-0.00022, dE -4.70%/-4.65%, dwall
+0.0511/+0.0513, dd0 -0.034700/-0.034800; one managed retry on chunk 2624).
Data: `results/z3_hopf_ext2160.csv`, `results/z3_seed3_hopf_rebound57.csv`.

**DH-2 (frozen-texture basins).** The initial condition sets the texture
(analytic wall 0.032 vs quench 0.63-0.65), the dynamics only sharpens the
phase, and the quench sits 60-73x above the smooth state in energy density.
Hypothesis: the two textures are metastable basins separated by the texture
energy; coarsening cannot occur without crossing the barrier. *Test:* perturb
the smooth seed with a small random field and find the noise amplitude at which
the wall jumps to the lattice-scale value (a critical noise / basin boundary).
**Outcome (ADR-333/334).** Negative on the basin picture: there is **no finite
critical eps**. Wall and energy cross over continuously from the analytic
state to the quench endpoint (wall `0.032 -> 0.65`, energy `1045 -> 34024`)
and the smooth state is marginal — any nonzero eps (down to 1e-4) seeds a
label haze (wall `~0.20`) within `t<1` at zero energy cost (identical `Z3w`
trajectory to 5 digits). The haze then **anneals exponentially** (`A=0.049`,
`tau=11.1`, RMS 0.0015 over t=0.9-18; the two-exponential fit gives a slow
`tau_s=15.0` at RMS 2e-4), so the smooth state does attract, at zero energy
cost, on a `~12-15` time scale. The 60-73x gap is an endpoint ratio (eps=0 vs
eps=inf), not a barrier between two metastable attractors; the quench's
frozen labyrinth (wall 0.63, t=36) is the genuinely different high-energy end
of the same family. Data: `results/z3_basin_eps.csv`.

**DH-3 (doublet-organized sector shapes).** The linear SM-charge fit organizes
the four required shapes into the two SM doublets `(nu,e)` and `(d,u)`, with a
single structured `+/-0.0537` residual and the heavier member at larger `r`
(ADR-328); the charge slopes are close to `2/15` and `1/64` (post-hoc,
ADR-329). Hypothesis: the four `r_s` are one function of the doublet quantum
numbers `(Y,Q,T3)`. *Test:* fix one coefficient from an independent argument
and test the remaining relation (a predictive, one-parameter model).
**Outcome (ADR-335, corrected by ADR-337).** Qualified positive, with a
correction of the ADR-329 reading. The doublet splitting is **multiplicative**,
not a constant offset: half-splittings `0.04592` vs `0.06153` (34% apart) but
splitting/center `0.06946` vs `0.07236` (4.1% apart). The doublet centers are
linear in hypercharge; the exact free fit is `alpha = 0.353470`,
`kappa = 0.071267`, `r0 = 0.803018`, in-sample RMS `0.00107`, max `0.00128`.
But leave-one-out residuals are `+0.0041/-0.0036/-0.0053/+0.0046` (RMS
`0.0045`), so the in-sample RMS is interpolation of four points with three
parameters; the only predictive statement is the center law — fixing `r0` and
`kappa` from the lepton doublet predicts the quark center to 0.02% and its
splitting to 4.0%. `alpha` sits 0.023% below `1/(2 sqrt 2)`; the convention-
free form is `alpha (Y_q - Y_l) = 0.235647` vs `1/(3 sqrt 2) = 0.235702`.
`kappa/alpha = 0.2016` is 0.8% from 1/5 but **nothing derives it** (per-doublet
ratios 0.1964/0.2047 bracket 1/5; no Casimir/trace/CG/colour candidate within
10%) — it is a free parameter with a 2% systematic floor. The heaviness sign is
no longer imposed: `tau = sign(Y T3)` gives `(+,-,+,-)` for `(e,nu,u,d)`
exactly and is the unique minimal member-odd x hypercharge-odd monomial.
**Fatal for the model as written:** circulants share the Fourier eigenbasis, so
it predicts CKM = PMNS = identity, which is measured false; a unified version
needs a non-circulant spurion. The neutrino shape ratio
`(1-kappa)/(1+kappa) = 0.8680` vs measured `0.8701` (0.25%) is predicted, but
the absolute scale is not (forcing it gives `m_nu ~ 0.44 MeV`, 1e7 too large).
The Koide alias as the center slope is the sharpest hint that the doublet
structure is a perturbation of the lepton Koide point.
Data: `results/dh3_doublet_relation.csv`.

**DH-4 (hidden-sector texture).** The texture's 60-73x energy gap has no
relation to the sector Q values or the circulant shapes. Hypothesis: the
texture is a hidden-sector scale; the particle-mass sector is algebraic and
separate (H5). *Test:* a model with an explicit texture-to-ratio coupling would
predict a texture dependence of the sector masses, which the current Lagrangian
does not have.
**Outcome (ADR-336/338): open by construction, but now computable — the transfer function is measured.**
The two sectors are different mathematical objects (a unit-vector field with
Z3 vacua; a circulant family matrix), so a coupling can only be written in a
unified model that does not yet exist. The minimal Z3-preserving operators
consistent with both sectors are (i) a potential-type term `g Z3w (|m_1|^2 +
|m_2|^2 - 2|m_0|^2)`, which multiplies the circulant anisotropy by the local
phase order, and (ii) a derivative-type term `g' (d n)^2 |m|^2`, which couples
the texture gradient energy to the mass operator. Both reduce, for a fixed
background, to the same one-parameter prediction `r_eff = r_0 (1 + g_wall x
wall)`: a sector shape measured in a second texture environment would shift by
`g_wall` times the wall-fraction difference (`~0.6` between the smooth basin
and the quench labyrinth). The corpus contains no such second measurement —
every sector shape comes from one vacuum state — so `g_wall` is unconstrained,
and the 60-73x gap remains a hidden-sector number with no measured relation to
the ratios. The falsifying measurement is a sector shape extracted in a
controlled texture background (e.g. matter in the quench labyrinth versus the
smooth basin): a shape difference proportional to the wall would confirm DH-4,
an invariance would bound `g_wall` at the measurement precision.
**Measured (ADR-338).** With three spectator root fields relaxed on the two
frozen backgrounds, the g=0 control reproduces the input shape exactly
(`r=0.707100`) and the small-g slope of `delta r = r(quench)-r(smooth)` is
`-0.497` per unit g for the canonical Z3w operator, `+0.875` for the wall
variant and `+0.023` for the derivative operator (5.3 min for 30 points).
The sign distinguishes the operator's texture dependence, the quench pushing
the shape down under Z3w (lower local order there) and up under the wall
measure. Detection reach: a two-texture shape measurement at `1e-3` would see
`g_wall >= 5.4e-3` (Z3w) or `1.9e-3` (wall). No existing data bounds
`g_wall`, but the falsifier is now a number rather than a direction, and the
response is conditional on the confining potential's stiffness. The earlier
closed-form claim that operator (ii) gives `delta r = 0` holds only in the
pure harmonic limit; with an anharmonic potential the response is second
order (`+0.026` at g=0.10 on the quench). The register
is otherwise closed: DH-1 confirmed out of sample, DH-2 answered (no basin
boundary, exponential anneal), DH-3 qualified positive, and the charged-lepton
shape sits at the Koide point to `4e-6` relative (`0.707104` vs `1/sqrt 2 =
0.707107`) — exact within PDG precision, the fixed point the doublet model
perturbs.

## What the data say about the physics

Three statements are supported by the runs: (1) the Z3 order is a **metastable
phase texture**: in the early window it is set by the initial condition (no
early vacuum selection, the wall fixed by the seed), but over `t=3..72` the box
slowly coarsens (wall `0.6445 -> 0.5800`, `Z3w` `0.51 -> 0.96` with no
converged asymptote) and the vacuum fractions drift in a seed-independent
direction (vacuum 0 up, vacuum 2 down; ADR-340/341); (2) the smooth state is a
**deep but marginal basin**: the 60-73x energy gap
is the endpoint ratio between the smooth seed and a fully random texture, and
the two are connected by a continuous family — any nonzero noise adds a
zero-energy label haze that anneals exponentially (DH-2, ADR-333/334), so the
random texture is the high-energy end of the family rather than a
barrier-separated attractor; (3) the sector ratios are
**algebraic/doublet-organized**, not dynamical — no run moves `r` to
`1/sqrt2`; the doublet structure is multiplicative with a one-scale
parametrization (DH-3, ADR-335), and the texture-to-ratio coupling that would
connect the two sectors is unconstrained by the corpus but now has a measured
transfer function (DH-4, ADR-336/338).


**Routes wave 63 (ADR-432).** Chain-only wave. Seed-1's rebound re-accelerated (mean +0.1148
from +0.1004; last-3 +0.1092; bins rose from +0.1014 to a peak +0.1270 at 2178.3-2181.3 and
eased to +0.1134) and the level reached H(2190)=-68.252960640 (accelerating-rebound band
[-69.0,-68.2) hit, 0.047 below the strong band; no new record, 39.208 above -107.460823771;
drop 333.80%; all four aux and gamma band hit; S1 +2.293 again the largest driver, S4 +0.365,
S3 +0.373, S30+ +0.300, mid +0.212, S5 +0.192, S2 -0.267 still declining but less negatively,
S6 -0.024; two transient 0xC0000409 fail-fast chunks and one app-server restart orphaning
recovered by checkpoint-resume, 100/100 chunks). Seed-3's acceleration held for a fifth window
(bins +0.4397, +0.4304, +0.4493; last-3 +0.4513, mean +0.4424 flat) to H(810)=+34.928796885
(re-acceleration band [+34.8,+35.8) hit, 0.129 above the accelerating-rebound band; drop 31.45%
of crest 2, H/crest2 +0.6855; S2 +2.889 has pulled ahead of S1 +1.893; all four aux and gamma
band hit; backbone vs seed 1 at 804/810: dZ3 -0.00022/-0.00021, dE -4.61%/-4.56%, dwall
+0.0518/+0.0521, dd0 -0.034900/-0.035000). Data: `results/z3_hopf_ext2190.csv`,
`results/z3_seed3_hopf_rebound58.csv`.

**Routes: rigorous re-enclosure (ADR-433).** The frontier-lift hypothesis (that the minimum
sparse certificate support of 11 terms at u_j / 10 at Ts could be beaten by a better candidate
search) was already closed by ADR-422; this pass removes the last computational caveat by
re-proving the certificate with directed-rounding interval arithmetic and no fudge constants.
All 10 frontier families certify with rigorous safety 2.0e-9..4.1e-9 (the replaced heuristic
was 1e-7), 0 counterexample candidates, and the controls reproduce their witnesses exactly;
three independent runs are byte-identical. The negative is now as strong as the numerics allow:
what remains is theory - an analytic selection criterion for the scale b and a proof against
the full orbit.

**Routes wave 64 (ADR-434).** Chain-only wave, and the first synchronized slowdown: both
backbones decelerated in the same window for the first time since their rebounds began.
Seed-1's rebound, which had re-accelerated to ~+0.115 per unit over 2160-2190, decelerated
monotonically across the whole window (per-3-unit slope +0.1051 down to +0.0752; mean +0.0840;
last-3 +0.0758) to H(2220)=-65.733172179 (decelerating-rebound band [-66.0,-65.5) hit; no new
record, 41.728 above -107.460823771; drop 325.17 percent; S1 +1.554 again the largest driver
but at half its former rate, S3 +0.279 accelerating in the second half, S2 -0.116 the only
declining shell; Z3w/E/wall/d0 all hit; the gamma band MISSED low - window 4.66e-7 against a
pre-registered 5.5-7.5e-7 - the second cooling signal in the auxiliary set, recorded honestly).
Seed-3's rebound decelerated for a second window (bins +0.4277, +0.4335, +0.4043; mean +0.4147
from +0.4424; last-3 +0.3890) to H(822)=+39.904776835 (rebound-continues band [+39.5,+40.3)
hit; 78.3 percent of crest 2 recovered; S2 +2.376 still the largest driver with its rate eased
a quarter, S1 +1.915; all four aux and the gamma band hit; backbone vs seed 1 at 816/822: dZ3
-0.00020/-0.00022, dE -4.49%/-4.40 percent, dwall +0.0522/+0.0526, dd0 -0.035300/-0.035400).
Reading: the two rebounds remain phase-locked in shape (both decelerating together) while the
seed-1 auxiliary cooling (gamma below band) is the first quantitative signal that the
post-quench drive is weakening; whether seed 1 stalls near -63 or re-accelerates is the wave-65
question. Data: results/z3_hopf_ext2220.csv, results/z3_seed3_hopf_rebound59.csv.

**Routes wave 65 (ADR-435).** Chain-only wave; second synchronized fade.
Seed-1 eased further to H(2250)=-63.739299871 (easing-rebound band [-64.0,-63.4) hit; mean
+0.0665 from +0.0840, last-3 +0.0646; the per-3-unit slope decelerated to +0.0611 mid-window
then flattened and ticked back up to +0.0659 in the final third - the first hint of a floor
near +0.06; S1 steady at ~+0.044/unit while S3 accelerated to +0.014/unit and S2 drained
faster, -0.0147/unit; all four aux hit and the lowered gamma band 3.4-5.2e-7 hit at 4.43e-7,
confirming the wave-64 cooling as gradual rather than runaway). Seed-3 faded for a third window
to H(834)=+43.812972967 (fading band [+43.0,+44.2) hit, below every hold parent; mean +0.326
from +0.415, last-3 +0.286; 86.0 percent of crest 2 recovered; S2 +1.705 still largest with its
rate eased to +0.121, S1 +1.198; all aux and gamma hit). Reading: both rebounds continue to
decay in lockstep toward asymptoting - the seed-1 slope floor (+0.06?) and the seed-3 fade
floor are the wave-66 question; the auxiliaries show no anomaly: gamma cooling is gradual, Z3w
flat at 0.9983/0.9967. Data: results/z3_hopf_ext2250.csv, results/z3_seed3_hopf_rebound60.csv.

**Routes wave 66 (ADR-436).** Chain-only wave; the backbones diverged after three synchronized
fades. Seed-1 eased for a second consecutive window to H(2280)=-61.974331612 (easing band
[-62.6,-61.95) hit; mean +0.058832 from +0.0665, last-3 +0.052989; the per-3-unit slope
decelerated to a floor near +0.053 in the final third - the wave-65 floor hint strengthens; S1
cooled from +0.033 to +0.023/unit while S3/S4 accelerated and the S2 drain sped to
-0.0148/unit; all four aux hit and the gamma band 3.6-5.4e-7 hit at 4.74e-7, cooling still
gradual). Seed-3 turned back up to H(846)=47.448677384 (decelerating-hold band [+47.0,+47.6)
hit; bins accelerate +0.280 -> +0.301 -> +0.322 after three fading windows; within 0.001 of the
steady parent; 93.1 percent of crest 2 recovered; S2 +1.532 largest with its rate
re-accelerating to +0.1388, S1 +0.919; all aux and gamma hit). Reading: the lockstep fade broke
- seed 1 sits on a possible slope floor near +0.053 while seed 3 resumed strengthening; the
wave-67 question is whether the seed-1 floor holds and whether the seed-3 re-acceleration
extends beyond one window. Auxiliaries show no anomaly on either backbone. Data:
results/z3_hopf_ext2280.csv, results/z3_seed3_hopf_rebound61.csv.

**Routes wave 67 (ADR-437).** Chain-only wave; the lockstep fade resumed with a structural
surprise on seed 1. Seed-1 decelerated past the easing parent to H(2310)=-60.990053765 (easing
band [-61.3,-60.6) hit; mean +0.032809 from +0.0588, last-3 +0.034903; V-shaped bins - trough
+0.0246 at bin 6 then three re-accelerating bins to +0.0333 - suggesting an oscillating
approach to a floor rather than a clean turn; the driver structure rotated: S1 rate collapsed
from +0.033 to +0.010/unit, S3 +0.575 and S4 +0.457 became the largest positive changes, and
the S2 drain doubled to -0.0320/unit; all four aux hit and the gamma band 3.7-5.5e-7 hit at
4.82e-7). Seed-3 faded again to H(858)=50.295326237 (decelerating-hold band [+49.9,+51.15) hit;
mean +0.237221 from +0.303, last-3 +0.204546; the wave-66 re-acceleration was a one-window
event; 98.7 percent of crest 2 recovered, the closest approach yet; S2 +1.334 largest, S1
+0.448; all aux and gamma hit). Reading: the wave-66 divergence was not a regime change on seed
3; on seed 1 the interesting new fact is the V-shaped slope plus the S1->S3/S4 driver rotation
- the wave-68 question is whether the V continues upward (re-acceleration into the
[-59.7,-58.2) band) or rolls over. Auxiliaries show no anomaly on either backbone. Data:
results/z3_hopf_ext2310.csv, results/z3_seed3_hopf_rebound62.csv.

**Routes wave 68 (ADR-438).** Chain-only wave; both open questions answered. Seed-1: the
wave-67 V-shaped slope resolved upward - every one of the nine bins accelerated monotonically
(+0.0402 -> +0.0670), mean +0.056468 from +0.0328, last-3 +0.071279, landing in the
re-acceleration band [-59.7,-58.2) at H(2340)=-59.296024915 - the slope floor was a trough, not
a ceiling; S1 recovered to +0.0266/unit, the S2 drain eased to -0.0120/unit, and the S4 shell
turned positive (+0.422 change) for the first time this phase; all four aux hit and the gamma
band 3.8-5.6e-7 hit at 4.72e-7. Seed-3: crest 2 (50.956734, t=135.6) EXCEEDED for the first
time - H(870)=51.667946277, H/crest2 +1.0140 - but with the slope collapsing toward stall (mean
+0.114385 from +0.303, last-3 +0.026293, bins +0.193/+0.143/+0.080) and its own S1 turning
negative (-0.100 change, rate -0.0296 in the second half); the climb is now carried almost
entirely by S2 (+0.925) and ge30 (+0.369); all aux and gamma hit. Reading: seed 1
re-accelerates while seed 3 stalls just past crest 2 - the wave-69 question is whether the
seed-1 acceleration extends (re-acceleration band [-57.1,-56.5)) and whether seed-3 stalls
fully or recovers (easing-recovery band [+53.2,+54.6)). Auxiliaries show no anomaly on either
backbone. Data: results/z3_hopf_ext2340.csv, results/z3_seed3_hopf_rebound63.csv.

**Routes wave 69 (ADR-439).** Chain-only wave; both backbones landed between their hold and
re-acceleration forecasts with opposite bin shapes. Seed-1 accelerated on the mean to
H(2370)=-56.872522437 (re-acceleration band [-57.1,-56.5) hit; mean +0.080783 from +0.0565;
arch-shaped bins - rise to +0.0954 at bin 3 then six decelerating bins to +0.0560; S1 dominant
again with +1.540 at +0.054/unit; all four aux hit and the gamma band 3.9-5.7e-7 hit at
5.00e-7, re-rising slightly). Seed-3 stalled on the mean at H(882)=52.082925232
(fade-at-last-3-rate band [+51.4,+52.2) hit; mean +0.034582 from +0.114; but the bins
re-accelerate from the trough +0.0144 -> +0.0419, crest-2 margin now +1.0221, and the first
local minimum of the rebound appears at t=870.9 (tiny dip); ge30 is now the largest driver with
S1 still negative but easing and S3 draining; all aux and gamma hit). Reading: the wave-69
question for wave 70 is whether the seed-1 arch continues down into the hold band or re-arches
upward, and whether the seed-3 bin re-acceleration extends past one window. Auxiliaries show no
anomaly on either backbone. Data: results/z3_hopf_ext2370.csv,
results/z3_seed3_hopf_rebound64.csv.

**Routes wave 70 (ADR-440).** Chain-only wave; the arch question resolved as a U. Seed-1
decelerated below every positive parent to H(2400)=-55.776636783 (easing band [-55.8,-55.55)
hit, decelerating missed by 0.023; mean +0.036530 from +0.0808; U-shaped bins - floor +0.0311
then re-rising to +0.0402, echoing the wave-67 V that resolved upward; S1 steady-dominant
+1.475 at ~+0.049/unit, S3 nearly stalled, S2 drain steady at -0.033/unit; all four aux hit and
the gamma band 4.0-5.8e-7 hit at 4.91e-7). Seed-3 re-accelerated for a second consecutive
window to H(894)=53.855179867 (easing-recovery band [+53.2,+54.9) hit; mean +0.147688 from
+0.035, last-3 +0.187559; bins accelerate all three +0.104 -> +0.169; crest-2 margin now
+1.0569; S2 +0.929 largest, S3 recovered to accelerating positive rates, S1 still negative;
Z3w/E/gamma hit but wall 0.6354 and d0ex 0.0133 are borderline misses 1e-4/3.3e-5 below their
bands - the drift bands need re-centering next wave). Reading: seed 1 repeats its wave-67 shape
(fall to a floor, then re-rise) while seed 3 has now re-accelerated two windows running past
crest 2 - the wave-71 question is whether the seed-1 re-rise extends (hold/continues band
[-54.75,-54.52] holds all four positive parents) and whether the seed-3 acceleration reaches
the re-acceleration band [+56.9,+59.0). Auxiliaries show no anomaly on either backbone. Data:
results/z3_hopf_ext2400.csv, results/z3_seed3_hopf_rebound65.csv.

**Routes wave 71 (ADR-441).** Chain wave as substrate; the U-floor reading confirmed. Seed-1
held the floor and re-accelerated into the hold band: H(2430)=-54.744798494 (hold/continues
band [-54.75,-54.52] hit 0.005 above the decelerating edge; mean +0.034395 from +0.0365; the V
deepened - trough +0.0269 at bins 4-5 then four re-rising bins to +0.0434, the second
consecutive V; S1 accelerating-dominant +1.606 at +0.0503 -> +0.0567, S3 recovering, S2 drain
steady at -0.037/unit; below every positive parent again but by far less on the mean (0.064 vs
1.328); all four aux hit and the gamma band 4.1-5.9e-7 hit at 5.27e-7). Seed-3 steady at
H(906)=55.80878154 (steady-rate band [+55.7,+55.95] hit; mean +0.162800 from +0.1477 - a third
accelerating mean window; last-3 +0.1193 eased from +0.1876; crest-2 margin now +1.0952, 9.52
percent above the crest; S3 newly the largest positive driver +0.799 at a steady +0.067, S2
eased, ge30 accelerating, S1 negative and worsening; Z3w/E/gamma/wall hit but d0ex 0.013067
borderline-missed 3.3e-5 below its band for a second consecutive wave - the wave-72
registration re-centers it down). Reading: the two backbones keep diverging in driver structure
(seed 1 S1-led deep-V rebound, seed 3 S3/S2-led steady climb past crest 2) while the aux gap
stays stable. The wave-72 question is whether the seed-1 re-rise reaches the
continues/re-acceleration bands ([-53.30,-53.05)/[-53.05,-52.00)) and whether seed-3 holds the
mean-rate band or eases. Route 2: uni-b-criterion registered - the analytic selection criterion
for b over the convex SDP-representable admissible patch (criteria C1 max-lambda_min, C2
max-margin, C3 depth-ratio, C4 min-support, C5 symmetry-equalization); the ADR-433 certificate
stands. Data: results/z3_hopf_ext2430.csv, results/z3_seed3_hopf_rebound66.csv.

**Routes wave 72 (ADR-442).** Chain wave as substrate; the V resolved upward. Seed-1 broke
above every hold parent into the re-acceleration band: H(2460)=-52.763792363 (re-acceleration
band [-53.05,-52.00) hit; mean +0.066034 from +0.0344, nearly doubled; bins rose then held
~+0.067 edging up to +0.0703; S1 dominant +1.843 at +0.063/unit, the S2 drain eased sharply to
-0.005/unit, S3 now the second driver; above every positive parent except re-acceleration
(0.719 short); all four aux hit and the gamma band 4.2-6.0e-7 hit at 5.23e-7; three slow chunks
under host load recorded honestly). Seed-3 accelerated for a FOURTH window: H(918)=57.992976022
(mean-rate band [+57.7,+58.0] hit by 0.007; mean +0.182016 from +0.1628; last-3 +0.220994
re-accelerated from +0.1193; bins accelerate all three +0.145 -> +0.200; crest-2 margin
+1.1381, 13.81 percent above the crest; S3 the largest driver +0.926 at a steady-strong +0.077,
S2 re-accelerating, S1 turned positive in the second half; ALL aux hit including d0ex 0.012967
in the re-centered band). Reading: both backbones are now in sustained acceleration with
diverging driver structure (seed 1 S1-led with the S2 drain easing; seed 3 S3/S2-led with S1
joining) - the wave-73 question is whether seed 1 reaches the strong band (> -49.5) or the
climb settles at the mean rate, and whether seed 3 holds the mean-rate band or reaches
easing/re-acceleration. Route 2: uni-b-criterion M1 landed - the admissible cone at u_j is
formalized in-code (rank-7 criticality kernel = the 26-dim family; Hessian affine in b,
identity to 1.1e-16; recorded b strictly interior with all margins positive and lambda_min7 =
0.003036); M2 (exact solves of C1-C5) is next. Data: results/z3_hopf_ext2460.csv,
results/z3_seed3_hopf_rebound67.csv, results/z3_b_cone.csv.

**Routes wave 73 (ADR-443).** Chain wave as substrate; the re-acceleration is now sustained on
both backbones. Seed-1 re-accelerated for a second window past the hold parents:
H(2490)=-50.25971863 (re-acceleration band [-50.62,-49.5) hit, strong missed by 0.760; mean
+0.083469 from +0.0660 - third consecutive acceleration +0.0344 -> +0.0660 -> +0.0835; bins
accelerate all nine +0.070 -> +0.093; S1 dominant +1.639 while S2 TURNED POSITIVE (rate +0.0049
-> +0.0101) and mid flipped positive - the wave-60s drain is now a driver; above every positive
parent except re-acceleration (0.196 short); gamma/wall/d0 hit but Z3w (2.6e-6 over) and E
(0.282 under, dE -5.304) are honest borderline misses as the rebound steepens). Seed-3
accelerated for a FIFTH window: H(930)=61.443304836 (re-acceleration band [+61.2,+63.5] hit
0.243 over its edge; mean +0.287527 from +0.1628; last-3 +0.317156; crest-2 margin +1.2059,
20.59 percent above the crest; ALL THREE major shells positive and accelerating - S1 +1.005, S2
+1.122, S3 +0.807; all aux hit with Z3w borderline inside by 5e-8). Reading: both backbones are
in sustained, still-accelerating rebound with the shell structure redistributing upward (S2 and
mid joining on seed 1; a broad three-shell climb on seed 3). The wave-74 question is whether
seed 1 reaches the strong band (> -47.26) or settles near the mean rate, and whether seed 3
reaches the strong band (> +63.6) or the re-acceleration band again. Route 2: uni-b-criterion
M2 landed - NO criterion selects the recorded b (C2/C4/C5 optima at distance 1.005-1.390,
PD-degenerate or H-indefinite; C1 max-conditioning at 1.269 with lambda_min7 10.6x recorded but
margins only 0.036): the criteria are mutually anti-correlated inside the cone and the recorded
b is a balance point of the lift protocol, not a single-criterion optimum; M3 flow tests (u_j
global or not per candidate) are next. Data: results/z3_hopf_ext2490.csv,
results/z3_seed3_hopf_rebound68.csv, results/z3_b_criterion_m2.csv.

**Routes wave 74 (ADR-444).** The first synchronized easing of both backbones. Seed-1:
H(2520)=-47.416876277 - the rebound continued into the registered last-3/steady band
[-47.50,-47.26) (strong missed by 0.157) but the rate EASED in the second half: mean +0.094761
(up from +0.0835 on fast early bins) while the bins peaked +0.108 and eased six straight bins
to +0.080 (last-3 +0.078301 from +0.0976); S1 +1.997 dominant and still accelerating (+0.0629
-> +0.0703) with S3 +0.613 and S2 +0.442 easing positive and S4 turning negative; gamma and d0
missed their aux bands above (the quench cools faster than the wave-73 re-center; dE steepened
to -6.150) - honest notes, wave-75 re-centers. Seed-3: H(942)=64.70026678 - the registered
strong band > +63.6 HIT by 1.100, but the audit showed the registered seed-3 band table was
projected one window stale (from H(918)); against the corrected parents H sits 0.193 BELOW the
mean parent: the five-window acceleration broke to a +0.2714 mean with all three bins
decelerating (+0.313 -> +0.253, last-3 +0.213625); crest-2 margin rose to 1.2697; all aux hit.
Reading: both rebounds remain strongly positive but their rates eased together this window -
the wave-75 question is whether the easing continues toward the decelerating bands or
re-stabilizes near the steady/mean parents (seed-1 steady -45.02, mean -44.57; seed-3 steady
+67.73, mean +67.96). Route 2: uni-b-criterion M3 flow tests landed the decisive positive - run
through the ADR-411/412 flow protocol (3 seeds x 200 starts), the recorded b is the ONLY M2
candidate keeping u_j both GLOBAL and ISOLATED: c1 (max-conditioning) loses globality outright
(41-49 of 200 flows per seed find a deeper minimum at -0.3089), c2 (max-margin) and c4
(min-support) preserve V(u_j) exactly (all 600 flows land at V = V(u_j) to 9 decimals) but on
an exactly flat lambda_min7 = 0 direction through u_j - non-isolated; c5 is a saddle. The
recorded balance point is distinguished by a property no single criterion encodes - the ADR-412
lift protocol implicitly selected for global-and-isolated. M3b (Ts-cone distances) and M4 (ADR
+ paper section) remain. Data: results/z3_hopf_ext2520.csv,
results/z3_seed3_hopf_rebound69.csv, results/z3_b_criterion_flows.csv.
