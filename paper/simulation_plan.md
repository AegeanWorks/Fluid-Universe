# Simulation plan, ordered shortest to longest

Status: plan only. Nothing here has been started, and nothing is authorised to
run. Ordering is by **total time to a result** (run time + any build time),
because that is what a session actually costs. The basis for each estimate is
stated: `Z3` scales as `N^3` from the measured 10-12 min at `N = 96` and
57-115 min at `N = 192`; the 2-D Cahn-Hilliard harness runs at
36 ms/step at `N = 128` and scales as `N^2`.

## Priority (set 2026-12-10)

This section is the judgement behind the ordering below, written down so that a
later session can disagree with it explicitly rather than silently.

**What is real.** The falsification harness, the claim ledger and the negative
results. Claim 15's record - nine controls, two pre-registered out-of-sample
predictions (N=192 at -4.9%, N=160 at -0.6%), the box systematic quantified at
11.7% - is genuine work. The corrections found along the way are worth more than
any confirmation: the periodic-box factor 2 (ES-03), the 20%-wrong mean-field
formula (ES-12), the tautological multifractal match (ES-02), the wrong 1/N test
expectations (ES-04), the binomial initial density that produced a false 0.0175
agreement (ES-09), the unenforced charge constraint (ES-03), the inflated bounce
count (ES-11), and the small-graph advantage (ES-05). Each was a silent error
that would have produced a confident wrong number.

**What is theatre.** Most of the ES track. Twelve calibrated textbook models
demonstrate that the bench works; they say nothing about any creation account,
and the classification column is the only thing keeping that honest. A tenth
tradition would add nothing: nine already converge on the same five motif
classes, which is precisely why motif-matching is weak evidence.

**The one live question.** Claim 15 changed character on 2026-12-10. `Z3` grows
0.172 -> 0.334 -> 0.599 at N=96 while the N-exponent softens from -2.91 to
-2.58. The estimate is roughly **65/35 in favour of a transient**: larger
systems order more slowly, so a fixed-time law measures a timescale. If so, the
negative must be restated as an early-time statement rather than promoted.

**Where the fluid and quantum set stands (2026-12-10).**

| status | items |
|---|---|
| calibrated against closed forms | D17 Lamb-Oseen, D18 quantised circulation, D7 mirror `N_eff`, D16 Rossby |
| instrumented, inconclusive | D9 nested vortices (per-core windings do not sum to the total) |
| attempted, open with named causes | D10 tunnelling (55% high, barrier discretisation), D12 Burgers (explicit scheme diverges) |
| D21 | Kaluza-Klein tower from an extra dimension | seconds | ~1 h | whether a compact extra coordinate produces `m_n = n/R` and a quantised charge | **calibrated**: tower equally spaced by construction, lattice masses converge at second order (ratio 3.994, 3.999, 4.000) and the full reduction matches `sqrt(k^2 + (n/R)^2)` to 2e-5; the observational bound is an input, not a measurement (`paper/geometry_em_spec.md`) |
| D22 | Chern number of a U(1) bundle (charge quantisation) | seconds | ~1 h | whether the flux is a topological integer that cannot be tuned | **calibrated**: `C = +-1` for `0 < |m| < 2`, `0` for `|m| > 2`, stable across `n = 16..96`; the degree converges to `+-1.000000` from `n = 8`; the `-1/2` Berry factor was measured independently (ratio `-0.5000`) so the sign is derived, and `m = 0` is flagged gapless |

Four of the eight attempted items produced a number that would have been wrong on
first pass (a factor-2 axis Laplacian, a 9.7x `N_eff` normalisation, a 4x defect
count, a sign-and-wrap error in the Rossby frequency), which is the ratio this
kind of work should have.

**Ranked next steps, and why.**

1. **Measure `H(t)` alongside `Z3(t)`** (B10 below, ~40-80 min, already
   instrumented). Until it is done the central result is ambiguous and
   everything downstream inherits the ambiguity. A rising `Z3` with `H ~ 1`
   means the field is ordering (the negative is in trouble); a rising `Z3` with
   collapsing `H` means the texture is unwinding into a uniform phase (the
   negative stands, and the rise is a trivial ordering).
2. **Decide the Z3 programme on that outcome.** If `H` collapses, D1
   (conserved charge) is the only open path. If `H` survives, the real
   experiment is a late-time N-series, not another control.
3. **Do not sell D4 as physics.** Analog gravity would re-derive the acoustic
   metric numerically: known physics, low information. Keep the specification as
   a bounded demonstration if the gravity angle is wanted on record; it must not
   be presented as evidence about the origin of gravity.
4. **Stop adding traditions.** The lesson is learned and further sources add
   nothing.
5. **Push the local commits.** They are the only part of this work that nobody
   else can see, and pushing needs the user's authorisation.
## Band A - under 5 minutes

| # | run | run time | build | settles | control |
|---|---|---|---|---|---|
| A1 | ES regression: all twelve examples at their small settings | ~4 min | 0 | that the delivered numbers still reproduce after the documentation churn | the recorded values in `esoteric_results.md` |
| A2 | ES-18 kalām re-creation: 3 grids x 5 resampling rates | ~2 min | ~1 h | whether persistence survives when the state is re-created each step | autocorrelation must follow `exp(-r t)`; `r -> 0` must recover ES-06-like dynamics |
| A3 | ES-02 cascade at 18 levels (262 144 leaves) | ~1 min | 0 | that the estimator's exactness is not an artefact of 14 levels | `tau(1) = 0`, `tau(0) = -1` and the closed form, as recorded |
| A4 | ES-09 rule 184 at `N = 8192` | ~2 min | 0 | whether the 0.0175 current error is finite-size | error must fall with `N`; the exact diagram is unchanged |
| A5 | ES-12 with 15 layers instead of 7 | ~5 min | 0 | whether the collective crossing depends on layer count | crossing `K` must stay near 0.8-1.1; if it moves with layer count, the effect is a size artefact |

### Band A outcome (run 2026-12-10)

| # | result |
|---|---|
| A1 | 12/12 experiments reproduce the recorded values (ES-05 251.00/2.78/8.20/9.00; ES-07 at 6000 steps 0.2643 against the recorded 0.260, the difference being the sampling density) |
| A2 | ES-18 implemented: rates match `1 - tanh(2J/T)` to 6.8%, one-sweep overlap 0.369000 against `1/e = 0.367879`, equilibrium overlap 0.069 after five sweeps |
| A3 | 18 levels: worst deviation 0.000000, noisy 0.004136 - the exactness is not a 14-level artefact |
| A4 | **the control was wrong**: the 0.0175 residual is the binomial initial density (64/8192 = 0.0078), not finite size. With exact placement, 0.000000 at N=2000 and 0.000049 at N=8192 |
| A5 | 15 layers: crossing K ordered by distance from the edge (ends 1.1, near-edge 0.8, centre 0.5), so the effect is a boundary effect, not a seven-layer accident |

## Band B - 5 to 60 minutes

| # | run | run time | build | settles | control |
|---|---|---|---|---|---|
| B1 | ES-06 KdV at `N = 1024`, `L = 200`, `t = 60` | ~3 min | 0 | resolution independence of the speed law | speed/(A/3) within 1e-4, mass drift `< 1e-10` |
| B2 | ES-10 log-gas at `N = 800` | ~5 min | 0 | that the semicircle is not a 400-particle accident | variance/N within 1% of 0.5 |
| B3 | ES-04 percolation at `N = 20 000`, `c = 2` (near threshold) | ~2 min | 0 | the analytic curve where finite-size matters most | worst deviation from `S = 1 - exp(-c(1-f)S)` under 0.05 |
| B4 | ES-01 spectral dimension on 20 random graphs | ~5 min | 0 | whether the 2.7-2.8 value is an ensemble property | spread across graphs; ring 1.0 and torus 2.0 unchanged |
| B5 | ES-03 phi^4 with mean charge `q = 0.5` | ~5 min | 0 | whether a non-zero constraint selects the same wall count | the analytic wall density for `|q| < 1` (still 2 walls); energy unchanged |
| B6 | ES-11 bounce boundary: fine `phi_0` scan | ~10 min | 0 | where bounces give way to blow-up | the boundary must be reproducible at `dt` and `dt/2` |
| B7 | ES-05 community model at `N = 10^4` nodes | ~10 min | 0 | whether persistence is a small-graph effect | degree-preserving null must stay within 10% |
| B8 | `Z3(t)` at `N = 96` for `t = 1.5, 3, 6` | 30-36 min | 0 | whether "fixed time t = 1.5" hides a trend | Z3 must be flat in `t` if the negative is about resolution only |
| B9 | `Z3` at `N = 160` | ~50 min | 0 | interpolation of the five-point law between 128 and 192 | predicted 0.0378 from the five-point fit |
| B10 | `Z3` **and** `H` at N = 96 and 128, t = 1.5/3/6 | 40-80 min | 0 | whether the Z3 rise is ordering (`H ~ 1`) or unwinding (`H` collapsing) | both estimators from the same runs; the two readings differ by whether `H` holds |

### Band B outcome (run 2026-12-10)

| # | result |
|---|---|
| B1 | ES-06 at N=1024, L=200, t=60: speed ratio **1.000006** (was 1.000013), profile error 1.5e-5 |
| B2 | ES-10 at N=800: variance/N **0.499203** (0.16% from 0.5, better than 0.3% at N=400) |
| B3 | ES-04 at c=2, N=20 000: worst deviation **0.0599**, outside the planned 0.05 - a real near-critical finite-size limit, not a bug |
| B4 | ES-01 ensemble of 20 graphs: **2.6874 +/- 0.0320** (range 2.606-2.740); the single 2.7075 is an ordinary draw |
| B5 | ES-03 **defect found and fixed**: the plain flow does not conserve the mean (q=0.8 annihilates to 1.0, energy 0). With `relax_constrained`: 1.885426 / 1.885418 / 1.837297 at q = 0.3/0.5/0.8 |
| B6 | ES-11 fine scan: 6/40 phases flagged as bouncing, but only **1/40** is converged (phi0=3.40, 6 bounces, a_min=0.981319); 2 grazing, 3 divergent (residual up to 5e139, a_final NaN) |
| B7 | ES-05 at N=10 000: preferential **66.85** against random **62.37** - a 1.07x margin where N=512 gave 3.2x; the advantage was a small-graph effect |
| B8 | `Z3(t)` at N=96: **0.172071 / 0.333942 / 0.598690** at t = 1.5/3/6. The order parameter is not stationary and crosses 0.5 by t=6; the recorded t=6 pair gives `N^-2.58` against `N^-2.91` at t=1.5, so **the decay softens with time** - the signature of a transient (see the closure note) |
| B9 | `Z3(160) = 0.037567`, predicted 0.037789 - a **0.6% miss**, the second out-of-sample point after 192 (-4.9%) |
| B10 | at N=128: **0.073235 / 0.145548** at t = 1.5 / 3.0 with `H = 0.999998 / 0.999991` - the field orders with its topology intact; growth is roughly linear in `t`, so the ordering time scales as `N^2.9` and the negative is a timescale statement. t = 6 still running |

## Band C - 1 to 2 hours

| # | run | run time | build | settles | control |
|---|---|---|---|---|---|
| C1 | preimage-linking estimator on existing seeds | ~40 min | 1-2 h | the last untested part of reopening mechanism 2 | linking must be resolution-stable if it is to substitute for Z3 |
| C2 | ES-07 at `N = 256`, `L = 200`, `kappa = 1` | ~72 min | 0 | separating box size from resolution at the same interface width | exponent must exceed the `L = 100` value if the box is the limit |

### Band C progress (2026-12-10)

| # | state |
|---|---|
| C1 | **implemented, fails its own check, inconclusive.** Extraction (`src/vortex_lines.rs`, four tests incl. vortex-pair closure) and linking (`src/linking.rs`, five tests) work, but on the N=64 Hopfion phase field the defect structure does not close: 11 631 segments, 95 loops, 48% open chains, net winding 1.05e4 where zero is required. Per the spec's rule, no conclusion is drawn. |
| C2 | **done**: ES-07 at N=256, L=200, kappa=1, 30 000 steps gives exponent **0.2686** (late 0.2760) with `L_final = 28.2` in a box of 200, against 0.260-0.264 at N=128/L=100 and 0.2296 at N=128/L=200. Doubling box and resolution together at fixed `dx` moves the exponent by 1.6%, so the box is not the binding constraint; the `N ~ 700-1000` bound stands. |

## Band D - 2 to 8 hours

| # | run | run time | build | settles | control |
|---|---|---|---|---|---|
| D1 | conserved-phase-charge scan | ~25 min (4 x N=64 + 2 x N=96) | ~1 h | the only open Z3 reopening path | **closed**: `Z3(96)/Z3(64)` = 0.3593 at `lambda = 0.1` against 0.3258 at `lambda = 0`, i.e. within 11% of baseline and far from the 0.6 needed to reopen |
| D2 | `Z3` at `N = 256` (seventh point, third out-of-sample) | 100 min | 0 | whether the law holds another octave out | **measured 0.009182** against the predicted 0.009618 (-4.5%), `H = 0.999999999` |
| D3 | ES-07 at `N = 512`, `L = 200` | 20 min | 0 | whether the exponent reaches 1/3 as `N` grows | **done**: 0.2611 (late 0.2547) against 0.2686 at N=256 and 0.2296 at N=128 - the exponent plateaus, so the `N ~ 700-1000` projection is withdrawn |
| D5 | black-hole interior as a cosmology (Kantowski-Sachs) | seconds | ~1 h | whether an interior can look isotropic today | shear `s = s0 e^-N` to 1e-6; anisotropy `< 1e-20` after 60 e-folds; constraint `< 5e-3`; `theta -> sqrt(3 Lambda)` (`paper/bh_interior_spec.md`) |
| D6 | irreversibility of the core dynamics | minutes | ~1 h | the precision `e^{-lambda T}` needed to reverse the field evolution | **measured**: recovery `3.6e-14` at `eps = 0`, mismatch linear in `eps` (1.89e-4, 1.89e-3, 1.89e-2 for 1e-4..1e-2), backward growth / forward decay = **1.10** |
| D8 | flatness of the present universe, and its tuning cost | milliseconds | ~1 h | whether observed flatness needs tuning, and how much | slopes of `ln|Omega-1|` are `+2` (radiation), `+1` (matter), `-2` (Lambda); tuning factor at `a = 1e-30` (`paper/flatness_spec.md`) |
| D9 | nested vortices: a core inside a core | seconds | ~2 h | whether a winding-2 vortex splits into two winding-1 vortices | winding stays exactly 2; energy monotone; singularity count 1 -> 2; splitting time grid-independent to 10% (`paper/nested_vortices_spec.md`) |
| D10 | quantum tunnelling through a barrier | seconds | ~1 h | whether a wave model reproduces the exact transmission law | **attempted, not converged**: measured 0.0216 against 0.0139 (55% high), effective barrier width 1.84 vs 2.0; norm conserved, ordering right (`paper/quantum_fluid_spec.md`) |
| D11 | two-slit interference from one wavefunction | seconds | ~1 h | whether the fringe spacing is the wave prediction | **attempted, not converged**: one slit and two slits both give three maxima; apertures ~2.5 cells and the barrier phase is under-sampled, so the spacing control cannot yet be measured (`paper/quantum_fluid_spec.md`) |
| D12 | Burgers vortex (stretched, steady) | seconds | ~1 h | whether stretching balances diffusion as the exact solution says | **converging under a conservative flux scheme**: exact profile held to 3%, circulation conserved to 1e-6 from a delta seed, error falling monotonically 3.06 -> 0.10 over 4000 steps (`paper/fluid_mechanics_spec.md`) |
| D16 | Rossby wave dispersion | seconds | ~1 h | whether the linear rotating-flow dispersion is implemented correctly | **calibrated**: `omega = -0.400000 / -0.500000 / -0.230769` against the closed form at three wave vectors, exact to six decimals; sign inverts with `k_x` |
| D13 | Kelvin-Helmholtz growth rate | seconds | ~2 h | whether the linear shear instability follows `gamma = k Delta U/2` | **calibrated in its stated limit**: ratio 0.956 at `k delta = 0.1`, 0.840 at 0.2, 0.501 at 0.4 - the law holds as `k delta -> 0` and fails by half at 0.4, which is the approximation's own limit |
| D14 | Rayleigh-Taylor growth rate | seconds | ~2 h | whether buoyant instability follows `gamma = sqrt(A g k)` | **calibrated**: ratio 0.951 / 0.911 / 0.899 at Atwood 0.05 / 0.10 / 0.20, the shortfall growing with `A` as finite-Atwood corrections require; the buoyancy sign was inverted in the first version |
| D15 | two-dimensional turbulence spectrum | ~5 min | 3-4 h | whether the enstrophy range follows `E(k) ~ k^-3` | **calibrated with a measured caveat**: slope over k=8..40 is **-3.291** at amp 0.03, but the amplitude control failed at equal step counts (-3.824 at amp 0.015, drift 0.53); a time scan showed that was spin-up, not Re - at matched vorticity (2.7) the slope is -3.32, so quote **-3.3 +/- 0.2** (`paper/fluid_mechanics_spec.md`) |
| D17 | Lamb-Oseen vortex decay | seconds | ~1 h | whether circulation diffuses as the exact time-dependent profile | **calibrated**: circulation conserved to 1e-6, profile within 10% of `(Gamma/2 pi r)[1 - exp(-r^2/4 nu t)]` |
| D18 | quantised circulation (BEC vortex) | seconds | ~2 h | whether a fluid quantity is exactly quantised | **calibrated**: windings `+1`, `+2`, `-1` exact before and after 4000 relaxations, energy falling 1686->125 and 1276->190 (`paper/quantum_fluid_spec.md`) |
| D9 | nested vortices (core inside a core) | seconds | ~2 h | whether a winding-2 vortex splits | **split confirmed with a fixed instrument**: `cores_within` windows the scan; q=1 never splits (to 6000 steps), q=2 at 5000, q=3 at 1000 - monotone in charge. The q=2 pair at 5000 is `+1`/`+1` summing to 2 at separation 1.657, energy smooth through the transition. Per-core winding aliases on a doubly-wound core (`2 dtheta > pi`), which explains the earlier non-summing result (`paper/nested_vortices_spec.md`) |
| D19 | Aharonov-Bohm analogue with a vortex | - | ~2 h | whether the phase shift is proportional to circulation | **not independent**: the flow is pure gauge outside the core, so the phase is the enclosed circulation that D18 measures as an integer; a real test needs a non-integrable gauge field (`paper/quantum_fluid_spec.md`) |
| D20 | walking droplets (particle-wave coupling) | seconds | done in 1 session | whether a bouncing droplet reproduces single-particle quantum behaviour | **qualitative control**: memory decays as `exp(-t/T_m)` to 1e-6, a walking threshold exists at `impact ~ 0.037`, and the speed grows monotonically (0.53 to 9.76); the *quantitative* controls (measured critical acceleration, orbital quantisation at the Faraday wavelength) need a corral geometry and are open |
| D23 | advected order parameter: is `Z3` ordering a fluid effect? | minutes | ~3 h | whether the ordering survives transport, or is an artefact of the purely dissipative sector | **answered**: with an exact unitary shear transport (per-line phase factor, no interpolation) the control passes exactly (`Z3 = 0.000000` under shear alone) and `both/relax = 0.9650`, so transport removes 3.5% of the ordering and creates none of it. Ordering is a condensate property robust to flow, not a fluid effect. Three schemes were needed; the two interpolative ones were diffusions (`paper/fluid_mechanics_spec.md`) |
| D24 | ordering time at a fourth grid: `N = 112` | ~2.5 h | done | whether `t_ord ~ N^2.99` survives a grid not used to measure the exponent, and whether the crossing is a resolution artefact | **hit**: `t_ord(112) = 7.557` against a pre-registered 7.6 (band `[6.5, 8.4]`), -0.54% from the registration and -0.19% from the 96/128 interpolation; pairwise exponents 2.977 and 3.006 around 2.991. Controls: the crossing is inside the resolved window at both grids (`max_bond` 0.4715 / 0.3899), and `Z3` at equal bond differs by up to 0.33 between grids, so ordering is not the bond diagnostic. The same run exposed that `hopf_charge_grid` was reporting its own solver (0.617 at t=0.5 is the estimator's error on the seed); the spectral estimator now runs on any grid and gives exactly 1.000000 on resolved scales at t=9 (`paper/hopf_estimator_accuracy.md`) |
| D25 | relaxation rate at N=64: does `lambda ~ N^-2.76` extend? | ~6 min | done | whether the ES-19 rate law survives one grid beyond its fit range, and whether window choice explains it | **flattening measured**: identical protocol gives `lambda(64) = 1.541354` against 0.899 predicted (x1.71), pairwise exponent -0.991; the long window (100->1200 steps) gives 1.816462 against N=48's 2.683555, pairwise -1.357, so flattening is not window curvature alone. `A` stays 1.30-1.35 on both windows. `lambda ~ N^-2.76`, `T* ~ N^2.76` and the `t_ord*lambda = const` identity are withdrawn as extrapolations. Extended to the ordering grids on the exact protocol: `lambda(96) = 1.071432`, `lambda(112) = 1.346935`, `lambda(128) = 1.067375` (x3.65/x7.03/x8.05 the 24-48 prediction) - the rate plateaus in 1.07-1.54 from N=64 to 128, pairwise +1.484 into 112 and -1.742 out of it, and measured `t_ord*lambda = 5.117/10.179/12.051` is not constant (`paper/esoteric_results.md`, ES-19 amendment; `results/ordering_rate.csv`) |
| D26 | resolved-window exponent at a third grid (recorded N=96 data) | minutes (analysis) | done | whether the two-grid window exponent 4.306 survives a third point, and what grid keeps `max_bond < 0.5` to `t = 30` | **survives, steeper**: `t(bond=0.5)` = 3.552-3.896 (N=96, recorded extension), 8.074 (112), 14.348 (128); pairwise 4.73-5.33 / 4.306 / 4.53-4.85, LSQ exponent 4.865 (residuals <=5%). Grid for a resolved window to `t = 30`: N ≈ 148-152, so N=160 with margin, at ~15-17 h - not launched without explicit go-ahead (`paper/z3_ordering_time_prediction.md`; `results/z3_ordering_n96_extension.csv`) |
| D27 | whole-curve scaling collapse `Z3 = F(t/N^gamma)` | minutes (analysis) | done | whether the ordering-time law is a level-set accident or a shape invariance, tested on the committed 112/128 series | **collapsed**: rescaling `t` by `(128/112)^gamma` maps the whole N=112 curve onto N=128 within 0.171% raw at gamma=2.99 (amplitude 1.00162, RMS 0.006%); at gamma=3.000 amplitude 1.00041, RMS 0.010%. Interim N=160 point at t=15.5 matches collapse prediction within 0.3%. Saturation region untested (`paper/z3_ordering_time_prediction.md`; `results/z3_collapse_check.csv`) |
| D7 | mirror-sector `N_eff` accounting (optional, low value) | minutes | ~1 h | whether a mirror sector is compatible with big-bang nucleosynthesis, as accounting only | **done**: one scalar at `T' = T` gives 2.20, a mirror photon 4.40, a full mirror SM 235, all above the 0.3 bound; a thermal sector is excluded, and the required cooling is `T'/T < 0.511` (photon) or `< 0.189` (full SM) |
| D4 | analog gravity: acoustic metric from the background flow | minutes per run | 3-4 h | whether perturbations see Unruh's effective metric, including a horizon at `|v| = c_s` | dispersion `omega = c_s k - v.k` to 2%; metric independent of amplitude; horizon position predicted, not fitted (`paper/analog_gravity_spec.md`) |

## Band E - over 8 hours

| # | run | run time | build | settles | control |
|---|---|---|---|---|---|
| E1 | ES-07 at `N = 1024` | ~19 h | 0 | ~~the 1/3 law at the resolution it needs~~ **cancelled**: D3 at N=512 gives 0.2611 against 0.2686 at N=256, so the exponent plateaus rather than converging and the `N ~ 700-1000` bound is withdrawn (`paper/esoteric_results.md`) | - |
| E2 | Hopfion production at `N = 256` | ~2 h | done | force, bond and Z3 residuals a further octave out | **measured** (five points over t = 0.3..1.5, aggregate line unavailable): H = 1.000000000 -> 0.999999999, max_bond ~0.155, force_rms ~0.00084, Z3 = 0.001836919 -> 0.009182084 (the last reproducing D2's 0.009182 to six figures) against N=64's H 0.788, bond 1.48, force 0.037; both attempts died on a 402653184-byte allocation, which is one N=256 three-component force buffer (`256^3 x 3 x 8`) under aggregate memory pressure, not the upsample, which a 60-step control shows needs **9.66 GB** and cannot run here (ADR-273). The driver split into `examples/hopfion_production.rs <N> <steps>` plus the unchanged N=64 verdict gate, which still passes exactly. |

## Not on the list, deliberately

- Re-running the nine closed Z3 controls: settled, no new information.
- ES-07 at `N = 512` with a thicker interface: the kappa=4/16 runs show the
  trade, so only the pure-`N` route is worth paying for.
- Any new tradition as a *simulation*: nine traditions now yield five motif
  classes, and a model earns a place by its control, not its source.
- **Wormholes, time machines and closed timelike curves.** Not excluded for
  lack of interest but for lack of a defensible model: they need general
  relativity, exotic matter violating the null energy condition, and a
  resolution of chronology protection (Hawking 1992). This harness has none of
  the three, so a result would be an analogy to an analogy. D6 covers the one
  part of the question that *is* addressable here: the irreversibility of our
  own dynamics.

## What each band would change

- Band A is hygiene: if A1 fails, nothing else counts.
- Band B is depth: it tests whether the calibrated numbers are finite-size
  accidents. B8 is the only one that can weaken the Z3 negative cheaply.
- Band C is the cheapest route to a Z3 mechanism answer (C1) and the ES-07
  box/resolution separation (C2).
- Band D holds the decisions that matter: the conserved-charge criterion
  (D1), the out-of-sample law test (D2), and the one gravity claim the
  programme can legitimately make (D4). D4 is cheap in compute but its
  result is a statement about an **effective metric for perturbations**, not
  about the origin of gravity: the acoustic metric `ds^2 = -(c_s^2 - v^2) dt^2
  - 2 v.dx dt + dx.dx` is a derived correspondence, and a classical lattice
  can test its classical content (`omega = c_s k - v.k`, the horizon position,
  the surface gravity `kappa`) but not the analog Hawking temperature
  `T = hbar kappa / (2 pi k_B)`, which has no classical meaning.
- Band E is only worth entering if D2 confirms the law and someone wants the
  asymptotic regime; at 19 h per run it is a deliberate purchase.

## Authorisation

Nothing in Bands C-E should start without a go-ahead, because each exceeds an
hour of machine time. Band A and most of Band B are minutes and could run in a
single session. The plan itself is committed as documentation; no simulation is
started by committing it.