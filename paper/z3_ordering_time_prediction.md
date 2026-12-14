# The ordering time at N = 128, and a pre-registered prediction for N = 256

**Status: prediction registered 2026-12-10, before the B10 `t = 30` run finished and
before any N=256 long run exists.** It is written down here so that it cannot be
fitted after the fact.

## What is measured

The B10 continuation (`examples/hopfion_n128_long.rs`, N=128, mu=20, dt=5e-4,
chunks of 0.5 time units) crosses the programme's ordering criterion
`Z3 >= 0.5` at

    t_ord(128) = 11.29   (linear interpolation between t=11.0 and t=11.5)

with the Hopf charge at that moment `H = 0.99867`, i.e. topology intact to 0.13%.
The previous record contained no N=128 crossing at all: it stopped at `t = 6`,
where `Z3 = 0.284742`. So the earlier statement 'N=128 does not cross within the
recorded window' was a statement about the window, not about the system.

## The caveat that must travel with it

This is **not** a stationarity transition. The relative energy change per chunk
is `-0.0298` at the start and `-0.0335` at `t = 12`, i.e. the field is still
relaxing at a steady fractional rate and has not reached a plateau. `Z3` grows
while the energy keeps falling, and `corr(Z3, 1-H) = 0.772` over the 24 chunks:
order and topology degradation are driven by the same relaxation. D15's lesson -
that equal steps are not equal statistical states - applies here in advance, and
the honest description is `Z3` rising during relaxation, not a phase transition
at a critical time.

## The time coordinate is volume-weighted (correction, 2026-12-12)

The long-run drivers do not integrate the continuum gradient flow directly.
`force_field` returns the gradient of `energy_terms` with respect to the
unnormalized field, and every term of that energy carries the cell volume
`dx^3` (E2, E4 and V; `src/simulation.rs`). The drivers then update

    n <- n - DT * force_field(...)

with a fixed `DT`, whereas the continuum flow is `dn/dtau = -dE/dn` with the
variational derivative. The code's gradient is therefore `vol` times that
derivative, and its nominal time `t = steps*DT` is related to the physical
gradient-flow time by

    tau = t * dx^3 = t * (L/N)^3

up to the O(dx^2) discretisation error of the stencil. This conversion applies
to the `DT*force` long drivers; `relax` divides by the global force norm, so
its `dt` is a step length rather than a physical time and the conversion does
not apply there. The drivers also clip a boundary shell and renormalize after
each step; both operations are volume-blind, so the per-step conversion is
exact up to the O(DT) Euler error and the boundary truncation. At fixed
`L = 10` this is `tau = t * 1000 / N^3`. The source fixes the conversion and
the measurement below shows `tau_ord` is constant, which is why the nominal
`t_ord` scales as `N^3`; the collapse `Z3(N,t) = F(t/N^3)` is the same
conversion, and the fixed-time decay `Z3 ~ N^-2.87` is its small-tau limit.
In physical time the ordering time is grid-independent:

| N | `t_ord` | `tau_ord = t_ord (10/N)^3` |
|---:|---:|---:|
| 64 | 1.4057 | 5.3624e-3 |
| 96 | 4.7755 | 5.3977e-3 |
| 112 | 7.5571 | 5.3790e-3 |
| 128 | 11.2866 | 5.3819e-3 |
| 160 | 22.0543 | 5.3843e-3 |

The five-grid mean is `5.381e-3` with a 0.66% spread; the four Rust grids
(96-160) spread by 0.35%, and the three grids 112/128/160 by 0.099%. The N=64
point is an out-of-sample check: the N=64 production run predates this analysis
and uses the Python driver, and its crossing `1.4057` is 0.43% below the
`1.4118` predicted from the four-grid mean (`tau_ord * 64^3 / 10^3`). Two
independent recorded signatures confirm the conversion: the raw ratio `t_ord(160)/t_ord(96) = 4.618` against
`(160/96)^3 = 4.630` (0.25%), and the first-chunk relative energy drift
`0.028673` at N=128 versus `0.014745` at N=160, ratio `1.944` against
`(160/128)^3 = 1.953` (0.44%). Data: `results/z3_physical_time.csv`. The in-repo gradient tests run at
`dx = 1` and are structurally blind to the volume factor; it is established by
the source terms and by an independent `dx != 1` finite-difference probe. A
committed `dx != 1` scaling test now pins it
(`simulation::tests::volume_factor_scales_energy_and_force_with_dx`).

Rescaling the three series into `tau` makes the continuum statement direct. Over
the common resolved range `tau = 1e-3..6e-3`, the N=112/128/160 curves agree to
0.02-0.09%: `Z3 = 0.102168/0.102160/0.102145` at `1e-3`,
`0.500073/0.499859/0.499673` at the ordering time, and
`0.545508/0.545293/0.545039` at `6e-3`. The resolved range (`max_bond <= 0.5`)
ends at `tau = 5.694e-3` (N=112), `6.676e-3` (N=128) and `7.324e-3` (N=160); the
late N=128 points beyond `6.914e-3` are outside its resolved window and are not a
continuum statement. The ordering time `tau_ord = 5.386e-3` lies inside the
common range. Data: `results/z3_tau_curve.csv`.

The corrected statements are:

- The Z3 ordering time is finite and grid-independent: `tau_ord = 5.381e-3` in
  these code units (L=10, mu=20, K=kappa=1), constant to 0.66% over N=64..160
  (0.35% over the four Rust grids).
- `t_ord(256) = 90.3` is not a prediction; it is `tau_ord * (256/10)^3` by
  construction. An N=256 ordering-time run would confirm arithmetic, not
  dynamics.
- The fixed-time `Z3 ~ N^-2.87` is the small-tau expansion of `F(tau)`: at fixed
  nominal `t`, `tau -> 0` as `N -> infinity`, so `Z3 -> 0` by construction.
  This resolves the ADR-198 reading that the order parameter has no continuum
  limit; in `tau` it does.
- The resolved-window law `t_bond ~ N^4.3` is a genuine resolution statement:
  in physical time `tau_bond ~ N^1.3`, i.e. finer grids stay resolved longer.

## What the Z3 order is: density-weighted and finite-range

The final N=160 checkpoint (`t=30`, `tau=7.324e-3`) lets the order parameter be
dissected. The weighted `Z3 = 0.630932` matches the recorded value exactly, but
the unweighted phase order is only `0.444966`: the measure is carried by the
dense 19% of sites (`rho^2 > 0.5`, median `rho^2 = 0.0011`). One vacuum holds
76.3% of the weighted density (63.3% unweighted); the other two are symmetric at
11.9% each (18.4/18.3% unweighted). The weighted nearest-neighbour wall fraction
is `2e-5`, so the phase rotates smoothly rather than forming sharp Z3 domains.
The connected autocorrelation falls to 1/e at 20.9 cells = **1.31 physical units
(0.13 L)**; at N=112 (`tau=6.41e-3`) it is 1.28, and the under-resolved N=128 at
`tau=1.43e-2` gives 1.88. The Z3 order is therefore a density-weighted,
finite-correlation-length smooth alignment, not a bulk condensate or a sharp
domain mosaic. Data: `results/z3_domain_structure.csv`.

**Vacuum-binning correction (2026-12-12).** The vacuum index must use `phi`,
not `3phi`: the three vacua differ by `phi -> phi+2pi/3`, under which `3phi` is
invariant, so the per-vacuum fractions reported above were mislabeled. With
`k = floor(mod(phi+pi/3,2pi)/(2pi/3))%3`, the N=160 field has weighted vacua
`0.3333/0.3333/0.3333` (N=112: `0.3334/0.3333/0.3333`). The Z3 order is
symmetric phase coherence, not a single-vacuum selection; the Z3 magnitude,
`xi`, the wall fraction and the density weighting are unaffected. Data:
`results/z3_vacuum_correction.csv`.

**Domain test (2026-12-12).** With the correct vacuum labels, the N=160, N=112
and analytic-N64 states each have exactly three 26-connected components (one per
vacuum) of volume ~1/3, and the wall fraction is 0.0130/0.0187/0.0318. The
splitmix quench also has three percolating components but a wall fraction of
0.644-0.648, nearly constant from t=1.8 to 4.2 while `Z3w` grows
0.367 -> 0.604. The Z3 order is a percolating three-color labyrinth: the phase
coherence sharpens at the vacuum values without domain coarsening. The
component test is non-periodic (boundary caveat). Data:
`results/z3_domain_test.csv`.

**Long quench (t=9.6).** Extending the splitmix seed-1 run: `Z3w 0.604 ->
0.798`, the weighted phase wall `0.460 -> 0.272`, but the vacuum-label wall
stays `0.645 -> 0.641`, the 26-connected components go 3 -> 4 and `xi` stays
0.63 cells. The order grows by sharpening the phase at the vacuum values inside
a pinned three-color labyrinth; there is no domain coarsening. The correct-bin
vacua stay `0.348/0.332/0.320` (a slowly growing ~9% excess of vacuum 0). Data:
`results/z3_quench_splitmix.csv`, `results/z3_domain_test.csv`.

**Saturation test (t=15).** Extending seed 1 to t=15: `Z3w 0.798 -> 0.858`,
still rising (the increments are 0.0028 per 0.3 at t=15), so no saturation is
reached and the estimated asymptote is ~0.9. The label wall stays pinned
(`0.641 -> 0.636`), the 26-connected components return to 3, and `xi` is 0.62
cells. The correct-bin vacua are `0.354/0.331/0.315` (the vacuum-0 excess grows
to 6.1%). The quench keeps sharpening the phase inside the pinned labyrinth;
the analytic seed's `Z3w=0.63` is not a ceiling. Data:
`results/z3_quench_splitmix.csv`, `results/z3_domain_test.csv`.

**Saturation test (t=20).** Extending seed 1 to t=20: `Z3w 0.858 -> 0.887`,
still rising (0.0014 per 0.3), so no plateau is reached and the asymptote is
~0.91. The label wall stays pinned (`0.636 -> 0.631`), the components go
3 -> 4 (vacuum 2 splits) and `xi=0.62` cells. The correct-bin vacua drift to
`0.359/0.330/0.311`: the vacuum-0 excess grows to 7.8% but the other two
persist. The quench keeps sharpening inside the pinned labyrinth; the vac0
excess is a slow drift, not a selection. Data:
`results/z3_quench_splitmix.csv`, `results/z3_domain_test.csv`.

**Label correlation: lattice-scale quench vs large-domain analytic seed.** The
vacuum-label autocorrelation `C(r) = P(same label at distance r) - 1/3`
separates the two states. At N=64 the splitmix quench is nearly uncorrelated by
r=1-2 cells: `C/C0 = 0.02` at r=1 (t=1.8) and `0.04-0.06` at r=1-3 (t=20),
integral 0.04 and 0.20. The analytic states keep `C/C0 = 0.93-0.97` at r=1 and
`0.48-0.77` at r=12 (integral 8.3-10.4 at N=64/112/160). The quench's
three-color texture is therefore a lattice-scale percolating structure, not a
large-domain labyrinth; the analytic seed has large domains. The complex Z3 is
real in every case (`|Im| <= 1.4e-3`, arg ~0): no chiral twist. Data:
`results/z3_label_correlation.csv`.

**N-independence (N=112).** A splitmix periodic quench at N=112 to t=1.8 has
label wall `0.6502` (vs `0.6476` at N=64), label `C/C0=0.02` at r=1 and integral
0.034 (vs 0.02/0.036), and three percolating components (largest 0.338). The
lattice-scale texture is therefore N-independent, not a box artifact. The
weighted Z3 at t=1.8 is `0.064` at N=112 vs `0.367` at N=64, consistent with the
volume-time law (`tau=1.28e-3` vs `6.87e-3`). Data:
`results/z3_n112_quench.csv`, `results/z3_label_correlation.csv`.

**Seed independence.** Extending seed 2 to t=9.6: `Z3w=0.7982` (seed 1
0.7977), weighted wall 0.2707 (0.2722), `Z3u=0.6513` (0.6520), label wall
0.6392 (0.6412), `xi=0.63` cells, and vacua `0.3460/0.3359/0.3181` (seed 1
`0.3483/0.3321/0.3195`). The ordering curve and the label texture agree, but
ADR-318 traces the vacuum-0 excess to the random-field generator, not to the
lattice. Data: `results/z3_quench_splitmix.csv`, `results/z3_domain_test.csv`.

**Generator correction (ADR-318).** The t=0 random field already has
`0.3554/0.3248/0.3199` and wall `0.665 ~ 2/3`: the vacuum-0 excess is seeded,
not dynamical. Independent uniform `[-1,1]` components give an azimuth biased
toward the square diagonals, and the vacuum-0 bin `(-60,60)` captures two
diagonal peaks (`+-45 deg`) vs one each for the other bins. An isotropic
Gaussian direction (Box-Muller) gives `0.3338/0.3322/0.3340` at t=0, and a
fresh quench stays `0.3340/0.3318/0.3342` through t=1.8 with the same
`Z3w=0.366` and wall `0.648`. The dynamics is Z3-symmetric.

**Analytic extension (t=10.8).** Extending the smooth analytic seed: `Z3w
0.607 -> 0.9956`, with the wall pinned at `0.0320` and the weighted vacua at
`0.3328/0.3337/0.3335` (t=9.9..10.8 all ~0.995). The initial condition sets the texture (analytic wall
0.0024 -> 0.032; random wall 0.667 -> 0.65) and the dynamics only sharpens the
phase: the smooth state reaches near-complete coherence in large domains, the
random state a ~0.9 coherence in a lattice-scale frozen texture. Data:
`results/z3_generator_check.csv`, `results/z3_analytic_ext.csv`.

**Texture energy.** The exact per-site energy density (`E2+E4+potential`,
`mu=20`) separates the two states: the analytic seed at t=9.6 sits at
`1.30e-3` (E2 `1.16e-3`), the quench at `9.53e-2` (E2 `8.22e-2`), a factor 73
dominated by the gradient term. At t=20.1 the quench is `7.42e-2` (59x the
analytic t=10.8); it fell from `1.48e-1` at t=1.8, a factor 2, with no
coarsening. The smooth state is a deep basin; the random texture is a
high-energy lattice-scale state that relaxes slowly. Data:
`results/texture_energy.csv`.

**Corrected-generator long quench.** The isotropic-generator quench reaches
`Z3w=0.7982` at t=9.6 (old uniform-generator 0.7977) and `0.8867` at t=20.1
(old 0.8867), with walls `0.6394` and `0.6290` (old `0.6412`/`0.6308`). The
weighted vacua stay near 1/3: `0.3354/0.3316/0.3330` at t=9.6 and
`0.3378/0.3312/0.3310` at t=20 (old biased `0.3483/0.3321/0.3195` and
`0.3594/0.3299/0.3107`). The residual asymmetry is 0.6% vs the old 8.7%;
`Z3w`/wall are generator-independent. At t=24.0 the quench reaches
`Z3w=0.9013` (wall `0.6261`, weighted vacua `0.3382/0.3315/0.3302`) and is
still rising; a single-exponential fit to t<=24 gives `0.894` and sits
systematically below the late points, so the asymptote is >0.894 and the
approach is non-exponential. The N=112 fixed-generator field at
t=0.3 has wall `0.6539` and weighted vacua `0.3331/0.3335/0.3334`
(`Z3w=0.0155`, versus `0.0925` at N=64, the volume-time ratio). Seed 2
reproduces the t=1.8 point
(`Z3w=0.3675` vs seed 1 0.3664, wall `0.6476` vs 0.6479, vacua
`0.3352/0.3330/0.3318`). The old vacuum columns are retracted. Data:
`results/z3_quench_gauss.csv`, `results/z3_seed2_gauss.csv`.

**Corrected-generator endpoint (t=30).** Chunk 88 was retried after a
transient host exit-101 and chunks 89-100 completed the series:
`Z3w=0.9172` at t=30.0 (wall `0.6204`, weighted vacua
`0.3392/0.3323/0.3285`), still rising `~0.0022/unit`. A refit to the full
series rejects the single exponential (`A=0.9098`, RMS 0.0093, residual
`-0.0092` at t=30). The pre-registered DH-1 two-time-scale form
(`A - a e^{-t/tau_f} - b e^{-t/tau_s}`, ADR-330) fits the whole series at
RMS `1e-4`: `A=0.9507`, `tau_f=3.00`, `tau_s=15.5`. The wall does not share
the slow clock: its single-exponential fit runs to the 40-unit grid edge, so
the lattice-scale texture is nearly frozen while the phase order relaxes on
`tau_s`. A stretched exponential (`beta=0.55`) is an adequate one-scale
summary (RMS 0.0024) but the two-scale form is exact. The `t=30` metric rows
are reproducible with `examples/z3_domain_metrics.rs` (it reproduces the
recorded t=25.2/t=26.1 rows exactly). Data:
`results/z3_quench_gauss.csv`, `results/z3_asymptote_fit.csv`.

**Out-of-sample test of DH-1 (t=36).** Before any further run, the t<=30
two-scale fit predicted `Z3w(33.0)=0.9233` and `Z3w(36.0)=0.9281`; the driver
chunk bound was raised to 120 and chunks 101-120 measured `0.92338` and
`0.92868` (deviations `+8e-5` and `+6e-4`). The refit over the extended
series barely moves (`A=0.9508`, `tau_f=3.00`, `tau_s=15.50`), so the
two-scale form holds out of sample. The wall keeps its own clock
(`0.6201 -> 0.6154`) and the weighted vacua drift slowly to
`0.3401/0.3334/0.3265` (2.0% vacuum-0 excess, still a drift, not selection).
Data: `results/z3_quench_gauss.csv`, `results/z3_asymptote_fit.csv`.

**The time series: symmetric phase coherence, not vacuum selection.** Six
chunked N=64 checkpoints (`t=0.3..1.8`, `tau=1.14e-3..6.87e-3`; the weighted Z3
reproduces the recorded production rows exactly) show `xi` constant at 8.1-8.3
cells = 1.26-1.30 physical units across the ordering, while the unweighted order
grows from 0.074 to 0.435. Under the corrected vacuum bins (ADR-310) the
per-vacuum fractions stay ~1/3 at every checkpoint, so the earlier
`dominant-vacuum 0.402 -> 0.744` reading was the `3phi` binning artifact and is
retracted. The weighted wall fraction stays below 0.8%. The order therefore grows
by phase coherence at all three vacua within a fixed correlation length, not by
vacuum selection or coarsening. The N=128 late point (`xi=1.88` at
`tau=1.43e-2`) is at a much later time and under-resolved, so it does not
establish coarsening. Data: `results/z3_domain_timeseries.csv` (the vacuum
columns predate the correction; see `results/z3_vacuum_correction.csv`).

**The seed sets the direction and the length.** The analytic N=64 seed already
has `Z3_weighted = 0.000000000` and weighted vacuum fractions
`0.3329/0.3335/0.3337` (symmetric), but its unweighted phase count is biased
`0.4051/0.3014/0.2935`. The first checkpoint's weighted fractions
(`0.4019/0.2989/0.2992`) match that unweighted bias to ~1%, and the seed's
connected-correlation length is already 8.19 cells = 1.28 physical units, the
value the ordered state keeps. The weighted order is therefore zero at the seed
and grows dynamically, but its direction follows the seed's unweighted phase
bias and its correlation length is already set; this is seeded amplification,
not a spontaneous fluctuation or coarsening. Data: `results/z3_seed_structure.csv`.

## The prediction

The exponents below are nominal-time exponents; the volume-time correction above
supersedes their dynamical interpretation.

Two measured laws combine. At fixed time the order parameter decays as
`Z3 ~ N^-2.87`, and at fixed N it grows as `Z3 ~ t^p`. Setting `Z3(N, t_ord) =
0.5` gives

    t_ord(N) ~ N^(2.87 / p).

The exponent `p` is not settled: it starts at `0.998` and has fallen to `0.810`
by `t = 12`, with a global fit of `0.965`. The prediction is therefore a band,
not a number:

| p used | implied exponent | t_ord(256) |
|---:|---:|---:|
| 0.97 | 2.96 | **88** |
| 0.90 | 3.19 | **103** |
| 0.81 | 3.54 | **131** |

**Prediction: an N=256 run of the same physics crosses `Z3 = 0.5` between
`t = 88` and `t = 131`, i.e. 8-12 times later than N=128.**

**Falsification.** A crossing outside `[80, 145]` refutes the combination of the
two laws, and the direction of the miss is informative: too early means the
fixed-time decay exponent is too steep (the ordering signal is a finite-size
effect), too late means `p` is still falling and the growth genuinely saturates
below the threshold at large N.

The practical consequence is that the continuum statement is a timescale
statement with a measured anchor rather than an extrapolation from one grid:
`t_ord` is 11 at N=128 and of order 100 at N=256, so no finite time reaches order
in the continuum limit, while every finite grid does order eventually.


## The exponent measured directly, and the check it passes

Two measured crossing times now exist, so the ordering-time exponent can be
measured instead of derived:

| N | t_ord | source |
|---:|---:|---|
| 96 | 4.776 | recorded N=96 extension, linear interpolation of the crossing |
| 128 | 11.29 | this run, interpolated between t=11.0 and t=11.5 |

    exponent = ln(11.29 / 4.776) / ln(128 / 96) = 2.991

That is a **direct** measurement from two grids. The same exponent predicted from
the two independent laws is `2.87 / p`, and with the growth exponent measured on
this run (`p = 0.9649` globally over `t = 0.5..12`):

    predicted exponent = 2.87 / 0.9649 = 2.974

so the direct and predicted exponents agree to **0.6%**. This is a genuine
self-consistency check rather than a fit: the fixed-time decay exponent (`-2.87`,
from a four-point, pre-registered N-scan), the growth exponent (`0.965`, from one
long run) and the ordering-time exponent (`2.99`, from two independent runs) are
three separately measured numbers, and they close on each other.

**Sharpened prediction.** With the direct exponent,

    t_ord(256) = 11.29 x 2^2.991 = 89.7
    t_ord(192) = 11.29 x 1.5^2.991 = 38.0

so the earlier band `[88, 131]` collapses to **89.7 for N=256** (the low end of
the band), and the falsification band tightens to `[85, 95]`.

**Caveats.** Two grid points give a two-point exponent, which has no error bar of
its own; the N=96 crossing comes from a different run with linear interpolation,
and the N=128 crossing is itself still in flight at `t = 12.5`. If the growth
exponent keeps falling past `t = 12`, the *late* exponent differs from the
global one used here, and the N=256 prediction moves up toward the band's top.


## Amendment written at t = 19, before the run finished

Two things are now measured that change the prediction above, and they are
recorded here while the run is still in flight.

**1. The growth exponent is not constant.** The local exponent falls almost
linearly in time:

| window | p |
|---|---:|
| 0.5-1.5 | 0.998 |
| 4.5-5.5 | 0.960 |
| 9.5-10.5 | 0.852 |
| 14.5-15.5 | 0.699 |
| 17.5-18.5 | 0.599 |

with a linear fit `p(t) = 1.075 - 0.0247 t`. So `Z3 ~ t^p` is a *local*
approximation, not a law, and the identity `t_ord ~ N^(2.87/p)` inherits that
weakness. This is the same trap D15 taught: a fitted exponent is only as good as
the window it was fitted on.

**2. The pre-registered band will probably be missed.** Evaluating the identity
with the late-time exponent gives

| p used | exponent | t_ord(256) |
|---:|---:|---:|
| 0.965 (global, as registered) | 2.97 | 89.7 |
| 0.635 (last 4 units) | 4.52 | 259 |
| 0.600 (last 2 units) | 4.79 | 312 |

so the registered band `[85, 95]` is expected to fail, and to fail **high**. The
document already named this outcome: *'too late means p is still falling and the
growth genuinely saturates below the threshold at large N.'* Holding to that
reading, the correct statement is not `t_ord ~ N^3` but
`Z3` grows with an exponent that decays, so the ordering time is not a power law
at all and the N=256 extrapolation is not meaningful without a model for `p(t)`.

**3. The mechanism is now visible, and it is not ordering.** The per-chunk
increments behave oppositely:

```text
dZ3 per 0.5: +0.01521 +0.01472 +0.01423 ... +0.01096   (declining by 4.7e-4/step)
dH  per 0.5: -0.00202 -0.00269 -0.00359 ... -0.02651   (growing by a factor 1.33/step)
```

`Z3`'s increment reaches zero at `t ~ 30.7`, so the order parameter peaks near
`Z3 ~ 0.78`; `H`'s decay is accelerating so strongly that it must vanish well
before `t = 30`. **Projection (REFUTED below - the charge is intact at resolved scales): order saturates at about 0.78 while the Hopf charge
is destroyed.** If that holds, the coexistence seen at `t = 11.3` is a window, not
a state, and claim 15's answer at N=128 is that the texture *unwinds into* the
ordered phase rather than coexisting with it.


## Is the deceleration physical, or the grid? (measured at t = 20.5)

This matters more than the peak value, because a deceleration caused by an
under-resolved field is not a statement about the model.

The field's own resolution diagnostic answers it in two parts.

**While the field is resolved, the exponent already falls.** Restricting to the
chunks with `max_bond <= 0.5` - the last of which is `t = 14` - the local
exponent goes from `0.998` at `t = 1.5` to `0.748` at `t = 14`. So the
deceleration is not an artefact: it begins and largely occurs while the field is
resolved.

**Once the field is under-resolved, the deceleration deepens.** `max_bond` passes
1.0 at `t = 18.56` and reaches `1.484` by `t = 20.5`, and over all 40 chunk
increments

    corr(dZ3, max_bond) = -0.857

so the slowing growth is strongly coupled to the loss of resolution. At `t = 19`,
with `max_bond > 1`, the local exponent is `0.583`.

**Consequence for the projection.** The peak estimate `Z3 ~ 0.854` at `t ~ 31` is
fitted mostly through the under-resolved regime, so it is an upper bound of
doubtful standing rather than a prediction. The defensible statements are the two
measured ones: the exponent falls from 1.0 to 0.75 while resolved, and the last
third of the series is under-resolved so its quantitative trend is not physical.
A clean late-time law needs `max_bond < 0.5` at `t = 30`, which at N=128 would
require a finer grid or a renormalised core - i.e. the run as configured cannot
settle the asymptotic question, only the window.

## The Hopf charge was never destroyed: the loss is the Nyquist band

The projection recorded above - *order saturates while the Hopf charge is
destroyed* - is **refuted by a direct measurement on the field itself**, and this
section replaces it.

At `t = 22.0` the full-band estimator reports `H = 0.624496`, which is what the
series shows and what the projection was based on. Low-passing that same snapshot
and recomputing the charge (`examples/hopf_charge_lowpass.rs`):

| cutoff | H |
|---|---:|
| `kc = 2` | 0.038 |
| `kc = 4` | 0.999923 |
| `kc = 6 .. 24` | **1.000000** |
| `kc = 32` | 0.999846 |
| `kc = 48` | 0.996603 |
| full band | 0.624496 |

So the charge is **exactly unit** on every scale from 6 to 24 grid modes, and the
entire apparent loss is confined to `kc = 48..64` - the Nyquist band of a 128^3
grid. The same snapshot has `max_bond = 1.591`, i.e. the core is under-resolved by
more than one grid cell, so the high-$k$ band is where the grid cannot represent
the field at all.

**Cross-check.** The loader in the analysis example reproduces the run's own
reported value to six figures (`0.624496` against `0.624495636`), so the
disagreement is with the *interpretation* of that number, not with the number.

**Consequences.**

1. At N=128, at `t = 22`, order (`Z3 = 0.778659`) and topology (`H = 1.000000` on
   resolved scales) **do coexist**. The earlier 'the texture unwinds into the
   ordered phase' reading was the grid, not the dynamics.
2. In this series `H`'s decline is a *resolution diagnostic*, not a physical
   decay: it measures how much of the field has been pushed below the grid scale.
   It should not be quoted as a topological charge after the core becomes
   under-resolved.
3. The correct statement of claim 15 at N=128 is therefore the strong one: the
   order parameter grows to at least 0.78 while the resolved Hopf charge stays at
   1, within a window set by resolution rather than by topology.

**Robustness: a second, later snapshot.** The same measurement one time unit later,
when the full-band number has fallen further, gives the same answer:

| snapshot | `H` full band | `H` at `kc = 6..16` | `kc = 24` | `kc = 48` |
|---|---:|---:|---:|---:|
| `t = 22.0` | 0.624496 | 1.000000 | 0.999987 | 0.996603 |
| `t = 23.0` | 0.528071 | 1.000000 | 0.999962 | 0.994308 |

so the full-band number falls by 0.096 while the resolved charge does not move:
it is exactly 1.000000 in both snapshots. The decay is entirely in the unresolved
band, and it deepens as `max_bond` grows (1.591 at `t = 22`, 1.623 at `t = 23`).

## Measured outcome of the t = 30 run (complete: 60 chunks)

The run finished at `t = 30.0` with all sixty chunks. The measured values, and the
fate of each projection:

| quantity | projected at `t = 19` | measured at `t = 30` | verdict |
|---|---|---|---|
| `Z3` | peak ~0.854 near `t = 31` | **0.872289**, still rising | close; peak now ~0.896 at `t = 36.5` |
| `H` full band | 0 at `t ~ 29.2` (linear fit) | **0.191088** | **wrong** - it levelled off |
| `H` resolved (`kc <= 24`) | - | **1.000000** | topology intact |
| `max_bond` | - | 1.751 | heavily under-resolved |

`Z3` crosses 0.8 at `t = 23.36` and is still climbing at `t = 30`; the increment fit
puts the peak at `0.896` near `t = 36.5`, beyond the run's end. The exponent is
still not constant - `p(t) = 1.1015 - 0.0281 t`, reaching zero at `t = 39.2` - so
there is no power law to report, only a measured curve.

**The decisive measurement at the end of the run.** At `t = 30`, with the full-band
estimator reading `0.191088`, the low-passed charge is

| cutoff | H |
|---|---:|
| `kc = 4` | 0.836528 |
| `kc = 6 .. 8` | **1.000000** |
| `kc = 12` | 0.999995 |
| `kc = 24` | 0.999551 |
| `kc = 48` | 0.964054 |
| full band | 0.191088 |

so even at the end of a run whose core is under-resolved by 1.75 grid cells, the
resolved field carries **exactly unit Hopf charge**. The linear extrapolation that
predicted `H = 0` at `t = 29.2` was an extrapolation through the unresolved band,
and its failure is the clearest single lesson of the run.

**Final statement for claim 15 at N=128.** The order parameter rises from 0.024 at
`t = 0.5` to 0.872 at `t = 30`, crossing 0.5 at `t = 11.29` and 0.8 at `t = 23.36`,
while the resolved Hopf charge stays at 1 throughout. Order and topology coexist for
at least nineteen time units after the crossing. What the run cannot say is what
happens next, because from `t = 14.35` the core is resolved by less than two grid
cells and from `t = 18.56` by less than one.

## Pre-registered test at N = 144 (written before the run)

The 256 point is unaffordable here (70 h), so the ordering-time law is tested at the
cheapest grid that still crosses: N=144 costs ~0.33 s/step, and the prediction is

    t_ord(144) = 11.29 x (144/128)^2.99 = 16.05

with the band from the measured exponent uncertainty: `2.762` gives 15.6 and `3.54`
gives 17.1, so

**Prediction: `Z3` crosses 0.5 at `t_ord(144) = 16.3 +- 0.8`, falsification band
`[14, 18]`.** The run goes to `t = 20` so the crossing is inside the window.

Secondary, weaker prediction: the fixed-time law applied at `t = 20` would give
`Z3(144) = 0.742 x (144/128)^-2.87 = 0.53`, but that law was measured at `t = 1.5`
and this is an extrapolation to `t = 20`, so it is recorded as a cross-check with a
wide tolerance rather than as a test.

**What each outcome means.** Landing in `[14, 18]` confirms the ordering-time law at
a fourth grid with a prediction made in advance, and promotes `t_ord ~ N^3` from a
two-point fit to a law. Missing **low** means the fixed-time decay is steeper than
measured (finite-size domination). Missing **high** means the exponent keeps falling,
the ordering saturates, and the negative hardens.

### The N=144 attempt failed, and the grid moves to 112

The N=144 run died at the end of its first chunk (18 minutes in) with
`spectral solver needs a power-of-two grid`: 144 is not a power of two, and
`hopf_charge_spectral` requires one. That limitation was already recorded in this
project's notes and it was ignored when the grid was chosen - the run cost half an
hour to learn what the documentation said.

The estimator is replaceable (`hopf_charge_grid` works at any `N`), but N=144 at the
measured rate of ~1 s/step needs 11 hours. The grid therefore moves to **N = 112**,
which is still a new point, costs ~0.47 s/step, and crosses at

    t_ord(112) = 11.29 x (112/128)^2.99 = 7.57

with the exponent spread giving `[7.04, 7.81]`.

**Re-registered prediction: `t_ord(112) = 7.6`, falsification band `[6.5, 8.4]`,**
run to `t = 9`. This replaces the N=144 registration, which never produced a
measurement.

## Measured outcome at N = 112 (complete: 18 chunks, t = 0.5 .. 9.0)

The registered prediction was `t_ord(112) = 7.6`, falsification band `[6.5, 8.4]`.
The run crossed 0.5 between `t = 7.5` (`Z3 = 0.496959`) and `t = 8.0`
(`Z3 = 0.523565`):

    t_ord(112) = 7.557

which is **-0.54% from the registered number** and -0.19% from the value the
96/128 exponent interpolates to (7.572). The law survives a fourth grid.

| pair | exponent |
|---|---:|
| 96 -> 112 | 2.977 |
| 112 -> 128 | 3.006 |
| 96 -> 128 (unchanged) | 2.991 |
| least squares, three points | 2.988 |

with residuals `-0.16%` at N=112 and `+0.09%` at N=128 against the three-point fit.
`t_ord(256)` therefore stays at 89.5-89.7 and the `[85, 95]` band is unchanged.

**What kind of test this is, stated honestly.** N=112 lies *between* the two grids
the exponent was measured on, so this is an interpolation test, not an
extrapolation. It says the exponent is constant across `N = 96..128`; it does not
reach the 256 point, which still needs ~70 h and remains the programme's one
predicted-but-untestable number.

## The crossing is not the grid - and this was checked, not assumed

At both grids the crossing happens while the core is still resolved:

| grid | `t_ord` | `max_bond` at the crossing | `max_bond = 0.5` reached at |
|---:|---:|---:|---:|
| 112 | 7.557 | 0.4715 | t = 8.07 |
| 128 | 11.29 | 0.3899 | t = 14.35 |

so the order parameter reaches 0.5 *before* the field leaves the resolved window on
both grids, and the measurement is not taken in the debris.

The alternative explanation - that `Z3` is really a function of `max_bond`, i.e.
that the crossing is triggered by the core shrinking to a fixed number of cells -
is **refuted by the two series directly**: at equal bond the two grids disagree,

| `max_bond` | `Z3` at N=112 | `Z3` at N=128 | difference |
|---:|---:|---:|---:|
| 0.35 | 0.0865 | 0.4169 | -0.330 |
| 0.40 | 0.3815 | 0.5144 | -0.133 |
| 0.45 | 0.4740 | 0.5669 | -0.093 |
| 0.50 | 0.5273 | 0.6017 | -0.074 |

by far more than any measurement error. So ordering is not a relabelling of the
resolution diagnostic: the same bond carries different order on different grids, and
the extra dependence is on time and N, which is what the exponent is measuring.

## The N=112 charge, re-measured with the right estimator

The first run of this driver reported `H = 0.6168` at `t = 0.5` and was read as a
charge. It was not: that is `hopf_charge_grid`'s error on the N=112 analytic seed
(0.617073, measured separately), and the estimator defect is documented in
`paper/hopf_estimator_accuracy.md`. Low-passing the surviving `t = 9` checkpoint and
recomputing with the exact spectral estimator gives

| cutoff | H |
|---|---:|
| `kc = 2` | 0.047054 |
| `kc = 4` | 0.999898 |
| `kc = 6 .. 32` | **1.000000** |
| `kc = 48` | 0.999169 |
| full band (`kc = 56`) | 0.991661 |

so at N=112, at `t = 9`, with `Z3 = 0.573565` (past the crossing at 7.557), the
resolved Hopf charge is **exactly unit**. Claim 15's coexistence statement now
holds at two grids rather than one, and the apparent 0.617 was an instrument.

**The lesson, which is the same one as the Nyquist finding.** The charge was never
missing. First a high-pass artefact at N=128 made it look destroyed; then a
low-order Poisson solver at N=112 made it look destroyed at t=0.5. Both times the
number that looked physical was a property of the estimator, and both times the
control that caught it was a field whose answer is known in advance.


## The fixed-time exponent is a function of time too (measured, two grids)

The four-grid scan that produced `Z3 ~ N^-2.87` was taken at `t = 1.5`. The two
series that now exist at N=112 and N=128 let the same exponent be measured at every
half time unit:

| `t` | `d ln Z3 / d ln N` |
|---:|---:|
| 1.5 | -2.981 |
| 2.0 | -2.968 |
| 3.0 | -2.933 |
| 4.0 | -2.884 |
| 5.0 | -2.822 |
| 6.0 | -2.748 |
| 7.0 | -2.664 |
| 8.0 | -2.569 |
| 9.0 | -2.467 |

a linear drift `= -3.138 + 0.0693 t` (maximum residual 0.053). So the surviving
fixed-time law is **a statement about `t = 1.5`**, not an invariant: by `t = 9` the
same measurement reads `N^-2.47`, and it is still rising.

This is the mirror of `p(t)` falling, and it resolves an apparent contradiction: the
ordering-time exponent stays near 3 even though both of its ingredients drift,
because the two drifts cancel in the ratio `2.87/p` (ADR-291). The consequence for
claim 15 is that the ordering-time statement is the sturdier of the two - it is a
ratio of measured curves - while `Z3 ~ N^-2.87` should always be quoted with its
time.

**What this costs.** The programme's summary line "one law survived" has to become
"one law survived `t = 1.5`, and it drifts". That is a weaker sentence, and it is
the one the data support.


## Is the growth exponent grid-independent? Almost

If `Z3(N, t)` factorised exactly as `f(N) g(t)`, then `t_ord ~ N^gamma` would
follow exactly and there would be nothing left to explain. The two series measure
`p(t)` on different grids at the same time:

| `t` | `p(112)` | `p(128)` | ratio |
|---:|---:|---:|---:|
| 1.5 | 0.6870 | 0.6899 | 0.996 |
| 3.0 | 0.3256 | 0.3312 | 0.983 |
| 5.0 | 0.1836 | 0.1926 | 0.953 |
| 7.0 | 0.1203 | 0.1322 | 0.910 |
| 8.5 | 0.0912 | 0.1049 | 0.869 |

So the factorisation is good to 0.4% at `t = 1.5` and degrades to 13% by `t = 8.5`,
in the direction that a later crossing at larger N requires (the N=128 curve is
behind at the same time). The ratio law `t_ord ~ N^(2.87/p)` is therefore an
approximation whose error grows with time, not an identity - which is why the
direct four-point crossing exponent (2.99) is the number worth quoting and the
two-law derivation is a consistency check.


## The resolved window at a third grid (recorded N=96 data, no new run)

The window exponent `4.306` above rested on two grids. The recorded N=96
extension (`results/hopfion3d_extension.json`, same mu and dt) already contains
the bond series at `t = 1.5, 3.0, 4.5, 6.0`:

`0.418178, 0.462797, 0.563835, 0.857268` (`results/z3_ordering_n96_extension.csv`).

| N | `t` at `max_bond = 0.5` | source |
|---:|---:|---|
| 96 | 3.552 (linear) / 3.896 (quadratic) | recorded extension rows |
| 112 | 8.074 | `results/z3_ordering_n112_series.csv` |
| 128 | 14.348 | `results/z3_ordering_n128_series.csv` |

The N=96 rows are spaced 1.5 apart (vs 0.5 at 112/128) and bond growth is
convex there (increments 0.045, 0.101, 0.293), so the linear crossing is a
lower bound and the quadratic through the three points an upper estimate.
Either way the pairwise window exponents are:

| interval | linear | quadratic |
|---|---:|---:|
| 96 -> 112 | 5.326 | 4.727 |
| 112 -> 128 | 4.306 | 4.306 |
| 96 -> 128 | 4.853 | 4.531 |

A three-point least-squares fit (linear point) gives `t_window ~ N^4.865` with
residuals -2.2%, +5.0%, -2.6%. The grid that keeps `max_bond < 0.5` to `t = 30`:

| method | N |
|---|---:|
| LSQ three-point | 148 |
| anchored at 128, exponent 96->128 (linear) | 149 |
| anchored at 128, exponent 112->128 | 152 |

so **N ≈ 150**, insensitive to the interpolation choice. At the lowest exponent
(4.306) N=152 gives `t_window = 30.1` - no margin - so a serious run would use
N=160 (`t_window` predicted 37-43), at roughly 15-17 h for 60 chunks. That run
is not launched here: it is the programme's last multi-hour item and needs an
explicit go-ahead with the cost attached.


## Pre-registered N=160 test (written before chunk 1, 2026-12-11)

Driver `examples/hopfion_n160_long.rs`, 60 chunks to `t = 30`, launched with
explicit user go-ahead after the costs above were stated (~15-17 h).

**Ordering time.** From the 128 anchor and the four-grid exponent,
`t_ord(160) = 11.29 x (160/128)^2.99 = 22.0`. The exponent's own spread is
negligible; the band allows for the measured drift in `p(t)`:

**Prediction: `t_ord(160) = 22.0`, band `[20, 24]`.**

**Resolved window.** `t(bond = 0.5)` at N=160 by the three variants:
37.5 (exponent 4.306), 42.4 (4.853), 43.6 (LSQ anchored scale).

**Prediction: `max_bond < 0.5` at `t = 30`** (margin at least 7 time units
under the lowest exponent), and the resolved Hopf charge at `t = 30` is 1
(measured by low-passing the final checkpoint if the full-band value drops).

**Falsification.** A crossing outside `[20, 24]` breaks the ordering-time law
at a larger grid, out of sample. `bond >= 0.5` before `t = 30` breaks the
window law on the high side. A crossing inside the band with the window intact
extends resolved coexistence to at least 8 time units past the crossing
(22 -> 30), against 3.1 at N=128.


## The whole curve collapses: `Z3 = F(t/N^gamma)` (measured)

Stronger than the crossing-time law: rescaling time by `(128/112)^gamma` maps
the entire N=112 curve onto the N=128 curve. At `gamma = 2.99` the relative
differences at all 18 points are `+0.15..+0.17%` — a constant amplitude factor
of 1.0016, not a shape mismatch. Fitting scale and amplitude separately:

| gamma | amplitude ratio | RMS residual | max raw diff |
|---:|---:|---:|---:|
| 2.992 (best fit) | 1.00138 | 0.006% | — |
| 2.99 | 1.00162 | 0.006% | 0.171% |
| 3.000 | 1.00041 | 0.010% | 0.056% |

So within ~0.2% raw, and 0.01% after an amplitude factor of at most 0.16%,
`Z3(N, t)` is a single-variable function of `t/N^gamma` with `gamma ≈ 3` —
equivalently `t/N^3`, the volume scaling. The crossing law is a corollary:
any level set, not just 0.5, rescales the same way. Data:
`results/z3_collapse_check.csv` (gamma = 3).

**Third-grid check (completed).** The N=160 run finished all 60 chunks to
`t = 30`, so the saturation region (`Z3 > 0.6`), which the collapse left
untested when it was registered, is now measured. Its interim point at
`t = 15.5` (`Z3 = 0.368671`) stood at -0.03% from the collapse prediction; the
completed test below is the one that counts.

## Completed N=160 test (60 chunks to t = 30)

The pre-registered run is complete. Every band, measured against its
registration:

| quantity | registered | measured | verdict |
|---|---:|---:|---|
| `t_ord(160)` | 22.0, band `[20, 24]` | **22.054** | **HIT** (+0.25%) |
| `Z3(160, 30)` | 0.6314 written / 0.631122 corrected | **0.630932** | -0.0741% written, **-0.0301% corrected** |
| `max_bond(30)` | `< 0.5` | **0.383393** | **HIT** |
| first `Z3 = 0.6` crossing | 27.7 | **27.934** | +0.85% |
| fixed-time exponent at `t = 30` | -1.448 | **-1.452** | 0.28% |
| resolved Hopf charge at `t = 30` | 1 | **1.000000** at `kc = 4..64` | **HIT** |

`t(bond = 0.5)` is not reached inside the window: with `max_bond = 0.383393` at
`t = 30` and the registered 37-44, the window keeps a margin of at least seven
time units. The crossing at 22.054 therefore enjoys 7.95 time units of resolved
coexistence inside the run, against 3.1 at N=128, where the window closed at
`t = 14.35`.

**Amplitude orientation (correction).** The amplitude fitted on the first 39
points is `A = 1.00022` in the form `A * Z3_160(t) = Z3_128(0.512 t)`;
equivalently `Z3_160(t) = 0.999780 * Z3_128(0.512 t)`. The pre-registered
formula wrote the factor on the other side (`Z3_160 = 1.00022 * Z3_128`), a
reciprocal that overpredicts by `A^2 = 1.00044` (0.044%). The internally
consistent prediction is therefore `0.631122`, and the measured `0.630932` is
**-0.0301%**: at the edge of the 0.03% band, not at 2.5x it. The written formula
is retained below as the literal pre-registered test, and the corrected digits
are reported next to it.

**The saturation collapse.** Both forms, tested point by point against
`Z3_128(0.512 t)`:

| law | set | points | mean | RMS | max abs rel |
|---|---|---:|---:|---:|---:|
| written `1.00022 * Z3_128` | chunks 40-60 | 21 | -0.0670% | 0.0672% | 0.0745% |
| written | all testable chunks | 59 | -0.0522% | 0.0542% | 0.0745% |
| written | saturation `Z3 >= 0.6` | 5 | -0.0726% | 0.0726% | 0.0745% |
| corrected `Z3_128 / 1.00022` | chunks 40-60 | 21 | -0.0230% | 0.0237% | 0.0305% |
| corrected | all testable chunks | 59 | -0.0082% | 0.0168% | 0.0328% |
| corrected | saturation `Z3 >= 0.6` | 5 | -0.0286% | 0.0287% | 0.0305% |

The first point is not testable: its scaled time `0.5 x 0.512 = 0.256` lies
below the N=128 series start, so 59 of the 60 chunks enter the comparison. The
shape survives into saturation: under the corrected amplitude the residual
never exceeds 0.033%, and the late points sit only 0.023-0.029% low, so the
amplitude is stable at the 0.02-0.03% level rather than failing by 0.07%. A
free log-space fit (amplitude and gamma, all 59 testable points) returns
`gamma = 2.994`, amplitude `0.998518`, RMS 0.0061% and max 0.0254%: the shape
invariance is stronger than any fixed amplitude, and the small late deficit is a
measurable drift rather than a broken law.

**The charge.** Low-passing `field_60.bin` gives `H = 1.000000` at every cutoff
from `kc = 4` to `kc = 64` (`kc = 2` gives 0.041576), while the full-band column
reads 0.995327; the resolved field carries exactly unit Hopf charge at `t = 30`.
The N=160 core is far better resolved than N=128's at the same time, so here the
full-band number itself stays within 0.5% of 1.

**Consequence for the 256 prediction.** At `gamma = 3`,
`t_ord(256) = 90.3` and the registered `[85, 95]` band are unchanged; the 256
point is still untested. The ordering-time part is not an independent test:
`t_ord(256)` is the volume-time conversion of the measured `tau_ord` (see the
correction above); the meaningful out-of-sample test at 256 is the resolved
window and coexistence, not the crossing time. One caveat now governs how that number may be read:
every production driver holds `L = 10` and varies only `N`, so `t/N^3` is a cell
count at a fixed physical box, not physical volume. At fixed `t` the N=160 value
is 47.7-48.7% below N=128 at `t = 1.5/3/6`, which meets S1's pre-registered >10%
kill for a continuum observable. The collapse is therefore a measured-range
lattice-spacing statement; it does not establish a continuum scaling law, and no
N=256 run is proposed here.

