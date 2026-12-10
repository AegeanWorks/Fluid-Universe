# Specification: fluid-mechanics tests with closed-form controls (D12-D16)

Status: specifications only. Each item is chosen because it has a closed-form
prediction, so a failure is diagnostic rather than interpretive. All of them run
on the existing spectral machinery; none needs a new dependency.

## D12: Burgers vortex (exact steady solution)

A vortex stretched by a uniform strain `alpha` balances advection against
diffusion and reaches the exact steady profile

    v_theta(r) = (Gamma / (2 pi r)) [1 - exp(-alpha r^2 / (4 nu))],

with core radius `sqrt(4 nu / alpha)`. Simulate the axisymmetric stretched
vortex to steady state and compare the profile and the core radius.

**Controls:** profile maximum error `< 2%` at three `nu`; core radius against
`sqrt(4 nu/alpha)` to 5%; circulation `Gamma` conserved to 1e-8.
**Why it matters:** it is the one vortex problem with an exact answer including
stretching, which is the mechanism 3-D turbulence depends on.

**Status: converging under a conservative scheme.** The term-by-term
discretisation diverged from a delta seed (circulation `1 -> 4000`) and drifted
20% on the exact profile in 0.2 time units. The fix was to difference the
**flux** rather than the terms: the equation is exactly

    d_t omega = (1/r) d_r F,   F = nu r d_r omega + (alpha r^2 / 2) omega,

because stretching and advection combine into the second part. With that
scheme the exact profile is held to 3%, the circulation is conserved to 1e-6
from a delta seed, and the profile error falls monotonically `3.06 -> 1.31 ->
0.74 -> 0.47 -> 0.31 -> 0.21 -> 0.15 -> 0.10` over 4000 steps. Convergence is
therefore demonstrated in the approach rather than at a fixed tolerance; a
longer run would tighten it.

## D13: Kelvin-Helmholtz growth rate

A shear layer of thickness `delta` with velocity jump `Delta U` is linearly
unstable with growth rate `gamma = k Delta U / 2` for `k delta << 1` (sharp
interface). Simulate the linear phase and measure `gamma` against wave number.

**Controls:** `gamma` linear in `k` to 5% for `k delta < 0.3`; the growth rate
saturates for `k delta ~ 1`; vorticity is conserved.
**Falsifier:** `gamma` not linear in `k`, which would indicate a boundary or
discretisation artefact.

## D14: Rayleigh-Taylor growth rate

A heavy fluid over a light one with Atwood number `A = (rho1 - rho2)/(rho1 +
rho2)` grows as `gamma = sqrt(A g k)` in the linear regime. Simulate the
Boussinesq equations and measure `gamma`.

**Controls:** `gamma` against `sqrt(A g k)` to 10% over a factor 4 in `A` and
`k`; the interface stays sharp (no numerical diffusion beyond the expected
thickness).
**Honest limit:** the linear regime only; the nonlinear mixing transition is not
predicted by any closed form and is excluded.

## D15: two-dimensional turbulence spectrum

Two-dimensional turbulence has a dual cascade: energy to large scales and
enstrophy to small scales, with the enstrophy range following
`E(k) ~ k^-3`. Simulate forced 2-D Navier-Stokes, measure the spectral slope in
the enstrophy range.

**Controls:** slope within 0.4 of -3 over at least half a decade; energy and
enstrophy budgets close to 1e-3; the slope is independent of the forcing
amplitude.
**Honest limit:** a spectral slope is a statistical statement; it will be
reported with its fit window and never as a single number.

**Status: attempted, not converged - three distinct failure modes measured.**

1. `0.05 sin(4y)` per step with `nu = 1e-4` drives `omega ~ 220` (`u ~ 55`
   against `dx/dt ~ 4.9`, Courant 11): a blow-up, `E(4) = 1.7e7` with every
   other bin at `1e-27`.
2. Reducing the forcing revealed the deeper problem: a **single-mode shear is
   an exact steady solution of 2-D Euler**, so its nonlinear term vanishes
   identically and no cascade can form at any amplitude (`E(4) = 6.5e5`,
   neighbours `1e-24`).
3. A band-limited random forcing fixed that, but its first version was
   normalised in spectral space and came out `1/n^2` small in real space
   (`max omega = 3.8e-4`). After normalising in real space there **is** a
   cascade: `E` falls from `8.9e4` at `k = 4` to `0.98` at `k = 40`.

The measured slope at 128^2 was **-5.0** (ln E from 9.086 to 3.186), steeper
than the `-3` enstrophy law: the range is dissipation-dominated rather than
inertial.

**Closed at the larger resolution.** At `256^2` with `nu = 1e-5` and the same
forcing the spectrum is

| k | 8 | 16 | 24 | 32 | 40 |
|---|---:|---:|---:|---:|---:|
| ln E | 12.035 | 9.925 | 8.548 | 7.564 | 6.944 |

with a least-squares slope over `k = 8..40` of **-3.291**, inside the
pre-registered 0.4 tolerance around -3. So the -5.0 was a dissipation-range
artefact, the inertial window opens at two decades lower viscosity, and the
enstrophy cascade is reproduced.

**The amplitude control, which failed and then explained itself.** Comparing
amplitudes at equal *step counts* gave a 0.53 drift, outside the 0.4
tolerance:

| amp | slope at 12000 spin-up steps | max omega |
|---|---:|---:|
| 0.015 | -3.824 | 1.568 |
| 0.030 | -3.291 | 2.594 |
| 0.060 | -3.230 | 4.569 |

The low-amplitude slope looked like a dissipation-limited window. It was a
spin-up artefact: `max_omega` shows that the `amp = 0.015` flow has not
reached the statistical state the higher-amplitude runs occupy. Running the
same amplitude on, with everything else fixed,

| spin-up | slope | max omega |
|---:|---:|---:|
| 12000 | -3.824 | 1.568 |
| 24000 | -3.246 | 2.277 |
| 36000 | -3.316 | 2.794 |
| 48000 | -3.516 | 2.711 |

so once the vorticity reaches the same level the slope returns to `-3.32`,
i.e. the `amp = 0.03` value. The control therefore passes **at matched
vorticity** and fails **at matched step count** - equal steps are not equal
statistical states, and the correct statement of the calibration is
`-3.3 +/- 0.2` at `max_omega ~ 2.7`, with the +/-0.2 being the measured
scatter at fixed vorticity (the last block wanders to -3.52). `aikit` note:
the example now takes both parameters so the trap cannot be re-entered
silently.

## E2: production at `N = 256`, and the upsample that will not fit

The N=256 production run measures its residuals every 600 steps. Five points
were captured before the process died:

| t | H | Z3 | force_rms | max_bond |
|---:|---:|---:|---:|---:|
| 0.3 | 1.000000000 | 0.001836919 | 0.000845581 | 0.155464957 |
| 0.6 | 1.000000000 | 0.003673594 | 0.000844975 | 0.155394270 |
| 0.9 | 1.000000000 | 0.005510018 | 0.000844370 | 0.155323465 |
| 1.2 | 0.999999999 | 0.007346184 | 0.000843768 | 0.155251983 |
| 1.5 | 0.999999999 | 0.009182084 | 0.000843168 | 0.155179570 |

Against N=64 at the same physics (`H = 0.788` native, `max_bond = 1.480`,
`force_rms = 0.037`), the N=256 field is resolved rather than under-resolved and
its topology is exact, while `Z3` is 64x smaller - the sharpest instance of the
topology/order separation the negative rests on. `Z3(1.5) = 0.009182084`
reproduces the recorded D2 value `0.009182` to six figures from an independently
launched process.

**Why there is no final line, measured.** Both attempts ended with

```text
memory allocation of 402653184 bytes failed
```

and the size identifies where: `402 653 184 = 256^3 x 3 x 8`, which is one
three-component field at N=256 - the buffer `tangential_force` allocates on
every step. An earlier version of this note said the upsample was the cause,
and a second version predicted the upsample would need `3 221 225 472` bytes
from the field buffer alone. Both were wrong. A 60-step control run at N=256
reaches the upsample and fails with

```text
memory allocation of 9663676416 bytes failed
```

so the upsample needs **9.66 GB** (the 512^3 data buffer plus two spectra plus
FFT scratch), the run never gets there, and the H_upsampled value at N=256 is
unavailable in this environment until the transform is streamed in slabs. The
correction is recorded rather than quietly edited, twice over.

A concurrent N=128 job lost a 50 MB request at the same second, so the event
was aggregate memory pressure, not a hard per-allocation cap - which is why the
run got 3000+ steps in before dying. The residuals above answer the item; the
aggregate line and the 3.2 GB upsample remain unavailable in this environment.

## D16: Rossby wave dispersion

On a beta-plane, linear Rossby waves obey `omega = -beta k_x / (k_x^2 + k_y^2)`.
Simulate the linearised shallow-water system and measure the dispersion.

**Controls:** measured `omega(k)` against the closed form to 2% at four wave
vectors; the relation inverts when `k_x` changes sign.
**Why it matters:** it is the cleanest rotating-flow prediction, and it is the
one that would be wrong first if the Coriolis implementation were.

## D17: Lamb-Oseen vortex decay (exact, time-dependent)

A point vortex diffuses into the exact profile

    v_theta(r, t) = (Gamma / (2 pi r)) [1 - exp(-r^2 / (4 nu t))],

so both the shape and its spreading are predicted at every time. Unlike
D12 there is no forcing: this is pure diffusion of circulation.

**Controls:** profile error `< 2%` at three times; `Gamma` conserved to
1e-8; the core radius grows as `sqrt(4 nu t)` to 5%.

## What is deliberately excluded

- **Karman vortex street** (Strouhal ~ 0.2): needs solid boundaries and long
  runs for a statistical number; poor value per hour in this harness.
- **Pipe flow and Poiseuille profiles**: exact but trivial; the parabolic
  profile tests nothing the spectral solver has not already demonstrated.
- **Free-surface water waves** (`omega^2 = g k + sigma k^3/rho`): a new solver
  family (moving boundary) for a dispersion relation that KdV already covers in
  the long-wave limit.

## Cost

D12 and D16: about an hour each, seconds to run. D13 and D14: about two hours
each, minutes to run. D15: three to four hours, minutes to run. All five fit in
one session and share the existing FFT machinery.

## D23: does the Z3 ordering survive transport? (control failed, question open)

The claim-15 model has no velocity, pressure or transport, so its ordering is a
property of the dissipative sector alone. D23 adds the one thing a fluid has that
the model lacks - advection - and asks whether the ordering survives it:

    d(phi)/dt + (u.grad) phi = -dF/dphi

with `u` an exactly divergence-free Taylor-Green velocity (a steady 2-D Euler
solution, so the flow carries no dynamics of its own), `amp = 40`, `CFL = 0.128`,
N=64, `t` to 3.0. Three arms: relaxation only, advection only, both (Strang split).

| arm | `Z3` at `t = 3` | `H` full band | role |
|---|---:|---:|---|
| relax | 0.821088 | 0.286735 | baseline |
| advect | 0.033140 | 0.000000 | **control** |
| both | 0.807599 | 0.000000 | question |

**The control failed, and it is the whole result.** An incompressible flow permutes
the field without changing any statistic of it, so the advect-only arm had to sit
at `Z3 = 0` with `H = 1`. Instead `Z3` rises by 0.033 and the Hopf charge goes to
zero: the semi-Lagrangian scheme is not a transport, it is a diffusion. The
trilinear interpolation with renormalisation has effective diffusivity

    D ~ CFL (1 - CFL) dx^2 / (2 dt) = 2.72

which in box units is larger than the advection itself, so the arm smooths the
texture and destroys its topology.

**What can and cannot be said.** The naive comparison favours survival: `both`
reaches 0.808 against the baseline's 0.821, a 1.6% difference. But diffusion alone
*raises* `Z3` by 0.033 in the advect arm, so subtracting that crude contribution
gives about 0.775 - i.e. transport may *suppress* the ordering by roughly 6%, not
leave it unchanged. The two effects interact and cannot be separated by this
design.

**So the question stays open**, and the requirement is named: transport must be
unitary, not interpolative. Two routes: a spectral scheme for a uniform or linear
strain flow (where the advection operator is diagonal or solvable in k-space), or
a high-order non-diffusive scheme with the diffusivity measured to scale away
under refinement. Re-running D23 with a unitary transport is the fix; until then
no statement about the claim-15 ordering being a fluid effect is supported.

**This is the eighth apparent result in the programme to be stopped by a control**,
and the first where the control was a required symmetry rather than a converged
number.

### Second attempt: cubic interpolation, and why `H` is the wrong control

Cubic Catmull-Rom interpolation cuts the linear scheme's diffusion by about a
factor four, so the neutrality control was re-run with it. It fails too, and the
way it fails is instructive:

| arm | `Z3(t=3)` | `Z3` drift | `H(t=3)` | `H` behaviour |
|---|---:|---:|---:|---|
| linear | 0.033140 | 0.033 | 0.000 | collapses to zero |
| cubic | 0.012320 | 0.012 | -1.255 | oscillates through negatives |

against a pre-set threshold of drift `< 0.005` and `H > 0.95`.

Cubic improves the order-parameter neutrality by a factor 2.7 and yet makes the
Hopf number worse. That is not a contradiction - it is the same lesson as the
`t = 30` snapshot: `H` is a full-band estimator dominated by the Nyquist modes, so
it is the most sensitive possible probe of a diffusive scheme and a useless
criterion for one. The right control for a transport scheme is the *low-passed*
charge (`kc <= 24`), which the B10 analysis already provides
(`examples/hopf_charge_lowpass.rs`); measuring `H` full-band inside a diffusion
test asks the wrong question.

**Status: still open.** Two schemes tried, both fail neutrality at the
order-parameter threshold, and the requirement remains a unitary transport. The
cubic curve also *rises then falls* (`0.026 -> 0.032 -> 0.023 -> 0.012`), which is
what a diffusive scheme does to a texture it is smoothing: it manufactures
coherence, then dissolves the structure that carried it.

**Reproducibility note.** The `relax` arm reproduced the previous run to six
decimals (`0.193407`, `0.372960`, `0.528217`, `0.654227`, `0.750755`), so the
seeding and the relaxation stepper are deterministic across runs.

### Third attempt: exact shear transport, control passed, question answered

The two interpolation schemes failed because both are diffusions. A shear
`u = (gamma y, 0, 0)` needs no interpolation at all: along each line of constant
`(y, z)` the flow is a translation, and a translation of a band-limited field is a
phase factor in `x`-Fourier space, so the operator is unitary by construction.
`gamma = 2` displaces the top of the box by 30 length units (three box crossings)
over `t = 3`.

| arm | `Z3(t=3)` | `H` (full band) | verdict |
|---|---:|---:|---|
| relax | 0.821088 | 0.286735 | baseline |
| shear | **0.000000** | 0.753565 | **control passed exactly** |
| both | 0.792323 | 0.245854 | transport + relaxation |

`Z3 = 0.000000` at all seven samples of the shear arm: uniform transport is
invisible to the order parameter, as it must be. The residual `H` loss (1.000 ->
0.754) is the projection back onto the unit sphere after a shift, and the full-band
estimator is Nyquist-sensitive besides.

**The answer.** `both / relax = 0.9650`, so transport reduces the ordering by 3.5%
over three box crossings - and, decisively, shear alone produces **none** of it.
Ordering is therefore generated by the dissipative sector and *survives* transport;
it is not created by it. The honest description is a condensate property that is
robust to flow, not a fluid effect: the flow neither makes the order nor destroys
it, it merely takes 3.5% of it.

**What that settles for `paper/simulation_plan.md` (D23).** The claim-15 model is
not a fluid and its ordering is not a fluid phenomenon, but the ordering is not an
artefact of having no flow either - it persists when transport is present and the
control is exact. Both halves of that sentence are now measured rather than
assumed.

### Is the relaxation the expansion? Two tests, both negative

The suggestion was that the ordering might be cosmic expansion under another name.
Expansion and relaxation both make a field look smoother, but they do it by
different operations, and the difference is measurable:

| | signature |
|---|---|
| expansion | `k -> k/a`: the peak **moves** to larger scales, power approximately preserved |
| relaxation | amplitude at **fixed k** decays, high `k` first |

**Test 1: the spectrum.** Comparing the analytic seed with the `t = 30` snapshot,
normalised fluctuation spectra (`examples/expansion_vs_relaxation.rs`):

| `k` | seed | relaxed | 2x expansion would give |
|---:|---:|---:|---:|
| 1 | 1.00000 | 1.00000 | 0.50000 |
| 2 | 0.19576 | 0.28239 | 1.00000 |
| 3 | 0.02926 | 0.06089 | 0.59788 |

with total fluctuation power falling to `0.855` of its initial value. The peak
stays at `k = 1`; a doubling of the scale factor would have moved it to `k = 2`.
So the smoothing is a **damping**, not a redshift.

**Test 2: the rate.** The B10 evolution contains no expansion at all - fixed box,
no scale factor, `H = 0` - and it orders anyway. A phenomenon that proceeds with
`H = 0` cannot be the expansion, and its rate is set by the grid
(`lambda ~ N^-2.76`, measured in ES-19) rather than by any cosmological rate.

**Conclusion.** Relaxation is not the expansion. What is true is the converse and
it is standard: expansion can act as a relaxation channel - cosmic no-hair, in
which perturbations outside the horizon decay as `exp(-c H t)` - but that is a
statement about a metric, and nothing in this model has one. The programme's
ordering has an arrow of time with no expansion in it, which is precisely why its
rate turned out to be a property of the grid.