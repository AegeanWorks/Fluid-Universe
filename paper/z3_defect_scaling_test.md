# The Z3 decay is not a defect gas: it is a global phase arrangement

Status: exploratory internal note in the motif/dynamics series. No claim is
promoted. The decision rule was pre-registered in task fluid-z3-defect-scaling.

## Question

The vessel test falsified the flat-amplitude explanation of the `N^-2.87` Z3
decay. The two remaining explanations were:

- a defect gas: vortex-line density rises with N while the correlation length
  stays fixed -> the continuum is genuinely disordered;
- a finite-box effect: the correlation length grows with N -> a larger box, not
  a finer grid, is the next experiment.

## Method

`examples/phase_defects.rs` relaxes the analytic seed to t = 1.5 with the
production scheme (`mu=20, K=kappa=1, dt=5e-4, L=10`, fixed faces) and measures
three things in the same run:

1. `Z3` (the recorded estimator);
2. the vortex-line density: interior plaquettes whose phase winding is a
   non-zero multiple of `2 pi/3`, divided by the plaquette count;
3. the correlation length of the `3 phi` field from
   `C(r) = <cos 3(phi(x+r) - phi(x))>`, fitted to `exp(-r/xi)` over `C > 0.1`.

## Results

| N | Z3 | defects / plaquettes | density | xi | C(0.5) | C(1.0) |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 0.528225821 | 130 / 680 943 | 1.909e-4 | 5.91 | 0.9478 | 0.8898 |
| 96 | 0.172071489 | 186 / 2 413 071 | 7.708e-5 | 6.59 | 0.9657 | 0.9130 |

The `Z3` values reproduce the recorded anchors exactly, so the relax path is the
production one.

## Outcome against the pre-registered rule

- **Not a defect gas.** The density *falls* by 2.5x (1.909e-4 -> 7.708e-5) while
  `Z3` falls by 3.1x. Fewer vortices per volume coexist with less order, so
  vortices do not carry the decay.
- **Not local decorrelation.** `C(0.5)` and `C(1.0)` both *rise* with N
  (0.948 -> 0.966, 0.890 -> 0.913), so the field is locally *more* coherent at
  N = 96.
- The `xi` fit is box-saturated (`xi ~ 6` with `L = 10` and fits only to
  `r <= 2.5`), so it is a lower bound, not a measurement of a growing
  correlation length.

## What is left: a global phase arrangement

The only way to lose the global average while gaining local coherence and
losing vortices is a **large-scale twist**: the phase advances slowly across the
box, so `3 phi` is locally smooth (high `C(r)`) but its vector sum cancels
(`Z3` small). For a uniform gradient of total angle `Theta`, `Z3` is a
Dirichlet-kernel average, `|sinc(Theta/2)|`. Inverting the two values gives

    N = 64: Z3 = 0.528 -> Theta ~ 3.76 rad
    N = 96: Z3 = 0.172 -> Theta ~ 5.74 rad

i.e. the inferred twist grows with N. That is a *testable* statement: the
power in the lowest Fourier mode of `e^{i 3 phi}` should carry it, and the
k = 1 amplitude should grow with N.

Note also why the correlation metric missed this: `cos 3(Delta phi)` is
invariant under `phi -> phi + 2 pi/3`, so `C(r)` is blind to Z3 domain walls by
construction. It was the wrong observable for this question.


## Twist test (falsified)

The twist hypothesis was tested directly by extending the same program with a
mean wrapped gradient of `3 phi` (total twist `Theta = grad * L`, immune to
`2 pi/3` jumps) and the first four Fourier amplitudes of `rho^2 e^{i 3 phi}`:

| N | Theta_x | A0 | A1 | A2 | A3 | A1/A0 |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 1.3151 | 0.5282 | 0.3165 | 0.0349 | 0.0224 | 0.599 |
| 96 | 1.2795 | 0.1721 | 0.1000 | 0.0075 | 0.0074 | 0.581 |

- **The uniform ramp is excluded.** `Theta` is constant to 3% (1.315 -> 1.280)
  instead of growing as the `|sinc|` inversion required (3.76 -> 5.74).
- **No spatial mode carries the loss.** `A1` falls by the same factor as `A0`
  (0.316 vs 0.326) and `A1/A0` is constant, so the loss is not a lowest-mode
  (box) effect. `A2` and `A3` actually fall faster (0.21, 0.33), so the spectrum
  does not even keep its shape.

## What the decay is, after three failed explanations

It is not the flat amplitude (vessel test), not a vortex gas, not local
decorrelation, and not a global twist. The remaining description is a **uniform
reduction of the phase contrast at every spatial mode**, i.e. the weighted
distribution of `3 phi` broadens with N without any single mode or defect
population being responsible.

The sharp next question is therefore about the *weight*: `Z3` is weighted by
`rho^2`. If the unweighted mean is much larger than the weighted one, the loss
is a correlation between `rho^2` and `cos 3 phi` (high-amplitude regions
carrying different phases); if the two agree, the phase distribution itself is
broadening uniformly. That is one cheap extension (`Z3` with and without the
`rho^2` weight, plus the `rho^2`-`cos 3 phi` correlation) on the same runs.
## Consequence

The twist hypothesis was tested and **falsified** (section above): `Theta` is
constant and no mode is singled out. The `N^-2.87` law is therefore not a
lowest-mode or box effect in the sense proposed; the remaining description is a
uniform broadening of the phase distribution, and the next question is whether
that lives in the `rho^2` weighting or in the phase field itself.

## Caveats

- Two grids; the twist inference is a uniform-gradient model, not a measured
  gradient.
- Plaquette winding on a coarse grid can miss or smear defects; the raw counts
  are printed for that reason.
- `xi` is box-saturated and should not be quoted as a correlation length.
- Exploratory: no claim, no audit record.

## Reproduction

    cargo run --example phase_defects -- 64 3000
    cargo run --example phase_defects -- 96 3000