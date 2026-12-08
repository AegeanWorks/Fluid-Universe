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

## Consequence

If the twist hypothesis holds, the `N^-2.87` law is a property of how the
*lowest mode* is populated on these boxes, not of a thermodynamic defect gas -
and the decisive next run is the low-k spectrum of `e^{i3phi}` (cheap, no new
dynamics) plus one larger box at fixed N to separate `N` from `L`.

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