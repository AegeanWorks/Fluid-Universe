# The firmament (*raqia*) test: phase membrane yes, amplitude membrane no

Status: exploratory internal note, part of the motif-test series
(`paper/tzimtzum_seed_test.md`). No claim is promoted.

## The textual hook

Genesis 1:6-8 separates the waters above from the waters below with a *raqia*.
The word is built on *raqa'*, "to beat out, spread by hammering" - a sheet of
metal beaten thin and work-hardened, i.e. a **membrane under tension**. Job
38:8-11 gives the same picture from the other side: the sea is a fluid with
doors and bars. Both texts describe a **stable interface**, not a metaphor for
"sky".

## The model statement

In the FN+Z3 energy

    E = (k/2)|grad n|^2 + (kappa/2) F^2 + mu rho^2 (1 - cos 3 phi),

with `rho^2 = a^2 + b^2`, the potential vanishes for **every** `rho` when
`phi = 0 (mod 2 pi/3)`. `rho` is a flat direction. An interface in `rho`
therefore has no potential penalty and must equalise; an interface in `phi` is
held by the potential and should be a stable wall (the recorded claim-6a
tension `T = (8/3) sqrt(mu)`).

Prediction: the *phase* step keeps its contrast and settles to a wall width;
the *amplitude* step loses its contrast and disappears.

## Method

`examples/raqia_interface.rs`: a 48^3 box (`L = 10`, `mu = 20`, `K = kappa = 1`,
`dt = 5e-4`, fixed vacuum faces) with a profile in `x` only, uniform in `y, z`,
so the 3-D force reduces to a 1-D problem. Two variants:

- `amplitude`: `rho` from 0.9 to 0.3 across the mid-plane, `phi = 0`;
- `phase`: `rho = 0.8`, `phi` from 0 to `2 pi/3`.

`|n| = 1` by construction; the 10-90% interface width is measured at the
mid-slice every 200 steps. The width is normalised to the *current* level
contrast, so the **contrast decay** is the primary diagnostic, not the width.

## Results (N = 48, 2000 steps, t = 0 to 1)

| variant | quantity | t=0 | t=0.5 | t=1.0 |
|---|---|---:|---:|---:|
| amplitude | low level | 0.300018 | 0.317654 | 0.334420 |
| amplitude | high level | 0.899992 | 0.891754 | 0.883589 |
| amplitude | contrast | 0.599974 | 0.574100 | 0.549169 |
| amplitude | width 10-90 | 0.613784 | 0.593084 | 0.573565 |
| phase | low level | 0.000023 | 0.015483 | 0.022465 |
| phase | high level | 2.094373 | 2.078912 | 2.071930 |
| phase | contrast | 2.094350 | 2.063429 | 2.049465 |
| phase | width 10-90 | 0.613570 | 0.393202 | 0.358044 |

## Verdict

- **Amplitude interface: no membrane.** The contrast falls by 8.5% in `t = 1`
  (0.600 -> 0.549) and keeps falling; the two "waters" equalise because `rho`
  has no potential well. The width *shrinks* only because the levels converge,
  which is the signature of a decaying step, not of a wall.
- **Phase interface: a real membrane.** The contrast is preserved (2.094 ->
  2.049, and the 2% loss is a near-uniform rotation of both vacua: the low
  level drifts up by exactly what the high level drifts down), and the width
  contracts from 0.61 to 0.36 toward the equilibrium wall profile.

So the *raqia* reading is specific and it succeeds only one way: in this energy
the firmament can separate two **phases** of one order parameter, not two
**densities**. A literal density membrane would require a `rho`-potential (a
mass or amplitude term), which would also change the vacuum structure and the
Z3 sector - a concrete, testable model-building move rather than an
interpretation.

## Caveats

- One grid, one seed profile, `t = 1`; no continuum extrapolation.
- The width is contrast-normalised by construction; the contrast columns carry
  the argument.
- The phase wall's slow drift is consistent with a global rotation and was not
  separated from relaxation.

## Reproduction

    cargo run --example raqia_interface -- 48 2000 amplitude
    cargo run --example raqia_interface -- 48 2000 phase