# Geometry generating fields and matter (D21, D22)

The claim *numbers are coordinates on a deeper space that generates fields and
particle properties* has two exact statements, and this file records both as
calibrations rather than as endorsements. The programme's rule applies: a number
that can be tuned is not evidence, so each item is built around something exact.

## D21 - the Kaluza-Klein tower

A compact extra coordinate `y ~ y + 2 pi R` admits only integer cycles. A
massless field in `D+1` dimensions therefore reduces to a tower

    m_n = n / R,     n = 0, 1, 2, ...

and the off-diagonal metric `g_{mu y}` behaves as a gauge field whose conjugate
charge is that same integer `n`. Both statements are exact, so the test is
whether the reduction reproduces them, not whether they are attractive.

**Result.** `src/kk.rs` implements the tower, its lattice version, and the
winding that labels the charge. The lattice mass `2/dy |sin(pi n/ny)|` converges
to `n/R` at **second order**: error ratios `3.994`, `3.999`, `4.000` for
`ny = 16 -> 128`. The full two-dimensional reduction matches
`sqrt(k^2 + (n/R)^2)` to `2e-5` for four mode pairs, so the tower follows from
the geometry and not from the discretisation.

**What is not established.** The tower is an exact consequence of an assumed
compact dimension; it is not a prediction of one. The observable consequence is
a *bound*: no tower is seen below about a TeV, so `R < 1e-18 m`. That bound is an
input from existing data, stated here as such, and this module cannot measure it.

## D22 - charge quantisation as a topological integer

A gauge field is a connection on a line bundle and its flux is a Chern number,
so the flux is an integer and cannot be tuned. The calibration is the
Qi-Wu-Zhang two-band model on a Brillouin-zone torus,

    H(k) = d(k) . sigma,   d = (sin kx, sin ky, m + cos kx + cos ky),

whose lower band has `|C| = 1` for `0 < |m| < 2` and `C = 0` for `|m| > 2`.

**Method, and one measured failure.** The first implementation used the
Fukui-Hatsugai-Suzuki plaquette phases on a polar eigenstate gauge and returned
`2` for *every* gapped phase. The per-plaquette phases came out `O(1)`
(`0.34`, `1.05`) instead of `O(1/n^2)`, which is the signature of a gauge
discontinuity rather than converged curvature, and the integer was stable in `n`
- which is exactly how a gauge artefact masquerades as a result. The replacement
uses **no eigenstates**: the Berry curvature of a two-level system is half the
solid angle swept by `dhat(k)`, so `C` is minus the degree of the map
`T^2 -> S^2`, summed as spherical-polygon areas.

**Result.** `C = +1` for `0 < m < 2`, `-1` for `-2 < m < 0`, `0` for
`|m| > 2`, identical at `n = 16, 32, 64, 96`, and the degree converges to
`+-1.000000` already at `n = 8`. The `-1/2` Berry factor is **measured**, not
assumed: on three loops (including `m = -1`) the ratio of Berry phase to solid
angle is `-0.5000`. So the sign of `C` is derived from `C = -degree` plus that
measurement. References quoting the opposite sign use the opposite Berry-phase
convention, which is why the test asserts the derived value rather than a
literature number.

**Control that caught an ill-posed test.** The first test asked for a monopole
at `m = 0`. But `m = 0` is the gapless point (the gap closes at `(0, pi)`),
where the Chern number is undefined - the model now reports
`min_gap(0, 64) = 1.2e-16`. A test at a critical point would have been a
false confirmation either way.

## What this pair does and does not show

Shown: an extra dimension's geometry *does* produce a mass tower with integer
spacing `1/R`, and a bundle's topology *does* force the flux to an integer. Both
are exact and both are reproduced to machine accuracy.

Not shown: that any of this describes the observed electromagnetic field. The
tower is untested at accessible energies and the model is a lattice
parametrisation of two bands, not a derivation of the Standard Model's matter
content. The historically honest scorecard is that Kaluza-Klein is excluded at
accessible scales and the simplest noncommutative-geometry model is falsified by
the Higgs mass; these two items show that the *mechanism* is real, which is a
different and much weaker statement than the *programme* being true.