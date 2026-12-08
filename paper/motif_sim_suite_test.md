# The approved motif simulations: boundaries, quench, vacua ladder

Status: exploratory internal note. No claim is promoted. The two-phase *dukhan*
condensation was excluded by user direction (cost). Reads were recorded in the
task ledger before the runs.

## (a) Boundary test: is the Z3 law a wall artefact?

Every recorded run uses fixed vacuum faces: the relax loop skips the outer
layer, pinning the phase at the walls. `force_field` already wraps its
neighbours, so a periodic run is the same force with no skipped layer. The
analytic seed is exactly `(0,0,1)` on the faces, so the periodic seam is smooth
and the Hopf degree stays well defined.

| N | fixed | periodic | difference |
|---:|---:|---:|---:|
| 64 | 0.528225821 | 0.528235660 | 9.8e-6 |
| 96 | 0.172071489 | 0.172072089 | 6.0e-7 |

**Verdict: the boundary is innocent.** The difference is at the 1e-5 level at
N = 64 and 1e-6 at N = 96, so the `N^-2.87` decay is intrinsic to the phase
dynamics, not an effect of the box walls. With this, the decay has now survived
every testable alternative: not the estimator (scale-split control), not the
flat amplitude (vessel test), not a vortex gas (defect scaling), not local
decorrelation (correlation length), not a global twist (Theta and low-k modes),
and not the boundary.

## (b) The kun quench: instantaneous versus ramped command

Model: bias `V_b = -b rho^2 cos(3 phi - psi)` with `b = 40`, `psi` switched from
0 to `2 pi/3`. The Z3 order parameter is invariant under that rotation, so the
observable is the defect density. Initial state: `rho = 0.8` with deterministic
hash-noise phase, settled 400 steps under `psi = 0`, then ramped over `tau`
steps and held 400.

**Design 1 (bias on during the settle).** All three rates returned identical
results with zero defects: order 0.907187 settled, 0.956494 final. A uniform
bias applied *before* the quench pre-aligns the field, and the subsequent switch
of `psi` is a Goldstone rotation of the order parameter - the field follows it
everywhere, so no region is forced to choose differently and no defect can form.
This is a genuine null and it is why the experiment was rebuilt.

**Design 2 (bias off during the settle, then ramped on: a symmetry-breaking
quench).**

| tau | order_settled | defects_settled | order_final | defects_final |
|---:|---:|---:|---:|---:|
| 0 | 0.637639 | 0 | 0.907187 | 0 |
| 200 | 0.637639 | 0 | 0.907187 | 0 |
| 800 | 0.637639 | 0 | 0.907187 | 0 |

The phase field, starting from deterministic white noise with `rho = 0.8`, settles
to order 0.638 with **zero** `2 pi/3`-winding plaquettes: it smooths into
domains without ever winding, so there are no vortices. Turning the bias on then
aligns the domains (0.638 -> 0.907) with still zero defects, at every rate.

**Verdict: no quench defect production.** There is no Kibble-Zurek power law to
measure because the model never produces the defects the quench would have to
freeze in. The `kun` motif, read as an instantaneous uniform command, maps onto
a uniform alignment in this dynamics - not onto structure formation. A quench
that *destroys* pre-existing defects would need the analytic Hopfion texture
(which does carry ~130 windings at N = 64) as the starting state; that is a
different experiment and is not claimed here.

## (c) The vacua ladder: n = 3, 4, 7

`cos 3 phi` replaced by `cos n phi`, exact analytic force
`F_base - F_pot(3) + F_pot(n)`, everything else unchanged; order parameter
`|sum rho^2 e^{i n phi}| / sum rho^2`.

| n | N=64 | N=96 | ratio | verdict |
|---:|---:|---:|---:|---|
| 3 | 0.528225821 | 0.172071489 | 0.326 | decays |
| 4 | 0.828793578 | 0.835341464 | 1.008 | stable |
| 7 | 0.950581268 | 0.952150032 | 1.002 | stable |

The `n = 3` control reproduces the recorded anchor to nine digits, so the
potential substitution `F_base - F_pot(3) + F_pot(n)` is exact. Only `n = 3`
decays; `n = 4` and `n = 7` are resolution-independent.

### The 3-6-9 hypothesis

`cos 6 phi = 2 cos^2 3 phi - 1`, so Z6 contains the Z3 vacua plus their
midpoints, and `n = 9` is three Z3 cycles. If the instability belongs to the
multiples of three, `n = 6` and `n = 9` should decay like `n = 3`; if only `n = 3`
is special, they should be stable like `n = 4, 7`. The read was fixed before the
runs: ratio `~0.33` = multiples of three are the unstable set; ratio `~1` =
only three.

| n | N=64 | N=96 | ratio | verdict |
|---:|---:|---:|---:|---|
| 6 | 0.874044997 | 0.874717818 | 1.001 | stable |
| 9 | 0.964561473 | 0.965221053 | 1.001 | stable |

**Falsified.** Six and nine are resolution-stable, within 0.1% of ratio 1, exactly
like four and seven. The multiples of three do not inherit the instability: the
special set is `{3}` alone, and it is the *unstable* one. The order rises
monotonically with `n` (0.528, 0.829, 0.874, 0.951, 0.965 at N=64) and only the
smallest `n >= 3` decays with resolution.

This is the first result in the motif series that isolates the threefold sector
as dynamically special - but in the opposite direction to the numerology: being
three makes the order *fragile*, not favoured. The mechanism is not identified;
the defect count for `n != 3` and the role of the Hopfion phase texture are open.

## Caveats

- One IC, one bias, one noise seed; the quench and ladder are model choices.
- The periodic comparison uses the recorded fixed-face values from the same
  code path (the relax loop is identical apart from the boundary skip).
- Exploratory: no claim, no audit record.

## Reproduction

    cargo run --example boundary_test -- 64 3000 periodic
    cargo run --example boundary_test -- 96 3000 periodic
    cargo run --example kun_quench -- 64 0
    cargo run --example kun_quench -- 64 200
    cargo run --example kun_quench -- 64 800
    cargo run --example vacua_ladder -- 64 3000 4
    cargo run --example vacua_ladder -- 96 3000 4
    cargo run --example vacua_ladder -- 64 3000 7
    cargo run --example vacua_ladder -- 96 3000 7