# Closure note: the Z3 resolution decay, the nine controls and one out-of-sample test

Status: consolidation of the claim-15 resolution study. This is a negative
result, stated precisely so that it can be reopened by a specific mechanism
rather than by another narrative.

## The observation

With the analytic Hopfion seed, the Z3 order parameter at fixed physical time
`t = 1.5` (mu = 20, K = kappa = 1, dt = 5e-4, L = 10, fixed vacuum faces)
follows

    Z3(N) ~ N^-2.93,   Z3(64) = 0.528226, Z3(96) = 0.172071, Z3(128) = 0.073235,
    Z3(144) = 0.051498, Z3(160) = 0.037567, Z3(192) = 0.021755, Z3(256) = 0.009182

The seven-point fit is `p = -2.9317` (R^2 = 0.99967); the four-point fit over
N = 64..144 was `p = -2.8708`, and the pairwise exponents steepen
(-2.766, -2.969, -2.990, -2.995). The seven-point extrapolation is
`Z3(512) = 0.0012`.

**Three out-of-sample points now.** `Z3(192) = 0.021755` was predicted at
0.022868 (-4.9%), `Z3(160) = 0.037567` at 0.037789 (-0.6%) and
`Z3(256) = 0.009182` at 0.009618 (-4.5%), all registered before the runs. The
law holds three octaves beyond the window it was fitted on, and the
extrapolation to N = 512 has moved by less than 10% across the three
additions. At N = 256 the Hopf charge is 0.999999999, so the topology is
intact where the order parameter has fallen to 0.9%.
The Hopf estimator moves the other way (0.937, 0.99994, 0.999998), so topology
and order separate.

## The out-of-sample test at N = 192

Every control above explains the decay after the fact; none tested it outside
the fitted window. The prediction was therefore registered in the task ledger
*before* the run, from the four-point law, with an acceptance band of 25%:

| quantity | value |
|---|---:|
| pre-registered prediction Z3(192) | 0.022868 |
| acceptance band | 0.017 - 0.029 |
| measured Z3(192), N=192, L=10, dx=0.052 | **0.021755** |
| deviation | -4.87% |

The law holds out of sample. This is the one test in the series that could
have broken the negative purely numerically, and it did not: the fifth point
sits 4.9% under the prediction with the same steepening trend (-2.995 on the
last pair). The exponent moves only from -2.8708 to -2.9063 when the point is
added, and the extrapolations to N = 256/512 move to 0.0096/0.0013, i.e. by
less than 10% of their own value.

## The box-size scan at matched resolution

The resolution law above is measured at fixed `L = 10`, so `N` and `dx` move
together and cannot separate finite-size from finite-resolution. The scan holds
the spacing fixed at `dx = 0.104` and doubles the box:

| run | N | L | dx | Z3 |
|---|---:|---:|---:|---:|
| recorded | 96 | 10 | 0.104 | 0.172071 |
| scan | 192 | 20 | 0.104 | **0.192257** |

Doubling the box at fixed spacing raises `Z3` by 11.7% (an effective
`Z3 ~ L^0.16` over this one doubling), against the factor 3.07 that the
resolution series loses per grid step. So the box is a **10% systematic on the
absolute value, not the cause of the decay**: the negative survives the box
scan, and extrapolating the measured slope to a 4x box (`L = 40`, same `dx`)
would still give only `0.215`. The box-size dependence is real but weak, and it
is now measured rather than assumed.

## The nine controls

| control | test | result | verdict |
|---|---|---|---|
| estimator bias | block-average on fixed physical scale | native vs smoothed differ < 3% at both N; same-scale ratio 3.073 = native 3.070 | not the estimator |
| flat amplitude | anchor `V = (lambda/4)(rho^2-v^2)^2` | resolution ratio 0.327 vs standard 0.326 | not the amplitude |
| defect gas | `2pi/3` plaquette winding | density falls 1.909e-4 -> 7.708e-5 while Z3 falls | not a vortex gas |
| local decorrelation | `C(r) = <cos 3 dphi>` | `C(1.0)` rises 0.890 -> 0.913 | not local |
| global twist | mean wrapped gradient, low-k modes | Theta 1.3151 -> 1.2795 (constant); A1/A0 0.599 -> 0.581 | not a twist |
| box walls | periodic vs fixed faces | 0.528236 vs 0.528226 (N=64), 0.172072 vs 0.172071 (N=96) | not the walls |
| box size | N=192/L=20 vs N=96/L=10 at fixed dx=0.104 | 0.192257 vs 0.172071 (+11.7%, effective L^0.16) | not the cause; a 10% systematic |
| weighting | unweighted `|sum e^{3i phi}|/N` | 0.371 -> 0.110 (ratio 0.296) vs weighted 0.326; weighted/unweighted 1.42 -> 1.57 | not the weight |
| seed class | mirror and random-phase seeds | mirror identical; noise seed 0.522232/0.170257 (ratio 0.3260 vs 0.3258, within 1.1%) | not the seed |

## The surviving statement

At fixed physical time the weighted distribution of `3 phi` broadens with
resolution, uniformly across every spatial mode, while the field's local
correlation and its vorticity do not grow. The `rho^2` weighting selects the
more coherent high-amplitude regions and therefore *masks* part of the decay
rather than causing it.

**The order parameter is not stationary, and the topology survives while it
grows.** At N = 96 the same seed gives `Z3 = 0.172071`, `0.333942`, `0.598690`
at t = 1.5, 3.0, 6.0: the field is still ordering, and by t = 6 it has crossed
the 0.5 threshold. At N = 128, where the Hopf charge is available from the
same runs, `Z3 = 0.073235`, `0.145548`, `0.284742` at t = 1.5, 3.0, 6.0
with `H = 0.999998`, `0.999991`, `0.999932`: **the charge is intact while
the coherence nearly quadruples**, and the growth is a power law
`Z3 ~ t^0.98` over a factor 4 in time - linear to 2%. The rise is therefore ordering, not the texture unwinding into a
uniform phase - the alternative reading is excluded at that grid. The recorded t = 6 pair (N = 96/128) is consistent with this
and gives the crucial number: the N-decay is `N^-2.58` at t = 6 against
`N^-2.91` at t = 1.5.

A *softening* exponent is the signature of a transient rather than a stationary
decay: larger systems order more slowly, so an early snapshot shows a steeper
decay, and the exponent should relax toward zero as the ordering front fills in.
The entire resolution series was taken at t = 1.5. The negative therefore holds
for **early times**, and the continuum statement is untested: if the softening
continues, `Z3` becomes N-independent at late times and the order parameter
survives in the continuum, which would reopen claim 15.

Combining the two: `Z3` grows roughly linearly in `t` (`0.073 -> 0.146` for a
doubling of the window at N = 128) and falls as `N^-2.9` at fixed `t`. The two
together mean the ordering time grows as `t_ord ~ N^2.9`, so at fixed `t` the
order still vanishes as `N -> inf`, but it does so because the field needs
longer to order, not because it cannot. The negative is therefore a statement
about timescales: **no finite time reaches order in the continuum limit**, and
the order parameter is present at `t ~ N^2.9`. That is a weaker claim than
"no order in the continuum" and it must be stated that way.

The remaining test is `Z3(t)` at N = 192 and 256 for t up to 12, which would
check whether the linear growth in `t` persists or saturates; the N = 128
t = 6 point is running and would confirm the linear trend to a factor of 4 in
`t`.

This is a statement about **this dynamics and this estimator**. It is not a
theorem about the continuum. Absolute values carry a box systematic of about
11.7% per box doubling at fixed spacing, so the exponent fit is quoted from the
fixed-`L = 10` series and the box drift is reported separately.

## What would reopen it

Any one of these would be a genuine reopening, and each is specific enough to be
tested:

1. **A conserved phase charge.** The current potential has no quantity that pins
   the phase globally; a dynamics with one (a phase current with a background
   charge, an axial anomaly term) could hold the order. **Tested and closed**
   (`examples/z3_conserved_charge.rs`, specification in
   `paper/z3_conserved_charge_spec.md`): a scalar phase `theta` with conserved
   total is coupled to the azimuth by `-(lambda/2)[1 - cos(3(phi - theta))]`,
   the `lambda = 0` control reproduces the recorded `Z3` and `H` exactly, and
   `int theta` is conserved to machine precision. The lock multiplies the order
   parameter at every grid (x1.22 at N = 64, x1.35 at N = 96) but leaves the
   ratio `Z3(96)/Z3(64)` at 0.359 against the 0.326 baseline - within 11%, far
   from the 0.6 needed to reopen. A constant prefactor does not change a
   scaling law, so this mechanism is closed; the pre-registered verdict table
   in the specification says so before the numbers were seen.
2. **A different order parameter.** Z3 measures phase coherence; a topological
   or defect-based order parameter (linking number of the phase field's
   preimages) might be resolution-stable where Z3 is not. **Partly settled by
   the data in hand.** The Hopf estimator is precisely such a measure, and it
   *is* resolution-stable (0.937, 0.99994, 0.999998 at N = 64/96/128), but it is
   a **quantized** charge: its stability is the stability of a defect count, not
   a coexistence signal, so it cannot substitute for the order parameter. The
   non-quantized defect measure that does exist, the `2pi/3` plaquette-winding
   density, *falls* with resolution (1.909e-4 -> 7.708e-5) exactly as Z3 falls,
   so it tracks the decay rather than escaping it. What remains untested is the
   specific linking number of the phase field's preimage loops, the only
   non-quantized topological candidate left on this list.

   **Attempted and inconclusive on its own check.** The estimator was built
   (`src/linking.rs`, `src/vortex_lines.rs`, `examples/z3_linking.rs`) and
   applied at N = 64. The phase field reproduces the recorded `Z3 =
   0.528225821`, but the defect structure does not close: **11 631 segments,
   95 loops, 5 551 discarded open chains (48%)**, and a **net winding of
   1.05e4**, where a closed surface requires exactly zero. The cause is the
   phase's singularity wherever the transverse field vanishes, not the
   linking integral (whose Hopf-link, separated, orientation and symmetry
   tests all pass). Per the specification's pre-registered rule, a failed
   topology check means the estimator is not trusted and **no conclusion is
   drawn** about mechanism 2. A different field representation (a
   stereographic coordinate, or a smoothed phase away from the cores) is
   required before this candidate can be tested.
3. **A larger box at fixed resolution.** The correlation length is
   box-saturated; only a box-size scan can separate finite-size from finite-N
   (the ES-07 lesson: a calibration that moves with L is not a calibration).
   **Tested** (`examples/z3_seed_class.rs <N> <steps> base <length>`):
   `N=192, L=20` at `dx = 0.104` matches the `N=96, L=10` spacing and gives
   `0.192257` against `0.172071`, +11.7%. The box is a 10% systematic, not the
   driver, so this mechanism is **closed for one doubling**; at the measured
   slope a 4x box (`L = 40`) would still reach only `0.215`, far below unity.
4. **A different seed class.** Every run starts from the same Hopfion; a family
   of seeds would show whether the decay is universal or a property of this
   texture. **Tested** (`examples/z3_seed_class.rs`): the mirror seed is
   identical by symmetry (`0.528225821` / `0.172071489`), and a deterministic
   random transverse-phase seed (15% amplitude) gives `0.522232256` /
   `0.170256878`, a ratio of `0.3260` against the base `0.3258` and values
   within 1.1%. The decay is universal across these seeds, so this reopening
   mechanism is **closed**; a wider family remains possible.

## Consequences for claim 15

Claim 15 remains UNVERIFIED, and the reason is now precise: at fixed time the
coexistence signal (Z3 order) is absent in the continuum limit under every
control tested, the decay law predicts a fifth point outside its fitted
window to 4.9%, while the topology estimator converges. Of the four would-be
reopening mechanisms, three are now settled (seed class closed, box size
closed for a doubling and quantified at 11.7%, different order parameter
partly settled because the stable topological measure is quantized and the
falling defect density tracks Z3). The one genuinely open path is a dynamics
with a conserved phase charge. The production
thresholds for force and bond are met at N = 128; the failure is specifically
the order parameter.

Classification: **mathematical/numerical negative**, reproducible from the
examples cited above.