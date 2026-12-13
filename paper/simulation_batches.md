<!-- coderabbit-ai-generated:v1 -->

# Simulation batches: what to test next

The circulant algebra is exact under its stated assumptions. The Koide
quotient fit still leaves the phases free, and multiple actions reproduce
the same moduli. The WZW results establish arithmetic realizability; the
matching exponents do not supply the physical angles. The Hopfion results
have yet to show both resolved topology and sustained triatic order.
See the [unification status](unification_status.md) for the existing evidence.

## Batch 1: scan the full shared phase offset

The [original example](../examples/monomial_sum_breaking.rs) fixed the
offset at zero. The [new audit](../examples/spurion_shared_offset.rs) uses
the same moduli and Koide phase targets in radians. For each charge it
minimizes the Euclidean norm of the phase gradient over the entire offset
circle, after dividing by the sum of the weights. The resulting minimum is
strictly positive for every charge in the scan. The equal-phase control,
which has a stationary offset, gives zero to floating point precision. A
separate finite-difference calculation checks the result on a dense grid.

There is also an exact global argument for any positive integer charge
`q`. Write the potential as a positive sum of
`cos(a*theta_1 + b*theta_2 + c*theta_3 + offset)` over all nonnegative
triples with `a+b+c=q`. Its lower bound is minus the sum of weights.
Setting all phases to a common `theta` and
`q*theta + offset = pi (mod 2*pi)` attains it. At any global minimum every
term must attain its individual bound. Comparing charge vectors
`(q,0,0)`, `(q-1,1,0)`, and `(q-1,0,1)` then forces equality of the
phases modulo a full turn. There are `q` global minima on the phase torus
for a fixed offset. The unequal target phases are excluded for this whole
family. A common negative sign can be absorbed into the offset. Missing
monomials, independent offsets, or competing terms with different charges
fall outside the argument.

Hessian rank places a separate local constraint: three phase directions
need three independent charge vectors for full rank. The strengths can
be tied, and periodic terms can have multiple isolated minima. A related
mechanism is worth testing only if the charge set, relative weights, and
offsets are fixed without using the target phases.

Reproduce [the phase CSV](../results/spurion_shared_offset.csv):

```sh
timeout 900s cargo run --locked --example spurion_shared_offset
timeout 900s cargo test --locked --example spurion_shared_offset
```

## Batch 2: compare Hopfion grids at matched flow time

The [historical resolution legs](../examples/hopfion_n128_extension.rs)
step with the gradient of the discrete energy. That gradient includes the
cell volume `dx^3`. With the volume weighted metric, the gradient is the
discrete gradient divided by `dx^3`, so the comparable flow time is
`raw_time * dx^3`. At fixed box size and raw step count, the finer grid
has evolved for less flow time. This clock is a convention for gradient
descent; it does not assign a physical time to the simulation.

The [pilot](../examples/hopfion_flow_clock.rs) holds the box, initial field,
couplings, and frozen faces fixed. It measures the spectral Hopf estimator,
triatic order, transverse weight, and energy. It halves the integrator
step at fixed flow time and includes a fine-grid control at the same raw
time as the middle grid. Energy decreases in every leg. The fine-grid
control develops much less triatic order, while the middle and fine grids
agree much more closely at equal flow time. The coarsest grid still has a
substantially lower final Hopf estimate. The clock accounts for much of the
early ordering gap in this pilot; spatial errors remain. This short window
does not reproduce the late trajectories, certify topology preservation,
or update claim 15.

Reproduce [the flow CSV](../results/hopfion_flow_clock.csv):

```sh
timeout 900s cargo run --locked --example hopfion_flow_clock
```

## Next batches, in order

1. **Extend the matched flow comparison.** Checkpoint two fine grids at
   equal flow times, halve the time step, and repeat at a larger box with
   the same spatial resolution. Add a control with the triatic potential
   turned off. Track triatic order and transverse weight together, use the
   sampled homotopy guard on every transition, and retain force, bond and
   late-window drift checks. Only interpret sustained order as coexistence
   if the original acceptance criteria also pass.
2. **Test whether the unstable mode survives refinement.** Compute the
   tangent Hessian on independently relaxed candidates at matched flow
   time, using the volume weighted metric to compare eigenvalues across
   grids. Displace fields both ways along the leading negative mode,
   compare their energy and subsequent flow with an undisplaced control,
   and check whether the growth survives time, grid, and box refinement.
3. **Require an external target for a flavor model.** Predeclare a
   cross-sector interaction and fix its choices before fitting. Fit on
   two sectors and report the held-out sector's quotient and phase errors
   against simple interpolation baselines, rotating the holdout. Include
   mixing or scale ratios only if the model predicts them without fitting
   more coefficients. The existing WZW host count and the three-point
   fit alone supply no such test.
