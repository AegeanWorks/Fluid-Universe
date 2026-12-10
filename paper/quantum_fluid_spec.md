# Specification: quantum mechanics as a fluid (D10, D11)

Status: specifications only. The purpose is to test what a fluid formulation
*reproduces exactly* and where it breaks, not to claim that quantum mechanics is
hydrodynamics.

## 1. The mapping that is exact

Writing `psi = sqrt(rho) exp(i S / hbar)` turns the Schrodinger equation into

    d_t rho + div(rho v) = 0,          v = grad S / m,
    d_t v + (v.grad) v = -grad(V + Q) / m,
    Q = -(hbar^2 / 2 m) lap(sqrt(rho)) / sqrt(rho).

This is the Madelung rewriting. It is **exact** wherever `rho > 0`; it fails at
nodes, where the phase is undefined and `Q` diverges. That failure is not a
detail - it is the same obstruction that stopped the preimage-linking estimator
in Band C1 - and it is the honest boundary of the fluid picture.

## 2. D10: tunnelling with an exact control

A one-dimensional wavepacket incident on a rectangular barrier of height `V0` and
width `a` has the transmission probability

    T = 1 / (1 + V0^2 sinh^2(kappa a) / (4 E (V0 - E))),   kappa^2 = 2m(V0 - E)/hbar^2.

Simulate the linear equation (not the fluid form) and measure `T` from the
transmitted flux; compare with the closed form at three energies.

**Controls:** `T -> 1` far above the barrier; `T -> 0` for a wide, high barrier;
flux conserved to 1e-10. **Falsifier:** `T` off the formula by more than 2%,
which would indicate a boundary or flux-normalisation error, not new physics.

**Status: converging, not yet calibrated.** The norm is conserved to 1e-8 and
the ordering is right. The transmission error falls with resolution - 55% high
at `n = 8192`, 16% at 16384, and at 32768 the two lower energies pass while
`E = 3, V0 = 5, a = 1.5` misses by 31% low (0.0369 against 0.0539). Four
geometry errors were fixed on the way (box wrap-around, a packet short of the
barrier, a weighted prediction missing above-barrier components, and the
coarse barrier whose effective width was 1.84 against 2.0), and the trend with
resolution confirms the last of them as the dominant error. The remaining
high-energy miss is the packet's energy spread sampling the steep part of the
barrier; a plane-wave calibration would settle it. The test is ignored rather
than deleted.

## 3. D11: two-slit interference from a single wavefunction

Evolve `psi` through a double aperture and measure the fringe spacing in the
far field. The prediction is `Delta x = lambda L / d` with `lambda = h / p`.

**Controls:** fringe spacing against the formula to 5%; the pattern disappears
when one slit is closed; the pattern survives a 2x smaller time step.

**Status: attempted, not converged.** The 2-D split-step solver conserves the
norm to 1e-8, but one slit and two slits both show three intensity maxima at
the screen: the apertures are about 2.5 cells wide and the `1e3` barrier at
`dt = 0.05` is a 50-radian potential phase per step, under-sampled. A variance-
contrast test was tried first and is wrong in principle, because a single slit
diffracts as well (1.17 against 1.39). The fringe-spacing control needs a finer
grid, wider apertures and a smaller step; the test is ignored with this note.

## 4. What this cannot do

- It cannot reproduce **entanglement or Bell violation**: there is no known
  fluid analogue of a singlet state, and the Madelung rewriting of a
  two-particle wavefunction lives in configuration space, not in 3-D fluid
  space.
- It cannot show that quantum mechanics *is* hydrodynamics: `Q` is constructed
  from the wavefunction, so the fluid picture is a rewriting, not a mechanism.
  The one thing it does show is which parts of quantum behaviour are wave
  mechanics (interference, tunnelling, quantised circulation) and which are not.

## 5. The literal "water" analogue, for the record

Walking droplets (Couder, Fort, Bush) are the only *experimental* fluid system
that reproduces single-particle quantum-like behaviour: a millimetric droplet
bouncing on a vibrating bath is guided by its own Faraday wave, giving
quantised orbits, tunnelling-like barrier crossing and single-particle
interference. Their known limit is exactly the limit above - no multi-particle
entanglement. A simulation would need a wave equation coupled to a particle
position, which is a day's work and is not specified here.

## 5a. D18: quantised circulation

In a superfluid the circulation around a vortex is quantised,
`Gamma = n h / m` with integer `n`, because the order parameter is
single-valued. Simulate a Gross-Pitaevskii vortex and measure the phase
winding around a contour.

**Controls:** winding is an integer to 1e-6; `n = 2` carries twice the energy
and splits (the D9 result); the winding does not change under relaxation.
**Why it matters:** this is the one place where a fluid quantity is *exactly*
quantised, and it is the same integer that the Hopf charge counts in 3-D.

**Status: calibrated.** Measured windings are `+1`, `+2`, `-1` for the seeded
charges, exactly and unchanged after 4000 relaxation steps, with the energy
falling from 1686 to 125 (`q = 1`) and 1276 to 190 (`q = 2`): the integer is
conserved while the field relaxes, which is the topological control. The
defect *counter* reports four plaquettes for one core at every charge and
placement, so it cannot detect a split; that blocks D9.

## 5b. D19: the Aharonov-Bohm analogue

A wavepacket encircling a vortex acquires the phase
`Delta phi = (m / hbar) oint v . dl = (m / hbar) Gamma`, so the fringe shift
is proportional to the circulation even where the flow is negligible.

**Controls:** phase shift proportional to `Gamma` over a factor 4; zero shift
for a closed path not enclosing the vortex; the shift is independent of the
wavepacket amplitude.

**Status: not independent - it reduces to D18.** The flow around a vortex is
irrotational outside the core, so the vector potential is a pure gauge there
and the Aharonov-Bohm phase along a path is exactly the enclosed circulation,
which is the winding D18 already measures as an integer. A 'simulation' that
multiplies the wavefunction by `exp(i Gamma theta)` would be a tautology, and
one that evolves a packet around the core would be a two-path interferometer,
which is blocked on the same geometry that stopped D11. Recording this rather
than manufacturing a result: the item needs a *different* medium (a genuine
gauge field with a non-integrable phase) before it can test anything that D18
does not already test.
**Honest limit:** this reproduces the *geometry* of the Aharonov-Bohm phase,
not the electromagnetic vector potential; the analogy substitutes
circulation for flux.

## 5c. D20: walking droplets (the literal water analogue)

A millimetre droplet bouncing on a vertically vibrated bath is guided by its
own Faraday wave. The known phenomenology: a preferred wavelength set by the
forcing, quantised orbital radii in a circular corral, and diffraction-like
scattering at a slit.

**Controls:** the walking threshold (bouncing to walking transition) at the
measured critical acceleration; orbital radii quantised with spacing set by
the Faraday wavelength; the wave field's memory decays on the measured
timescale.
**Honest limit:** this is the strongest *experimental* fluid analogue of
single-particle quantum behaviour and has no analogue of entanglement; it is
also the most expensive item here (a particle-wave coupling solver).

**Status: qualitative control achieved, quantitative controls open.**
`src/walker.rs` implements the minimal pilot-wave model (impact-driven Gaussian
packets decaying with a memory time, acceleration `-beta grad h - c v`). The
wave memory decays exactly as `exp(-t/T_m)` (1e-6), and there is a genuine
**walking threshold**: below `impact ~ 0.037` the droplet rests (speed 7e-6 at
0.02), above it walks (0.53 at 0.05) and the speed grows monotonically to 9.76
at an impact of 5 - the qualitative behaviour real walkers show. What is not
established is the *quantitative* content: the threshold here depends on the
model's drag and memory rather than on a measured critical acceleration, and
the orbital quantisation at the Faraday wavelength needs a corral geometry and
a calibration this harness does not have. The qualitative reproduction is the
honest claim.

## 6. Cost

D10 and D11 together: about two hours including tests, seconds to run. D12
(walking droplet) is deferred and unspecified.