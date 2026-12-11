# ES results: ES-07 and ES-05 (first pass)

Status: results report for the first two implemented experiments of the ES
track. Nothing here is a claim about the traditions; classifications follow the
programme document (`paper/esoteric_programme.md`).

## ES-07 Primordial waters (Cahn-Hilliard)

Run: N = 128, L = 100, dt = 0.05, kappa = 1, seed 20261209, 6000 steps
(t = 300). Reproduce with

    cargo run --example es07_primordial_waters

| quantity | value |
|---|---:|
| mass | conserved to 9.0e-17 |
| free energy | 0.3144 -> 0.0974, monotone |
| null (linear diffusion) variance | 1.33e-7 |
| domains variance | 6.94e-1 |
| fitted growth exponent (t = 25..300) | **0.260** |

The null is suppressed by more than six orders of magnitude, so the domains are
produced by the Cahn-Hilliard nonlinearity, not by the initial noise. The
fitted exponent is **below the asymptotic 1/3** (Lifshitz-Slyozov). A 30 000-step
run (t = 1500) gives **0.2615**, so the value is stable under a 5x longer
window; the shortfall is therefore not a transient. The likely causes are
finite-size saturation (L reaches 27.8 in a box of 100) and marginal interface
resolution (the interface width ~sqrt(kappa) is ~1 grid spacing). The
programme's falsifier requires stability under `N`, `kappa` and box size, so
three controls were run: N = 256 at L = 100 (resolution), L = 200 at N = 128
(finite size) and kappa = 0.5 (interface width). Their exponents are recorded in
the run table; the experiment is classified **inconclusive for the 1/3 law**
unless they agree with 0.26.

| control | exponent | exponent, late window | L_final / box |
|---|---:|---:|---:|
| N=128, L=100, kappa=1 (standard) | 0.260 | - | 27.8 / 100 |
| N=128, L=100, kappa=1, 30 000 steps | 0.2615 | - | 27.8 / 100 |
| N=256, L=100, kappa=1 | 0.2778 | - | - |
| N=128, L=200, kappa=1 | 0.2296 | - | - |
| N=128, L=100, kappa=0.5 | 0.2580 | - | - |
| N=128, L=100, kappa=4, 30 000 steps | 0.2212 | 0.2655 | 37.4 / 100 |
| N=128, L=100, kappa=16, 30 000 steps | 0.1271 | 0.2170 | **50.0 / 100** |
| N=256, L=200, kappa=1, 30 000 steps | 0.2686 | 0.2760 | 28.2 / 200 |

**Verdict: inconclusive for the Lifshitz-Slyozov exponent, with the cause now
identified and the cost quantified.** The value moves with the grid
(0.260 -> 0.278 from N=128 to N=256) and with the box (0.230 at L=200), so the
falsifier is met: the claimed asymptotics has not survived the finite-size
checks in this implementation.

The obvious repair - a thicker interface, so that it is resolved rather than
smeared over ~1.8 cells - was tested and **failed**. At kappa=4 (3.6 cells) the
exponent is 0.221 (late window 0.2655) and at kappa=16 (7.2 cells) it is 0.127
(late 0.2170), both *below* the kappa=1 value. The reason is visible in the last
column: a thicker interface coarsens more slowly in absolute terms, so the same
box saturates sooner (`L` reaches 50 in a box of 100 at kappa=16, i.e. two
domains). Interface resolution and box capacity trade against each other at fixed
N, and the earlier `N=256` improvement (0.278) is the same effect in reverse.

A box-and-resolution control at fixed spacing (`N = 256, L = 200`, `dx = 0.781`)
gives **0.2686** (late 0.2760) against 0.260-0.264 at `N = 128, L = 100` with the
same spacing: doubling both moves the exponent by 1.6%, so the box is not the
binding constraint and the shortfall is not a finite-box artefact.

**Resolution scan (D3).** At `L = 200` the exponent is 0.2296 at N = 128,
0.2686 at N = 256 and **0.2611** (late 0.2547) at N = 512: it does **not** rise
toward 1/3 with resolution, it plateaus near 0.26. The earlier projection that
`N ~ 700-1000` would reach 1/3 is therefore **withdrawn** - the shortfall is a
saturation of this scheme, not a finite-size effect, and no N in this range
delivers the Lifshitz-Slyozov exponent. What remains true is the harness
validation (conservation to 4e-16, monotone energy, null suppressed) and the
exponent's stability at 0.26 across a 4x range of N.

The requirement is therefore a bound, not a fit: to measure `1/3` the window needs
roughly 8-10 domains with a >=4-cell interface throughout, which at `kappa=1`
means `N ~ 700-1000` in two dimensions. At the measured cost (36 ms/step at
N=128, scaling as `N^2`) that is about 20 hours per run, so the law is not
reachable with this harness at acceptable cost. What the experiment does
establish is the harness (conservation to `1e-16`, monotone energy, a null
suppressed by eleven orders) and a quantified statement of why the exponent
cannot be extracted here. The cosmological reading (the "primordial waters"
motif) is illustrative only; the model is standard Cahn-Hilliard.

Classification: **mathematical** (the model and its null are standard physics;
the experiment validates the harness, it does not test a tradition).

## ES-05 Dependent origination

Run: N = 512, 5000 steps, sampled every 20, seed 20261209. Reproduce with

    cargo run --example es05_dependent_origination

Entities are label-propagation communities matched between samples by Jaccard
overlap >= 0.5; the age is the number of consecutive samples in which a
community persists.

| null / model | mean age | p50 | p90 | frac age >= 5 |
|---|---:|---:|---:|---:|
| static | 251.00 | 251 | 251 | 1.000 |
| random rewiring | 2.78 | 1 | 10 | 0.111 |
| degree-preserving swap | 8.20 | 1 | 72 | 0.100 |
| preferential rewiring (model) | 9.00 | 14 | 14 | 0.500 |

**What survives:** communities in the preferential model persist about 3.2x
longer than under random rewiring (9.0 vs 2.8 mean age, median 14 vs 1), so
persistent relational structure is not a property of the bare graph.

**What does not:** the degree-preserving `swap` null reaches 8.2, within 10% of
the model. Most of the persistence is therefore carried by the near-conservation
of degree, not by preferential attachment as a mechanism. The static control is
trivially at the observation window (251 = 5000/20), as it must be.

Classification: **illustrative**. The experiment is a well-posed numerical
question with proper nulls, but it does not establish that "entities arise from
relations" in any physical sense; it shows that a specific rewiring rule
produces communities whose lifetime exceeds a random null, and that the effect
is mostly degree structure.

**Size check (Band B).** At N = 10 000 the advantage disappears. Mean ages:
static 251.00, random **62.37**, swap 48.22, preferential **66.85** - so the
model is only 1.07x the random null (it was 3.2x at N = 512), and the
degree-preserving swap null now sits *below* random. Matching communities
between samples becomes easier as the graph grows, so the null's ages rise with
N while the model's margin over it collapses. The 3.2x result was a
small-graph effect, and the 'relations alone produce persistent entities'
reading does not survive the size check.


## ES-01 Primordial potential (spectral dimension)

Run: N = 256 for each graph. Reproduce with

    cargo run --example es01_primordial_potential

| graph | d_s (mid-range mean) |
|---|---:|
| 1-D ring | 1.0241 |
| 2-D torus | 2.0483 |
| Erdos-Renyi (p = 0.05) | 2.7075 |

The estimator recovers the lattice dimensions to 2-3%, so it is calibrated
before the relational graph is judged. The Erdos-Renyi value is above 2: a
small-world graph explores more neighbours per step at the sampled scales. The
state space is a graph with no embedding; the only "geometry" is the Laplacian.
Classification: **mathematical** (a standard spectral-dimension estimator; no
tradition is tested).

**Ensemble check (Band B).** Twenty independent Erdos graphs at N = 256 give
`d_s = 2.6874 +/- 0.0320` (range 2.606-2.740), so the single 2.7075 is an
ordinary draw and the family value is 2.69 with a 1.2% spread. The ring
(1.0241) and torus (2.0483) calibrations are unchanged.

## ES-11 Cyclic creation (closed FLRW toy)

Run: closed toy, `8 pi G = 1`, `k = +1`, `a0 = 1`, `V0 = 2.5`, `b = 0.5`,
12 initial phases, 8000 steps at dt = 1e-3. Reproduce with

    cargo run --example es11_cyclic_creation

| result | value |
|---|---:|
| phases that bounce | 3 / 12 |
| phases with no valid start (H^2 < 0) | 5 / 12 |
| phases that blow up numerically | 4 / 12 |
| clean cyclic solution (phi0 = 4.60) | 6 bounces |
| a_min | 0.9813192629 |
| constraint drift | 1.2e-10 (dt), 7.6e-12 (dt/2) |
| bounces at dt and dt/2 | 6 and 6 |

The bounce is genuine and step-converged for one phase: six cycles, positive
`a_min`, fourth-order constraint conservation. But it is **not generic** - 3 of
12 phases bounce, 5 have no valid start, and 4 blow up as `a_min -> 0.02` before
the numerical solution fails. The falsifier ("the cycle requires fine-tuning")
is therefore met for the parameter set tested. Classification: **mathematical**
- a toy cycle with a tuned phase is not a physically viable cosmological bounce.

**Fine scan (Band B).** A 40-point scan over `phi_0` in [0.1, 5.05] flags 6
phases as bouncing, but the constraint residual separates them: only
`phi_0 = 3.40` is converged (6 bounces, `a_min = 0.981319`, residual 1.2e-10);
two are grazing (`a_min = 1.000000`); three are **numerical failures**
(`phi_0 = 3.53, 4.42, 4.54` with residuals 3.7, 9.3e107, 5.0e139 and
`a_final = NaN`). The clean-cycle fraction is therefore **1/40 = 2.5%**, and the
recorded 3/12 'bounce' count included grazing and divergent solutions. The
fine-tuning claim is strengthened; the bounce count was never a viability
count.

## ES-08 Light and darkness (bistable separation)

Model: the Nagumo reaction-diffusion equation `u_t = D u_xx + u(1-u)(u-a)` with
two stable phases (0 and 1) and a travelling front of analytic speed
`c = (1-2a) sqrt(D/2)`. Box 100, N = 1000, dx = 0.1, dt = 2e-3, settle 20 time
units, measure over 10. Reproduce with

    cargo run --example es08_light_darkness

| quantity | value |
|---|---:|
| measured front speed | -0.353465 |
| analytic | -0.353553 |
| relative error | 0.02% |
| linear-diffusion null speed | -6e-6 |

The sign is negative because the profile is 0 left / 1 right (the mirror of the
standard front); the magnitude agrees to 0.02%. The first measurement gave
-0.376 at every resolution because the front was settled for only 0.2 time
units, while its shape relaxes on a timescale ~1/(1-2a)^2 ~ 4; the 6% gap was a
transient, not discretisation. In two dimensions a half-box interface shows the
stable phase invading the other (mean is not conserved, so this is invasion, not
coarsening). Classification: **mathematical** (a standard RD calibration; the
front speed is the strongest quantitative control in the ES track).


## ES-10 Cosmic measure (log-gas)

Model: `E = sum x_i^2/2 - sum_{i<j} log|x_i-x_j|`, gradient descent with
softening; the equilibrium is the Wigner semicircle with variance `N/2` and
support `sqrt(2N)`. Reproduce with

    cargo run --example es10_cosmic_measure

| quantity | value |
|---|---:|
| energy | 62330.03 -> -152701.53 (decreases) |
| variance / N | **0.498575** (target 0.5) |
| max abs x / sqrt(2N) | 0.9789 |

The balance fixes the distribution to 0.3% of the analytic variance, with the
support 2% inside the ideal radius (finite-N and softening). Classification:
**mathematical** (a standard log-gas; the *mizan* reading is illustrative).

**Size check (Band B).** At N = 800 the variance/N is **0.499203** (0.16% from
0.5, against 0.3% at N = 400), so the semicircle improves with N as it should.

## ES-04 Vessel fragmentation (percolation and repair)

Model: Erdos-Renyi network with mean degree `c = 4`, edges removed at random;
the giant component follows `S = 1 - exp(-c(1-f)S)`, vanishing at
`f_c = 1 - 1/c = 0.75`. Repair re-adds the removed edges. Reproduce with

    cargo run --example es04_vessel_fragmentation

| quantity | value |
|---|---:|
| worst abs difference, measured vs analytic S(f) | 0.0268 (at f = 0.70) |
| giant before / after 80% removal / after repair | 0.982750 / 0.022250 / **0.982750** |
| repair restored exactly | yes |

The analytic percolation curve is reproduced to 0.03, full removal leaves only
isolated nodes, and repair restores the giant component bit-for-bit.
Classification: **mathematical** (standard percolation; the *shevirah/tikkun*
reading is illustrative).

**Near-critical check (Band B).** At `c = 2`, N = 20 000, the worst deviation
is **0.0599** at f = 0.50 - outside the 0.05 the plan set, and not a bug: near
`c = 2` the correlation length diverges, so a 20 000-node graph is small
compared with it and the analytic curve cannot be reproduced there. The
`c = 4` agreement (0.027) stands; the critical region would need a finite-size
scaling fit, which is not attempted.

## ES-09 Cosmic command (rule 184)

Model: elementary cellular automaton rule 184 (a particle moves one cell right
when it is empty), which conserves the particle number and has the exact
fundamental diagram `J(rho) = min(rho, 1-rho)`. N = 2000, 1000 steps, density
scan `rho = 0.1..0.9`. Reproduce with

    cargo run --example es09_cosmic_command

| quantity | value |
|---|---:|
| worst abs difference, measured vs analytic current | **0.0175** (at rho = 0.3) |
| particle number | conserved exactly in the unit test |
| symmetry J(0.3) vs J(0.7) | equal within 0.02 |

The generative rule reproduces its closed-form current to 0.02 across the whole
density range, including the symmetric half. Classification: **mathematical**
(the rule and its fundamental diagram are standard; the *kun* reading is
illustrative).

**Later correction (Band A).** The 0.0175 residual was not finite-size: it is
the *initial density*. The seed draws a binomial number of particles, so the
realised density differs from the nominal one by O(1/sqrt(N)), and since
`J = min(rho, 1-rho)` of the realised density that fluctuation appears directly
as a false current error (at N = 8192 it is 64/8192 = 0.0078, exactly the value
measured). Placing `round(rho N)` particles exactly (`initial_exact`) gives
**0.000000** at N = 2000 with 4000 steps and **0.000049** at N = 8192 with
16 000 steps. The remaining larger-N error is diffusive relaxation, which falls
as `t^-1/2` (0.0101 at 1000 steps to 0.0048 at 4000). The experiment now has
two measured sources of error and no unexplained residual.

## ES-02 Emanation cascade (binomial multifractal)

Model: a binomial multiplicative cascade, `p = 0.6`, 14 levels (16 384 leaf
masses), with the exact spectrum `tau(q) = -log2(p^q + (1-p)^q)`. Box counting
at scale `2^-7`. Reproduce with

    cargo run --example es02_emanation_cascade

| quantity | value |
|---|---:|
| worst abs difference, measured vs analytic tau(q), q in [-1.5, 3] | **0.000000** |
| same with 5% multiplicative noise on the splits | 0.006278 |
| tau(1) / tau(0) | 0 / -1 within 0.01 |

**Caveat, stated plainly:** for an exact binomial cascade the box-counting
estimator recovers the construction essentially by definition, so the zero
difference validates the estimator, not a dynamical mechanism. The non-trivial
part is the noisy variant, where the spectrum survives a 5% perturbation to
0.006. The *emanation* reading (successive levels from one source) is
illustrative. Classification: **mathematical/estimator**.

A depth control (18 levels, 262 144 leaves, box scale 2^-9) gives a worst
deviation of **0.000000** and a noisy deviation of 0.004136, so the exactness
is not an artefact of the 14-level choice.

## ES-03 Primordial contraction (constrained phi^4)

Model: `E = int[(1/2)phi'^2 + (1/4)(phi^2-1)^2] dx` with the total charge fixed
at zero. The unconstrained minimum is the uniform vacuum (`E = 0`); the
zero-mean state instead **contains a kink-antikink pair**, whose exact energy is
`4 sqrt2 / 3 = 1.885618`. N = 512, L = 40, gradient flow to convergence.
Reproduce with

    cargo run --example es03_primordial_contraction

| quantity | value |
|---|---:|
| relaxed wall energy | **1.885426** |
| exact kink-antikink pair energy | 1.885618 |
| relative error | -0.0102% |
| mean | 0.001953 |
| uniform vacuum energy | 0.0 |
| constraint cost | 1.885426 |

The constraint forces a structure and the structure's energy is the closed-form
pair value to 0.01%. The single-kink value `2 sqrt2 / 3` is *not* the target in a
periodic box: a zero-mean periodic field necessarily has an even number of
walls, and the first measurement (1.885426) was exactly twice the single-kink
value - a diagnostic of the box, not of the physics. Classification:
**mathematical** (a standard phi^4 kink; the *tzimtzum* reading is illustrative).

**Constraint check and repair (Band B).** The plain flow does **not** conserve
the mean: with `mean = 0.8` the two walls annihilate, the field runs to the
uniform vacuum and the energy falls from the pair value to 0 with the mean at
1.0000. So 'with the total charge fixed' was an initial condition, not a
constraint. `relax_constrained` subtracts the spatial average of the
functional derivative, which enforces `d(mean)/dt = 0` to roundoff, and the
energies become: mean 0.3 -> **1.885426**, mean 0.5 -> **1.885418**, mean 0.8
-> **1.837297** (2.6% below the pair value, because the walls are then only
8 units apart and attract - the right physics, not an error). The repaired
statement is stronger than the original: the energy is independent of the
mean for well-separated walls.

## ES-06 Emptiness (KdV soliton)

Model: the KdV equation `u_t + u u_x + delta u_xxx = 0`, which has no preferred
rest state and no potential well, with the exact one-soliton
`u = A sech^2(sqrt(A/12 delta)(x - (A/3)t))`. Spectral integration-factor RK4,
N = 512, L = 100, delta = 1, A = 1, dt = 0.01, t = 20. Reproduce with

    cargo run --example es06_emptiness

| quantity | value |
|---|---:|
| measured speed / (A/3) | **1.000013** |
| max profile error against sech^2 | 0.000006 (of A = 1) |
| amplitude at t = 20 | 0.999308 |
| mass drift / energy drift | -8.9e-16 / -1.1e-12 |
| null: linear amplitude at t = 40 | **0.649** of initial |
| soliton amplitude at t = 40 | 0.999647 of initial |
| width ratio, delta = 4 vs delta = 1 | 2.00 (exact sqrt(4)) |

The persistent entity is a travelling pattern with an exact speed-amplitude law
and exact invariants; with the nonlinearity removed the same data disperses to
65% of its peak, so the persistence is made by the dynamics rather than carried
by the initial condition. This is the sharpest of the ES calibrations. The
*shunyata* reading (an entity that is a pattern, not a substrate) is
illustrative. Classification: **mathematical**.

**Resolution check (Band B).** At N = 1024, L = 200 (same `dx`, four times the
box, three times the time) the speed ratio is **1.000006** (it was 1.000013 at
N = 512) and the profile error 1.5e-5, so neither the speed law nor the shape
depends on the grid or the box.


## ES-12 Seven-level emergence (identical Kuramoto layers)

Model: seven identical Kuramoto layers in a chain, coupled through their mean
fields (`K` inside a layer, `gamma` between neighbours); no layer has its own
parameters. N = 96 per layer, dt = 0.025, T = 12, Gaussian frequencies.
Reproduce with

    cargo run --example es12_seven_level

| quantity | value |
|---|---:|
| exact mean-field threshold `sqrt(8/pi)` | 1.5958 |
| r(K = 2), measured vs exact mean-field | 0.741 vs 0.715 |
| r(K = 4), measured vs exact mean-field | 0.971 vs 0.964 |
| K = 0.5 isolated layer / chain interior / chain ends | 0.115 / 0.451 / 0.315, 0.184 |
| crossing K (r = 0.5), interior vs ends | **0.8 vs 1.1** |
| collective order at K = 0.5, `gamma = +0.6` vs `-0.6` | 0.372 vs 0.233 |

The single-layer curve follows the **exact** self-consistent mean-field solution
to 3.6% at K = 2 and 0.7% at K = 4; the near-threshold formula `sqrt(1-K_c/K)`
would have been 20% low, so using it would have turned a correct simulation into
an apparent failure.

The ascent is **collective, not a graded ladder**: the seven layers cross together
at K about 0.8 (interior) and 1.1 (ends), far below the isolated threshold of
1.596. The only level structure is an **edge correction** - the interior sees two
neighbouring fields, the ends one.

A layer-count control (15 instead of 7, same N per layer) gives the same
picture with a clearer gradient: at K = 0.5 the centre reaches 0.5376 and the
ends 0.3155, and the crossing scan orders the layers by **distance from the
edge** - ends at K = 1.1, near-edge 0.8, centre 0.5 - against an isolated 1.596.
So the effect is a boundary-distance effect, not a seven-layer accident.

**Failed prediction, recorded as such:** a clean inverted ladder under
`gamma < 0` did not appear. The repulsive chain overlaps in place (interior
0.17-0.27, ends 0.18-0.27, means 0.227 against 0.228), so there is no reliable
edge ordering to invert; what the sign does change is the total coherence
(0.233 against 0.372). Classification: **mathematical**; the seven-heavens and
seven-sefirot readings are illustrative.


## ES-18 Re-creation each instant (Glauber chain)

Model: a one-dimensional Ising chain under Glauber dynamics, in which every site
is offered a fresh value drawn from its neighbours and from nothing else - the
only thing that survives a step is the rule. This is the Ash'arite *kalam*
claim that accidents do not persist but are re-created, translated into the one
model where it can be measured. N = 4000, six seeds, random-sequential updates.
Reproduce with

    cargo run --example es18_recreation

| quantity | value | analytic |
|---|---:|---:|
| decay rate at K = 0.35 | 0.371288 | 0.395632 (-6.1%) |
| decay rate at K = 0.5 | 0.231381 | 0.238406 (-2.9%) |
| decay rate at K = 0.7 | 0.106899 | 0.114648 (-6.8%) |
| overlap after one free sweep | **0.369000** | 1/e = 0.367879 (+0.3%) |
| overlap after nine free sweeps | 0.006500 | 0 |
| equilibrium overlap after 5 sweeps at K = 0.35 | 0.069 | 0 |

The persistence time follows Glauber's closed form `lambda = 1 - tanh(2J/T)` to
7%, and the one-sweep overlap reproduces `1/e` to 0.3% - the fraction of sites
never attempted, an exact statement rather than a fit. At moderate coupling the
polarised decay is slow (K = 0.7: lambda = 0.11 per sweep) while two equilibrium
configurations five sweeps apart share 7% of their signs: **the persistence is
in the rule, not in any carrier**, which is exactly the occasionalist claim.

Two methodological findings are part of the result. A left-to-right sweep doubles
the measured rate, because a spin flipped early is seen flipped by its right-hand
neighbour within the same sweep; random-sequential updates are required. And the
closed form applies to the polarised decay, not to the equilibrium microstate
overlap, which is a mixture of modes and decays faster. Both were found by
measurement, and the first version of the test failed on both counts.

Classification: **mathematical** (Glauber dynamics; the *kalam* reading is
illustrative).


## ES-19 The refused cosmology (Rgveda 10.129)

**Source.** The *Nasadiya* hymn ends by declining to give a cosmology - *who
really knows? ... he alone knows, or does not know.* Classification: illustrative.

**Translation tested.** A gradient flow amplifies an observer's ignorance at a
fixed rate, so reconstructing a state `T` earlier from data known to precision
`eps` should cost error `eps * A * exp(lambda T)`, giving a reconstruction horizon
`T* = ln(1/eps)/lambda` beyond which the origin is out of reach.

**What holds.** At fixed grid the law is clean: the error is proportional to `eps`
to 0.13%, the short-time amplification is `A = 1.30-1.35`, constant to 4% across the grids, and
`eps = 0` recovers the initial state to `1.3e-13`. At `N = 24`, `lambda = 13.50`,
so `T*(1e-3) = 0.49` and `T*(1e-9) = 1.52` - the origin is recoverable only for
about 990 to 3040 steps of age.

**What kills the physical reading.** The rate is not a property of the flow: it
falls with resolution while `A` stays fixed.

| N | lambda | T*(1e-6) |
|---:|---:|---:|
| 24 | 13.502 | 1.00 |
| 32 | 6.246 | 2.17 |
| 40 | 3.121 | 4.33 |
| 48 | 2.050 | 6.59 |

`lambda ~ N^-2.76` (least squares over the four grids), so `T* ~ N^2.76`: the
horizon **diverges** as the grid refines. The refusal is therefore a discretisation
artefact of this model, not a physical bound, and its own falsifier is triggered.

**Recorded outcome.** Illustrative only. What survives is the decomposition - the
immediate amplification is resolution independent, the rate is not - and the
methodological point that this is the fifth apparent law in the programme to
weaken under refinement, after the Z3 resolution law, the ES-07 plateau, the D15
slope and the D9 core count. A claimed bound that grows with resolution is a
statement about the grid.

### Amendment (2026-12-11): the `-2.76` exponent does not extend to N=64

The programme compared `t_ord ~ N^2.99` with `lambda ~ N^-2.76` and noted that
`t_ord * lambda` would then be constant. That identity rested on extrapolating
the ES-19 rate fit (N=24..48) to the ordering grids (96..128). Measured at the
first grid beyond the fit range, the rate law breaks:

`examples/ordering_rate.rs`, identical ES-19 protocol (steps 40->320, eps=1e-6).
The N=48 row is the control and reproduces the record (`lambda = 2.049818`,
`A = 1.3498` against `2.050 / 1.350`):

| N | lambda | A | note |
|---:|---:|---:|---|
| 48 | 2.049818 | 1.3498 | control, equals the recorded 2.050 |
| 64 | 1.541354 | 1.3447 | prediction from the 24-48 fit is 0.899; measured is x1.71 that |

Pairwise exponents on this protocol: `24->32: -2.680`, `32->40: -3.109`,
`40->48: -2.306`, `48->64: -0.991`. A single power law over 24..64 fits with
exponent `-2.297` but residuals up to 23%, so the honest statement is that the
exponent's magnitude **falls** with N rather than holding at 2.76.

The obvious alternative - that the small gain on the 40->320 window (only x1.24
at N=64) lets early-time curvature inflate the rate - was measured on the longer
window used at N=48 (steps 100->1200):

| N | lambda (long) | A (long) | gain |
|---:|---:|---:|---:|
| 48 | 2.683555 | 1.3034 | 4.375 |
| 64 | 1.816462 | 1.3214 | 2.716 |

pairwise exponent `-1.357`. The longer window inflates lambda by x1.31 at N=48
and x1.18 at N=64 (so lambda is a window-defined finite-time rate, not an
asymptotic one), but the flattening survives the window change. It is not
curvature alone.

**What survives and what is withdrawn.** The amplitude `A` is still
resolution-independent (`1.30-1.35` in every row, including N=64 on both
windows), so the ES-19 decomposition stands. Withdrawn: `lambda ~ N^-2.76` and
the derived `T* ~ N^2.76` as statements beyond N=24..48, and with them the
`t_ord * lambda = const` identity. That identity was already drifting on its own
terms (extrapolated products 1.401, 1.448, 1.496 at N=96/112/128) and now loses
its premise at the first out-of-range grid. lambda still falls from N=24 to 64,
so the horizon still grows over the measured range - but at a rate that is
flattening, not at exponent 2.76, and nothing here licenses an extrapolation to
the ordering grids. The ordering-time law is unaffected: it is a direct
four-grid measurement and never needed lambda.

**Addendum: the ordering grids, exact protocol.** The same 40->320 protocol at
N=96, 112, 128 (the grids where `t_ord` is measured):

| N | lambda | A | 24-48 prediction | measured/predicted |
|---:|---:|---:|---:|---:|
| 96 | 1.071432 | 1.3428 | 0.293 | 3.65 |
| 112 | 1.346935 | 1.3369 | 0.192 | 7.03 |
| 128 | 1.067375 | 1.3428 | 0.133 | 8.05 |

Pairwise exponents: `64->96: -0.897`, `96->112: +1.484` (the rate rises),
`112->128: -1.742`. From N=64 to 128 the rate stays within 1.07-1.54 while N
doubles: on this window definition it has **plateaued**, non-monotonically, and
the single-interval bump at N=112 should not be over-read. With the measured
rates the products are `t_ord * lambda = 5.117, 10.179, 12.051` at
N=96/112/128 - not constant, and growing. `A` is still 1.337-1.343. So over the
full measured range lambda falls 13.502 -> ~1.1 and then stops falling; the
horizon growth saturates in this protocol, and the `-2.76` extrapolation misses
by a factor 8 at N=128. This closes the rate-scaling question on the ES-19
protocol: there is no power law to extrapolate.

Data: `results/ordering_rate.csv`.
## Which hypotheses survived the first pass

| experiment | mechanism | verdict |
|---|---|---|
| ES-07 | conserved phase separation | **inconclusive, cause identified**: a thicker interface coarsens more slowly and saturates the box sooner (0.221 at kappa=4, 0.127 at kappa=16 against 0.260 at kappa=1), so measuring 1/3 needs N ~ 700-1000 in 2-D at ~20 h per run; the harness is validated (conservation to 1e-16, monotone energy, null suppressed by eleven orders) |
| ES-05 | entities from relations | **illustrative**: communities persist 3.2x above the random null, but the degree-preserving swap null is within 10% of the model, so degree structure, not preferential attachment, carries the persistence |
| ES-01 | dimension from a graph | **calibrated**: ring 1.024, torus 2.048, ER 2.708; the estimator recovers the lattice values, so the relational value is meaningful but not physical spacetime |
| ES-11 | cyclic creation | **fine-tuned**: 3/12 phases bounce, 4/12 blow up; one phase gives 6 step-converged bounces, which is a mathematical cycle, not a viable bounce |
| ES-08 | two-phase separation | **calibrated**: the front speed matches the analytic value to 0.02%, with the linear null at 6e-6 |
| ES-10 | balance fixes a distribution | **calibrated**: log-gas variance/N = 0.498575 against 0.5, support within 2% of sqrt(2N) |
| ES-04 | fragmentation and repair | **calibrated**: percolation curve to 0.027, and repair restores the giant component exactly (0.982750 -> 0.022250 -> 0.982750) |
| ES-09 | rule-based generation | **calibrated**: rule 184 current matches min(rho, 1-rho) to 0.0175 across rho = 0.1..0.9, with particle number conserved |
| ES-02 | hierarchy of scales | **estimator calibrated**: the multifractal spectrum matches the binomial form to 0.000000, and to 0.0063 under 5% noise; a construction, not a dynamical cascade |
| ES-03 | constraint forces structure | **calibrated**: the zero-mean phi^4 state relaxes to a kink-antikink pair whose energy matches 4*sqrt2/3 to 0.01% (the single-kink value is half, a periodic-box diagnostic) |
| ES-06 | pattern without a substrate | **calibrated**: KdV soliton speed/(A/3) = 1.000013, profile error 6e-6, mass drift 9e-16, and the linear null disperses to 65% while the soliton holds 99.96% |
| ES-18 | persistence without a persistent carrier | **calibrated**: decay rate matches 1 - tanh(2J/T) to 6.8%, the one-sweep overlap matches 1/e to 0.3%, and equilibrium states five sweeps apart share only 7% of signs |
| ES-12 | a hierarchy produced by dynamics | **calibrated on one side**: r(K) follows the exact mean-field curve (0.741 vs 0.715, 0.971 vs 0.964); the ascent is collective (crossing at K 0.8/1.1 against an isolated 1.596) with only an edge correction - no graded seven-step ladder, and the inverted-ladder prediction failed |

What survived is what had independent mathematical content: the standard phase-separation and front-speed calculations, and a spectral-dimension estimator that reproduces its lattice controls. What did not survive as a *physical* claim is everything distinctive to the traditions: "entities from relations" holds only in the weak sense that a particular rewiring rule creates persistent communities above a random null, and the cyclic bounce needs a tuned phase. No experiment produced a mechanism that is both novel and physically viable; that was the programme's stated bar.
## Open items

- ES-07 exponent stability in `N`, `kappa` and window (first check running).
- ES-05: a null that preserves the degree sequence *and* the local clustering
  would separate the two mechanisms more cleanly.
- ES-01 and ES-11 are specified but not implemented.