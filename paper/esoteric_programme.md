# Esoteric cosmology simulations: register, specifications, protocol

Status: programme document for the ES track (ES-01..ES-17). This track is a
hypothesis-generation and model-testing side programme. Nothing in it is an
assumption of the core model, and a reproduced creation motif is not evidence
that the corresponding account occurred. Results are classified as
**mathematical**, **physical** or **illustrative**.

## 1. Source-and-concept register

| Tradition | Primary texts | Concepts | Mathematical translation |
|---|---|---|---|
| Kabbalah | *Sefer Yetzirah*; *Bahir*; *Zohar* (Bereshit); Luria, *Etz Hayim* | *Ein Sof*; *tzimtzum*; *reshimu*; *kav*; ten *sefirot*; *kelim*; *shevirat ha-kelim*; *tikkun* | unbounded state; constraint-driven symmetry breaking; residue field; localised source; hierarchy of degrees of freedom; vessel instability; fragmentation; reorganisation |
| Buddhism | *Pali canon* (MN 38, SN 12); Nāgārjuna, *MMK* | *śūnyatā*; *pratītyasamutpāda*; *anitya*; *saṃsāra* | no independent substrate; relations as primary; entities as persistent patterns of change; cyclic formation and dissolution |
| Hebrew Bible | Gen 1:1-10; Job 38:4-11; Ps 104; Prov 8:22-31 | *tohu vavohu*; *tehom*; *raqia*; separation; ordering; Wisdom as craftsman | differentiation of an indistinguishable state; phase separation; tensioned interface; successive ordering transitions; variational principle |
| Qur'an | 21:30; 11:7; 41:11; 51:47; 36:82; 55:7 | *ratq/fatq*; throne upon the water; *dukhān*; *mūsiʿūn*; *kun*; *mīzān* | splitting of a joined state; substrate + boundary; two-phase condensation; scale factor; instantaneous quench; conservation/balance |

Interpretive cautions are part of the record: *śūnyatā* is not the physical
vacuum; *ein sof* is not a scalar field; the Qur'anic verses are not physical
equations. The translations above are the researchers' constructions.

## 2. Specifications

### ES-01 Primordial potential
**Question:** can structure emerge without assuming a metric, a time or a
pre-existing space?
**Model:** a finite graph `G = (V, E)` with no embedding; a scalar `x_v` per
node; discrete gradient flow on `E(x) = sum_{(u,v) in E} (x_u - x_v)^2` with a
constraint `sum x = 0` and `sum x^2 = 1`. **Emergent dimension** is the spectral
dimension `d_s(s) = -2 d log P(s)/d log s` from the heat kernel
`P(s) = sum_k e^{-lambda_k s}` of the graph Laplacian.
**Controls:** Erdős–Rényi and degree-preserving rewired graphs; a 2-D torus.
**Falsifier:** no plateau in `d_s`, or the same plateau for the null graphs.

### ES-05 Dependent origination
**Question:** can persistent, identifiable entities arise from relations alone?
**Model:** a dynamic graph where a node is only a bundle of its incident edges;
rewiring follows a local rule (preferential attachment with memory). **Entity** =
a connected component that survives a threshold number of rewiring steps.
**Measures:** component lifetime distribution, survival probability, degree
distributions, edge turnover.
**Controls:** static random graphs; degree-preserving rewiring; a model with
node identities but no rewiring.
**Falsifier:** the same persistence statistics in the static null, or lifetimes
set entirely by the observation window.

### ES-06 Emptiness
**Question:** can a persistent entity exist with no independent substrate,
i.e. as a pattern rather than a thing?
**Model:** the KdV equation `u_t + u u_x + delta u_xxx = 0`, which has no
preferred rest state and no potential well; small disturbances disperse. The
one-soliton `u(x,t) = A sech^2(sqrt(A/12 delta)(x - (A/3) t))` has the exact
speed law `c = A/3` and the exact width-amplitude relation.
**Measures:** propagation speed, profile against sech^2, amplitude over time,
the two KdV invariants (mass, energy).
**Controls:** the same initial data with the nonlinear term switched off
(must disperse); two values of `delta` (the width must scale as
`delta^-1/2`).
**Falsifier:** a speed that misses `A/3`, a profile that departs from sech^2,
or a null that spreads as slowly as the soliton.

### ES-12 Seven-level emergence
**Question:** does a *dynamics* produce a level hierarchy, rather than having
one imposed by hand?
**Model:** seven **identical** Kuramoto layers in a chain, coupled through
their mean fields (`K` within a layer, `gamma` between neighbours). No level
gets its own parameters, so any ordering comes from position alone. A single
layer with Gaussian frequencies has the exact mean-field threshold
`K_c = sqrt(8/pi) = 1.5958` and an exact self-consistent `r(K)`.
**Measures:** `r(K)` per layer against the exact mean-field curve; the
coupling `K` at which each layer first reaches `r = 0.5`; the collective order
under `gamma > 0` and `gamma < 0`.
**Controls:** the isolated layer (same `K`), a coherent start for the
equilibrium curve, and the exact mean-field solution (not the near-threshold
approximation, which is 20% low at `K = 4`).
**Falsifier:** a measured curve that departs from the exact mean-field
solution, or no edge correction at all.

### ES-07 Primordial waters
**Question:** do differentiated domains emerge and coarsen from an initially
mixed conserved state?
**Model:** `d phi/dt = lap( f'(phi) - kappa lap phi )`, `f = (phi^2-1)^2/4`, on a
periodic N×N grid, semi-implicit Fourier scheme. Known asymptotics
`L(t) ~ t^(1/3)` (Lifshitz–Slyozov).
**Measures:** domain scale from the first moment of the structure factor;
free energy; mass; growth exponent.
**Controls:** linear diffusion from the same seed; different `kappa`; different
`N`.
**Falsifier:** exponent moves with `N` or `kappa`, mass not conserved, or the
linear null forms domains.
**Status: implemented** (`src/esoteric/primordial_waters.rs`,
`examples/es07_primordial_waters.rs`).

### ES-11 Cyclic creation
**Question:** can creation and dissolution recur without a singular beginning?
**Model:** a closed FLRW toy with a scalar field in a periodic potential,
`H^2 = (8 pi G/3)(rho_phi) - k/a^2`, and a bounce term from a negative-energy
component. **Measures:** number of cycles before numerical failure, minimum
scale factor, sensitivity to initial conditions.
**Controls:** the same model without the bounce term; a harmonic oscillator as
the mathematical baseline.
**Falsifier:** the cycle requires fine-tuning of the initial phase, or the
bounce is singular at every resolution.

## 3. Literature comparison

- **Phase separation:** Cahn & Hilliard (1958); Lifshitz & Slyozov (1961) for the
  `t^(1/3)` coarsening; the conserved dynamics and its null (linear diffusion)
  are standard.
- **Emergent geometry:** Causal Sets (Bombelli–Lee–Meyer–Sorkin 1987), Causal
  Dynamical Triangulations (Ambjørn–Jurkiewicz–Loll), Group Field Theory
  (Oriti), tensor networks and MERA (Swingle 2012), graph-based spacetime models
  (Konopka; Markopoulou–Smolin).
- **Relational ontology:** Rovelli's relational quantum mechanics and loop
  quantum gravity's spin networks; the philosophical literature on structural
  realism.
- **Clock models:** the `Z_n` clock model's universality changes near `n = 4-5`,
  which is why the vacua ladder (`n = 3, 4, 6, 7, 9`) is not numerology.
- **Novelty statement:** a model is not novel because a tradition inspired it.
  Novelty must come from mathematics, dynamics, explanatory power or a
  discriminating prediction.

## 4. Assumptions and limitations (shared)

- The translations are researchers' constructions, not the traditions' own
  claims.
- Every experiment uses a finite grid or graph; finite-size scaling is required
  before any continuum claim.
- Numerical artefacts (discretisation, boundary conditions, solver limits) are
  falsifiers, not footnotes.
- A spectral or graph dimension is not physical spacetime.
- Results are classified; only a physical classification would need independent
  replication and, eventually, observation.

## 5. Results format

Every run prints line-oriented records so experiments are comparable:

    experiment=ES-07 version=1 N=128 L=100 dt=0.05 kappa=1.0 seed=20261209
    step=500 t=25.0 L=8.13 mass=0.0500000000 energy=0.012345
    ...
    chi2_kind=domain_growth exponent=0.32 mass_drift=1e-14 energy_drift=1e-3

The trailing `chi2_kind` line is the experiment's summary statistic, so a
tables-of-runs comparison needs no parsing of prose.

## 6. Protocol fields (per experiment)

ID and version; tradition and passage; concept and context; translation;
assumptions; state variables and equations; initial and boundary conditions;
parameter ranges; numerical method and convergence; seeds; results and
uncertainties; null comparisons; falsification criteria; classification;
limitations.

## 7. Status

| ID | Experiment | Status |
|---|---|---|
| ES-07 | Primordial waters | **implemented and run** |
| ES-05 | Dependent origination | **implemented and run** |
| ES-01 | Primordial potential | **implemented and run** |
| ES-11 | Cyclic creation | **implemented and run** |
| ES-08 | Light and darkness | **implemented and run** |
| ES-10 | Cosmic measure | **implemented and run** |
| ES-04 | Vessel fragmentation | **implemented and run** |
| ES-09 | Cosmic command | **implemented and run** |
| ES-02 | Emanation cascade | **implemented and run** |
| ES-03 | Primordial contraction | **implemented and run** |
| ES-06 | Emptiness | **implemented and run** |
| ES-12 | Seven-level emergence | **implemented and run** |
| ES-13..ES-17 | cross-tradition | **compared** in `paper/esoteric_cross_tradition.md`: ES-13 is exact (shared interface functional), the rest illustrative |