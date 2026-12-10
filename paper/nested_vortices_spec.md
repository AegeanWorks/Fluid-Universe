# Specification: nested vortices, a core inside a core (D9)

Status: specification only. "Vortices with their own vortices" has an exact
setting in a complex scalar field: a doubly-wound vortex whose core splits into
two singly-wound vortices.

## 1. Model

A two-dimensional complex field `psi` with Ginzburg-Landau energy

    E = int [ |grad psi|^2 + (|psi|^2 - 1)^2 / 4 ],

evolved by gradient flow. The phase winding around a closed contour is an
integer and is conserved by the dynamics.

## 2. The configuration

`psi = (r / xi)^2 exp(2 i theta)` about the origin: a **winding-2** vortex. Its
core carries twice the phase circulation, and in this model it is unstable to
splitting into two winding-1 vortices that separate - the "vortex inside a
vortex" made visible as two singularities inside one core.

## 3. Controls

- **Topology:** the enclosed winding must remain exactly 2; a change means the
  discretisation is broken, not that the field did something interesting.
- **Energy:** `E` must decrease monotonically.
- **Singularity count:** the number of phase singularities inside the core must
  go from 1 (winding 2) to 2 (winding 1 each); a winding-1 vortex must stay one.
- **Resolution:** the splitting time must not depend on the grid at fixed box.

## 4. Pre-registered reading

| outcome | criterion | verdict |
|---|---|---|
| core splits | winding stays 2, energy falls, singularity count 2, splitting time grid-independent to 10% | the nested-vortex picture is calibrated in this model; classified **mathematical** (standard Ginzburg-Landau physics) |
| no splitting | the core stays single | contradicts standard theory and would indicate a discretisation error |

## 4a. Status: instrumented, inconclusive

The winding control works (D18 is calibrated: the contour winding is an exact
integer and is conserved under relaxation). The *split* cannot be detected,
however, because the plaquette counter reports four defects for a single
core at every charge and at both lattice placements (corner and cell centre),
which is a counting artefact: on a lattice a doubly-wound core spreads its
winding over the plaquettes that touch it. A core locator (local minima of
`|psi|`) now exists and is correct for a single core - one core found, winding
`+1` on a radius-8 contour - but for the charge-2 seed the per-core windings
do not sum to the conserved total (measured `[0, -1]` against a total of 2, and
`[0, 1, 1, -1]` after the core count rises from 2 to 4), so the small contours
are not enclosing the structure faithfully. The measured facts are: the total
winding stays 2 throughout, the core count changes from 2 to 4 between 4000
and 5000 relaxation steps, and the energy falls monotonically. Whether that is
the predicted split into two unit vortices, or a core-ring instability, cannot
be decided with this instrument; a larger contour or a core-separation
measurement is needed.

**Separation measurement (2026-12-10).** Tracking the core positions settles what
the locator is finding: the two cores sit **70.2 units apart in a 100-unit box**,
i.e. at opposite corners, and their separation is constant to three decimals
while the energy falls from 256 to 190. They are therefore periodic-wrap
artefacts of the `(r/xi)^2` amplitude profile, not the vortex: the locator must
be restricted to a neighbourhood of the seeded core (or replaced by a proper
vortex detector) before the split question can be asked. The one positive
statement is that the total winding is 2 in every sample.

## 5. Honest framing

This is a **calibration**, not a discovery: that a winding-2 vortex splits is
textbook. What it adds is a mechanism the programme does not yet have - a
singularity that contains singularities - which is the natural substrate for
"vortices inside vortices" in the core model, where the same phase singularities
carry the Hopf charge.

## 6. Cost

About two hours including tests; runs are seconds.

## Resolution: the split is real, and the winding estimator was aliasing

`Superfluid::cores_within(threshold, centre, radius)` restricts the scan to a
window around the seeded core, with a regression test that the window keeps one
core while the full-box scan keeps a far artefact. With that instrument the
charge dependence is monotone:

| seed charge | first sample with two cores |
|---|---|
| 1 | never (to 6000 steps) |
| 2 | 5000 steps |
| 3 | 1000 steps |

Higher charge destabilises sooner, which is what an instability does and what a
locator artefact would not.

**The charge-2 split, measured.** Until step 4500 there is exactly one minimum.
At 5000 there are two, at `(126,126)` and `(129,129)` - separation 1.657 units -
and each has winding `+1`, summing to the total 2. At 5500 the separation is
2.762 and the windings are still `+1`/`+1`, and the energy falls smoothly
through the transition (183.6 at 5000 against 190.3 at 4000) with no jump, so
the split is a rearrangement and not an injection of energy.

**Why per-core windings previously failed to sum to the total.** Before the
split a charge-2 core is doubly wound, so the phase advances `2 dtheta` between
adjacent cells; once `2 dtheta > pi` the contour estimator aliases and reports
`0` for a singly-located double core - which is exactly what the pre-split
samples show (`per_core=[0]` while the enclosing contour reads 2). The estimator
is only trustworthy on a well-separated set of unit cores, and after 6000 steps
the separation (3.87) exceeds twice the contour radius (1.56), so the per-core
number degrades again. Both limits are properties of the measurement, not of the
vortex.

## Can disorder consume topological charge? Only through the defect channel

This question arose from the B10 series, where the full-band Hopf charge appeared
to fall to 0.53. That fall turned out to be the Nyquist band rather than physics
(see `paper/z3_ordering_time_prediction.md`), and the reason is structural: for a
smooth unit-vector field the Hopf charge is an integer invariant, and the
per-step renormalisation of the O(3) model forbids the one channel that could
destroy it - a vanishing amplitude.

A Ginzburg-Landau field has that channel. Seeding two gases and relaxing both for
2000 steps (`examples/topology_annihilation.rs`, N=128, L=100, xi=1.5):

| gas | defects `t=0` | `t=500` | `t=1000` | `t=1500` | `t=2000` | energy |
|---|---:|---:|---:|---:|---:|---:|
| eight `+1/-1` pairs | 28 | 16 | 12 | 12 | 12 | 499 -> 310 |
| sixteen `+1` | 24 | 24 | 24 | 24 | 24 | 773 -> 503 |

So charge **can** be consumed here, and sixteen defects are annihilated in the
dipole gas. The control is what makes it a measurement: the same-sign gas loses
just as much energy (`773 -> 503` against `499 -> 310`) while losing no charge at
all. Relaxation alone therefore does not consume topology; annihilation does, and
it requires opposite charges to be present.

A caveat on the instrument: `contour_winding(45)` read 0 for both gases, including
the sixteen-vortex one, so the net-charge reading is unreliable at that radius and
the defect counts are the measurement quoted. The earlier D9 note explains a
related aliasing on doubly-wound cores.