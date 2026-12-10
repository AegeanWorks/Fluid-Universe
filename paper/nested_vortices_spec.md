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

## 4a. Status: blocked on the defect counter

The winding control works (D18 is calibrated: the contour winding is an exact
integer and is conserved under relaxation). The *split* cannot be detected,
however, because the plaquette counter reports four defects for a single
core at every charge and at both lattice placements (corner and cell centre),
which is a counting artefact: on a lattice a doubly-wound core spreads its
winding over the plaquettes that touch it. A proper vortex-core locator
(local minima of `|psi|`, then winding per core) is required before D9 can be
measured.

## 5. Honest framing

This is a **calibration**, not a discovery: that a winding-2 vortex splits is
textbook. What it adds is a mechanism the programme does not yet have - a
singularity that contains singularities - which is the natural substrate for
"vortices inside vortices" in the core model, where the same phase singularities
carry the Hopf charge.

## 6. Cost

About two hours including tests; runs are seconds.