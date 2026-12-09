# Cross-tradition comparisons (ES-13 .. ES-17)

Status: synthesis of the ten implemented ES experiments. These are
*comparisons of mathematical mechanisms*, not claims that the traditions are
equivalent or that any account is physically true. Where a comparison has an
exact content it is stated as such; otherwise it is marked illustrative.

## ES-13 Tzimtzum and cosmic separation: contraction and differentiation

**Mechanism A (constraint, ES-03):** a phi^4 field with zero total charge has a
kink-antikink pair as its minimiser; the pair energy is `4 sqrt2/3 = 1.885618`,
measured to 0.01%.

**Mechanism B (separation, ES-07):** Cahn-Hilliard phase separation of a
conserved field; the equilibrium interface has energy per unit area
`sqrt(kappa) * 4 sqrt2/3` (the same double-well functional, with the gradient
coefficient `kappa`).

**Exact relation:** the two are the *same* interface functional. The phi^4 kink
energy is the case `kappa = 1`; the CH interface tension is that energy times
`sqrt(kappa)`. Contraction does not add a new mechanism - it **forces the wall
to exist** by fixing the total charge, while separation lets the wall form
spontaneously from an unstable mixed state. That is the cleanest comparison in
the set: a constraint and an instability produce the same object, and the object
has one closed-form energy.

## ES-14 Emptiness and Ein Sof: structure without a substrate

**A (relations, ES-05):** communities persist 3.2x longer than under random
rewiring, but the degree-preserving null is within 10% of the model, so the
persistence is carried by degree structure.

**B (graph dimension, ES-01):** the spectral dimension of a relational graph is
well defined (ring 1.024, torus 2.048, ER 2.708) although the graph has no
embedding.

**Comparison (illustrative):** both models produce measurable structure without
a persistent substrate, but neither produces a *novel* structure: the graph has
the dimension of its construction, and the communities have the lifetime of
their degree constraints. "No fixed boundaries" is satisfiable; "structure that
is not implied by the construction" is not demonstrated here.

## ES-15 Emanation and the hierarchical heavens: a hierarchy of scales

**A (cascade, ES-02):** the binomial multifractal has the exact spectrum
`tau(q) = -log2(p^q + (1-p)^q)`, recovered to 0.000000 (and 0.006 under noise).

**B (seven-level emergence, ES-12):** specified but not implemented; a
seven-layer network would test whether a *dynamical* system produces a scale
hierarchy rather than having one imposed.

**Comparison (illustrative):** the cascade shows that a hierarchy of scales has
a compact description; it does not show that a dynamics generates one. ES-12 is
the missing half of this comparison and is left open deliberately rather than
replaced by an imposed hierarchy.

## ES-16 Shevirah and the phase transition: fragmentation and repair

**A (percolation, ES-04):** the giant component follows `S = 1 - exp(-c(1-f)S)`
to 0.027, and repair restores it exactly (`0.982750 -> 0.022250 -> 0.982750`).

**B (phase separation, ES-07):** domains coarsen; the growth exponent moves with
N and L, so the calibration is inconclusive.

**Comparison (illustrative):** both models fragment and both recover, but the
recoveries differ in kind. Percolation repair is *exact* because the removed
edges are restored; Cahn-Hilliard coarsening is irreversible in the sense that
the final domain pattern is not the initial one. The motif ("break, then
repair") is satisfiable in both readings, and the exactness of the network
repair is a property of the restoration rule, not of the breaking.

## ES-17 Dependent origination and cosmic ordering: local rules, global order

**A (communities, ES-05):** local rewiring produces persistent communities above
a random null.

**B (rule 184, ES-09):** a local move rule produces a global current
`min(rho, 1-rho)` to 0.0175 across the density range.

**Comparison (illustrative):** rule 184 is the stronger case: a purely local
rule fixes a global, closed-form observable, which is what "local relations
generate global order" would have to mean. The community model produces
persistence but no closed-form global quantity.

## Summary of the comparisons

| pair | relation | status |
|---|---|---|
| ES-13 contraction vs separation | **same interface functional**; `E_CH = sqrt(kappa) * 4 sqrt2/3` | exact |
| ES-14 emptiness vs Ein Sof | structure without a substrate | illustrative |
| ES-15 emanation vs hierarchy | a hierarchy has a compact spectrum; generation not shown | illustrative, ES-12 open |
| ES-16 fragmentation vs transition | both fragment; repair differs in kind | illustrative |
| ES-17 local rules vs global order | rule 184 fixes a global current | calibrated on one side |