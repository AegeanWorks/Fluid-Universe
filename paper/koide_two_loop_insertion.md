# Exploratory two-loop lepton flavor insertion

## Scope

The old two-loop drift estimate in claim 4c was retracted because no
calculation supported it. This note evaluates a *partial* two-loop insertion
as a sensitivity experiment. It does not reinstate that estimate and is not
a complete two-loop Standard Model running or matching calculation.

## Equations and conventions

Use the diagonal lepton and top/bottom truncation of `src/rg_crosscheck.rs`,
with t=ln(mu/GeV), SU(5)-normalized g1, and L=1/(16 pi^2). The one-loop
equations and initial values are those of that file. Set
T=3 y_t^2+3 y_b^2+sum_i y_i^2. With the Higgs convention
V(H) containing lambda/2 (H^dagger H)^2, the flavor-dependent part of the
two-loop charged-lepton beta function in [Luo and Xiao, Eqs. 5, 8 and 9](https://arxiv.org/abs/hep-ph/0207271) contributes

    (1/y_i) (dy_i/dt)_insert = L^2 [ 3/2 y_i^4
      + y_i^2 (-9/4 T - 6 lambda + 387/80 g1^2 + 135/16 g2^2) ].

Family-universal two-loop terms in that equation are omitted. The gauge and
quark equations remain one-loop; lambda is evolved at one loop using the
same source's convention. The lepton insertion is switched on or off in
otherwise identical coupled systems; its changes in the one-loop trace are
fed back into those systems. Thus the switched-on numerical trajectory also
contains higher-order effects from solving the truncated equations, and is
not a strict fixed-background integral.

The initial lepton, top, bottom and gauge inputs match the existing audit at
M_Z=91.1876 GeV. The initial lambda is **illustrative**, set by the tree-level
proxy lambda=(m_H/246 GeV)^2 with m_H=125.25 GeV. The alternative proxies
120 and 130 GeV probe model-input sensitivity; they are not measurement
uncertainties or a confidence interval. No loop-level Higgs matching is used.

## Results

The reported baseline is Q(10^16 GeV)-Q(M_Z). The insertion shift is the
endpoint Q with the selected two-loop terms on minus the endpoint Q with
them off. Positive lepton square roots are used throughout.

| Higgs proxy (GeV) | One-loop baseline | Partial insertion shift |
| ---: | ---: | ---: |
| 120.00 | +3.11950523e-6 | +2.13268446e-8 |
| 125.25 | +3.11950523e-6 | +1.90531954e-8 |
| 130.00 | +3.11950523e-6 | +1.67573097e-8 |

The baseline agrees with the prior independently audited one-loop result.
Doubling 800 to 1,600 RK4 steps changes the insertion shift by at most
6.7e-16, and integrating the same beta functions in linear versus logarithmic
state variables agrees in Q within 6.7e-16. Reversing the insertion sign is
an artificial linearity control: Q(+1)+Q(-1)-2Q(0) has magnitude below
8.0e-15. A separate test checks the generation-difference coefficients.
Two separately launched processes produce identical output. The linear and
log calculations share beta coefficients and RK4, so they are numerical
cross-checks, not an independent derivation of the two-loop equations.

The quoted shift is **not** the full two-loop correction, an error bar, or a
bound on omitted effects. Two-loop background beta functions, universal
two-loop lepton terms, threshold and loop-level matching, lighter quark
Yukawas, mixing, neutrino Yukawas, and higher loops remain outside this
experiment. The 800-to-1,600-step comparison tests discretization only.
Vacuum stability and physical interpretation of the high-scale continuation
are not assessed. The claim ledger's earlier estimate remains retracted.

## Reproduction

```text
cargo test --target x86_64-pc-windows-gnu --example koide_two_loop_insertion
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_two_loop_insertion
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_two_loop_insertion
```

Omit `--target` where the default Rust target is available. Each run is far
below the project's 900-second per-run limit.
