# Specification: analog gravity from the background flow

Status: specification only; not implemented, not run. This is the one gravity
claim the programme can legitimately make, and it is a claim about an
**effective metric for perturbations**, not about the origin of gravity.

## 1. What is claimed, and what is not

**Claimed.** A medium with a background flow `v(x)` and a local wave speed
`c_s` gives small perturbations a propagation governed by an effective metric

    ds^2 = -(c_s^2 - v^2) dt^2 - 2 v . dx dt + dx . dx

This is Unruh's acoustic metric. It is not a hypothesis: it is a derived
correspondence, and Bose-Einstein condensates have realised it, including an
analog horizon where `|v| = c_s` and a surface gravity `kappa` at that horizon.

**Not claimed.** That gravity is derived. There is no back-reaction (the medium
does not respond to the metric it defines), no equivalence principle for
arbitrary matter, and the gravitational constant is a medium parameter, not a
fundamental one. Weinberg-Witten obstructs a massless spin-2 composite in a
Lorentz-invariant theory, so an emergent graviton needs a non-relativistic
microscopic sector - which is exactly what analog gravity has and a fundamental
claim would not.

## 2. Model

Use the existing 3-D field core. A background configuration with a steady phase
current defines `v(x)` (the transported frame) and `c_s` (the measured sound
speed of the relevant mode, from its long-wavelength dispersion). Perturbations
are evolved on top of the frozen background.

## 3. Tests

| # | prediction | control |
|---|---|---|
| A1 | in a *uniform* background, the perturbation dispersion is `omega = c_s k` to the grid's accuracy | measured `c_s` from the dispersion itself; no free parameter |
| A2 | with flow, the dispersion becomes `omega = c_s k - v . k` | scan `v` and compare the Doppler slope |
| A3 | the effective metric is **independent of the perturbation amplitude** in the linear regime | amplitude scan over a factor 10; departure marks the nonlinear regime, not a failure |
| A4 | a flow profile that crosses `c_s` produces a turning point (a horizon) at the predicted position | the crossing is predicted from the measured `v` and `c_s`, not fitted |
| A5 | the surface gravity `kappa` at that horizon scales with the flow gradient as predicted | scan the gradient; `kappa` is the classical content of the Hawking temperature |

**On the Hawking temperature.** The analog temperature is
`T = hbar kappa / (2 pi k_B)`. A classical lattice simulation has no `hbar` and
cannot measure `T`; it can only measure `kappa` (A5). Any claim about `T` from
this harness would be numerology, and is excluded by construction.

## 4. Pre-registered reading

| outcome | criterion | verdict |
|---|---|---|
| supported | A1 and A2 pass within 2%, A3 holds over a factor 10 in amplitude, A4 predicts the horizon position within one grid cell | the acoustic metric is realised by this medium; classified **mathematical/analog** |
| partial | A1-A3 pass but the horizon (A4) is not realised in the accessible parameter range | the metric holds in the smooth regime only; say so |
| refuted | A1 or A2 fails beyond 5% | the correspondence does not hold here and nothing else is reported |

## 5. Limits that must appear in any result

- No back-reaction: the metric is fixed by the background, and the background is
  not changed by the perturbations.
- No equivalence principle: only the medium's own excitations see this metric.
- `G` is a medium parameter (`c_s`, density, gradient), not a constant of nature.
- No area law, so the thermodynamic derivations of Einstein's equations
  (Jacobson 1995 and successors) are not available: those *assume* `dS = dA/4G`.
- The low-entropy initial condition - the actual content of the cosmological
  arrow - is untouched.

## 6. Cost

A linearised perturbation solver on the existing grid plus the flow extraction:
about 3-4 hours of implementation and tests. Runs are minutes, because the
background is frozen. This places the item in Band D of the plan by
time-to-result, even though its compute is small.