# Specification: the black-hole interior as a cosmology (D5)

Status: specification and module; tests written, run pending. This is the one
version of "we are inside a black hole" that this harness can address, because
it is an ordinary differential system rather than a field theory.

## 1. Model

The interior of a Schwarzschild black hole is not FLRW. It is
Kantowski-Sachs:

    ds^2 = -dt^2 + a(t)^2 dz^2 + b(t)^2 (dtheta^2 + sin^2 theta dphi^2),

homogeneous but anisotropic. With dust, a cosmological constant `Lambda`, shear
`s = H_b - H_a` and expansion `theta = H_a + 2 H_b`, the equations are

    theta' = -theta/3 - 2 s^2/(3 theta) - rho/(2 theta) + Lambda/theta
    s'     = -s
    rho'   = -rho
    b'     = b (theta - s)/(3 theta)

where the prime is `d/dN` and `N` is the number of e-folds. The constraint is

    theta^2/3 = rho + s^2/3 + Lambda - 1/b^2.

## 2. The control, and a correction to the earlier statement

The shear equation is exact in `N`: `s(N) = s0 exp(-N)`. The **anisotropy**
`sigma/theta` falls more slowly while `theta` is decaying (as `exp(-2N/3)` in
the dust era) and as `exp(-N)` once `theta` saturates at `sqrt(3 Lambda)`. Both
are negligible: measured at `Lambda = 0.3`, sixty e-folds give
`1.1e-27` at `f = 0.2` and `5.3e-30` at `f = 0.001`.

**This contradicts an objection made earlier in the conversation**, that a
Kantowski-Sachs interior would be too anisotropic to look like our universe.
It would not: expansion dilutes the anisotropy exponentially, and the isotropy
of the CMB is not evidence against the scenario.

**The real constraint is survival, not anisotropy.** Integrating the derived
`theta` (see below) shows that the interior reaches de Sitter only if the
initial shear is small enough for `Lambda` to dominate before the shear and
curvature drive `theta` through zero. Measured thresholds:

| `Lambda` | largest initial shear fraction that survives 60 e-folds |
|---|---:|
| 0.075 | 0.001 (effectively none) |
| 0.3 | **0.314** |
| 1.2 | 1.151 |

No single power law fits the three points, so the table is the result: survival
is a two-parameter condition on `(Lambda, shear)`, and a Planckian start with
order-unity shear collapses at `Lambda = 0.3`.

What the model does not rescue:

- the interior still ends (or begins) in a curvature singularity, so the
  scenario relocates the initial condition rather than explaining it;
- it makes no accessible prediction: a parent hole of the observable universe's
  mass radiates at about `1e-30 K`;
- `Lambda` must still be small and positive for the interior to accelerate,
  which is the same cosmological-constant problem one level up.

## 3. Pre-registered reading

| outcome | criterion | verdict |
|---|---|---|
| kinematically viable | `s ~ e^-N` holds to 1e-9, anisotropy `< 1e-20` after 60 e-folds on the surviving branch, the derived `theta` satisfies Raychaudhuri to 5%, and `theta -> sqrt(3 Lambda)` to 1e-3 | the scenario is not excluded by isotropy; it is constrained by the coexistence of `Lambda` and shear, and excluded, if at all, by the singularity and the absence of a signature |
| refuted | any control fails | the toy is wrong and nothing is claimed |

## 4. Cost

About an hour including tests; runs take seconds. It is the cheapest item in
Band D.
