# Specification: irreversibility of the core dynamics (D6)

Status: specification only. This is the numerical face of the arrow of time for
*this* model, and it is the only part of the "reverse time" question that can be
settled here.

## 1. Claim to be measured

The core dynamics is a gradient flow, `dphi/dt = -dF/dphi`. Run backwards it is
an anti-gradient flow, and the initial-value problem is exponentially unstable:
an error `eps` grows as `eps exp(lambda T)`. Recovering the initial state from
the final one therefore requires initial data accurate to `exp(-lambda T)`.

`lambda` is not a free parameter: it is the relaxation rate the forward dynamics
already exhibits, and it can be measured from the decay of a perturbation.

## 2. Method

1. Relax a field for a time `T` and record the initial and final states.
2. Re-run backwards from the final state with a perturbation of size `eps` added.
3. Measure the final mismatch against the original initial state as a function of
   `eps` and `T`.
4. Fit the growth rate; compare with the forward relaxation rate.

## 3. Controls

- **Exact control:** at `eps = 0` and with the same time step, the backwards run
  must recover the initial state to roundoff; any failure is an implementation
  error, not a result.
- **Linear law:** the mismatch must scale linearly in `eps` (the instability is
  linear before it saturates).
- **Rate identity:** the fitted growth rate must equal the forward decay rate of
  the same perturbation to within 20%, which is what makes this a statement
  about the dynamics rather than about floating point.

## 4. Pre-registered reading

| outcome | criterion | verdict |
|---|---|---|
| arrow quantified | linear in `eps`, exact at `eps = 0`, rate within 20% of the forward rate | the time-reversal precision requirement `exp(-lambda T)` is measured for this model |
| implementation error | the `eps = 0` control fails | nothing is claimed |

## 5. What it cannot say

This measures the arrow for a dissipative field on a fixed lattice. It says
nothing about whether the cosmological arrow can be reversed by geometry (it
cannot, without a mechanism that also reverses the thermodynamic arrow), and
nothing about wormholes, which are excluded in the plan for the reasons given
there.
