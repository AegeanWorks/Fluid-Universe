# The ordering time at N = 128, and a pre-registered prediction for N = 256

**Status: prediction registered 2026-12-10, before the B10 `t = 30` run finished and
before any N=256 long run exists.** It is written down here so that it cannot be
fitted after the fact.

## What is measured

The B10 continuation (`examples/hopfion_n128_long.rs`, N=128, mu=20, dt=5e-4,
chunks of 0.5 time units) crosses the programme's ordering criterion
`Z3 >= 0.5` at

    t_ord(128) = 11.29   (linear interpolation between t=11.0 and t=11.5)

with the Hopf charge at that moment `H = 0.99867`, i.e. topology intact to 0.13%.
The previous record contained no N=128 crossing at all: it stopped at `t = 6`,
where `Z3 = 0.284742`. So the earlier statement 'N=128 does not cross within the
recorded window' was a statement about the window, not about the system.

## The caveat that must travel with it

This is **not** a stationarity transition. The relative energy change per chunk
is `-0.0298` at the start and `-0.0335` at `t = 12`, i.e. the field is still
relaxing at a steady fractional rate and has not reached a plateau. `Z3` grows
while the energy keeps falling, and `corr(Z3, 1-H) = 0.772` over the 24 chunks:
order and topology degradation are driven by the same relaxation. D15's lesson -
that equal steps are not equal statistical states - applies here in advance, and
the honest description is `Z3` rising during relaxation, not a phase transition
at a critical time.

## The prediction

Two measured laws combine. At fixed time the order parameter decays as
`Z3 ~ N^-2.87`, and at fixed N it grows as `Z3 ~ t^p`. Setting `Z3(N, t_ord) =
0.5` gives

    t_ord(N) ~ N^(2.87 / p).

The exponent `p` is not settled: it starts at `0.998` and has fallen to `0.810`
by `t = 12`, with a global fit of `0.965`. The prediction is therefore a band,
not a number:

| p used | implied exponent | t_ord(256) |
|---:|---:|---:|
| 0.97 | 2.96 | **88** |
| 0.90 | 3.19 | **103** |
| 0.81 | 3.54 | **131** |

**Prediction: an N=256 run of the same physics crosses `Z3 = 0.5` between
`t = 88` and `t = 131`, i.e. 8-12 times later than N=128.**

**Falsification.** A crossing outside `[80, 145]` refutes the combination of the
two laws, and the direction of the miss is informative: too early means the
fixed-time decay exponent is too steep (the ordering signal is a finite-size
effect), too late means `p` is still falling and the growth genuinely saturates
below the threshold at large N.

The practical consequence is that the continuum statement is a timescale
statement with a measured anchor rather than an extrapolation from one grid:
`t_ord` is 11 at N=128 and of order 100 at N=256, so no finite time reaches order
in the continuum limit, while every finite grid does order eventually.
