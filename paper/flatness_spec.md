# Specification: is the present universe flat, and what would it cost if not (D8)

Status: specification only. The question is not "is Ω = 1" but "how much tuning
does an observed flatness require", which is an exact computation.

## 1. Model

A Friedmann model with matter, radiation, curvature and Lambda:

    H^2 = H0^2 [ Omega_m a^-3 + Omega_r a^-4 + Omega_k a^-2 + Omega_Lambda ],
    Omega(a) - 1 = Omega_k a^-2 H0^2 / H^2.

No integration is needed: the deviation is a closed-form function of `a`, so the
"simulation" is an evaluation, and the controls are the local slopes of
`ln |Omega - 1|` against `ln a`.

## 2. Controls

| epoch | predicted slope | why |
|---|---|---|
| radiation | +2 | curvature grows relative to radiation |
| matter | +1 | curvature grows relative to dust |
| Lambda | -2 | curvature decays once Lambda dominates |

These are exact in the model, so a mismatch is an algebra error, not a result.

## 3. What is measured

1. The three slopes, against the closed-form prediction.
2. The **tuning factor**: the value of `|Omega - 1|` at `a = 10^-30` needed for
   `|Omega0 - 1| < 0.01` today, and the same at matter-radiation equality.
3. The turn-around: the scale factor after which the deviation stops growing.

## 4. Pre-registered reading

| outcome | criterion | verdict |
|---|---|---|
| flatness problem quantified | the three slopes match, and the tuning factor is a single number with its scale given | the flatness problem is stated as a number for this model, classified **mathematical** |
| error | any slope is wrong | arithmetic error; nothing reported |

## 5. What it cannot say

It says nothing about *why* the initial deviation was small. Inflation is one
mechanism that drives `Omega -> 1`; the model here has no inflaton, so no
mechanism claim is made. This item measures the size of the problem, not its
solution.

## 6. Cost

Under an hour including tests; the computation takes milliseconds.