# Claim 6b: slice-wise Bogomolny bound -- proof assessment

## Status and decision requested

This note drafts the complete slice-wise proof of the claim-6b lower
bound for **explicit owner acceptance or rejection**. It does not by
itself change the ledger verdict: claim 6b stays
**UNVERIFIED (general bound audit pending)** until the owner accepts
this argument (then the upgrade path in the last section applies) or
rejects it with reasons. The numeric legs cited below are already
audited in two processes (`audit.wall_slice_bound`,
`audit.wall_equality_counterexample`); this note assesses whether
those legs plus the argument below close the general statement.

## Statement to assess

For finite-energy walls connecting adjacent vacua for each y, the
candidate lower bound is E_2D >= T L_y, where

    E_2D[phi] = int int [ ((phi_x)^2 + (phi_y)^2)/2 + V(phi) ] dx dy,
    V(phi)   = mu (1 - cos 3 phi),   mu > 0,

the vacua are phi_m = 2 pi m / 3, adjacent vacua differ by 2 pi / 3,
L_y is the extent in y, and the wall tension is

    T = int_{0}^{2 pi / 3} sqrt(2 V(phi)) dphi = (8/3) sqrt(mu).

(Computation: sqrt(2V) = 2 sqrt(mu) |sin(3 phi / 2)|, nonnegative on
[0, 2 pi / 3], and the integral is 2 sqrt(mu) (2/3) (1 - cos pi)
= 8 sqrt(mu) / 3.)

## Hypotheses (load-bearing, stated explicitly)

1. **Per-slice adjacency.** For (almost) every y, phi(., y) connects
   two adjacent vacua: phi(-inf, y) = phi_a(y) and
   phi(+inf, y) = phi_b(y) with phi_b(y) - phi_a(y) = +/- 2 pi / 3.
   The slice endpoints may in principle depend on y; only adjacency
   per slice is used. Without this hypothesis the per-slice bound
   is 0 (same-vacuum slices), so the hypothesis cannot be dropped.
2. **Regularity.** phi is absolutely continuous in x for a.e. y
   (e.g. phi in H^1_loc with the stated slice limits), the energy
   integral converges, and slice integrals may be integrated in y
   (Tonelli applies since the density is nonnegative a.e.).
3. **mu > 0.** For mu = 0 the tension is 0 and the bound is trivial;
   the interesting statement assumes mu > 0.

On a finite box with faces pinned to exact adjacent vacua per slice
the same argument applies verbatim on the finite x-interval (the
fundamental-theorem step below is on a finite interval), so the
simulation boundary conditions already used in the project are
covered without tail corrections.

## Proof

**Step 1 (the y-gradient only adds energy).**

    E_2D >= int dy int dx [ (phi_x)^2 / 2 + V(phi) ] =: int E_slice[y] dy,

since (phi_y)^2 / 2 >= 0 pointwise. Equality holds iff phi_y = 0
a.e.

**Step 2 (Bogomolny bound per slice).** Fix y. Pointwise AM-GM,

    (phi_x)^2 / 2 + V(phi) >= sqrt(2 V(phi)) |phi_x|,

with equality iff |phi_x| = sqrt(2 V(phi)) (both sides are the
square (1/2)(|phi_x| - sqrt(2V))^2 expanded). Integrating in x and
using the triangle inequality and the substitution u = phi(x, y)
at fixed y (valid since F o phi is absolutely continuous in x for
F' = sqrt(2V), by the chain rule a.e. and the fundamental theorem
of calculus):

    E_slice[y] >= int sqrt(2V) |phi_x| dx
              >= | int sqrt(2V) phi_x dx |
              = | F(phi_b(y)) - F(phi_a(y)) | = T,

where the last equality is per-slice adjacency (Hypothesis 1):
F differs by exactly T between adjacent vacua, for either
orientation.

**Step 3 (integrate in y).** E_2D >= int T dy = T L_y. QED for the
inequality.

**Equality conditions.** E_2D = T L_y iff both steps are equalities
a.e.: phi_y = 0 a.e. (Step 1) and, per slice, |phi_x| = sqrt(2V)
a.e. with phi_x of one consistent sign (the AM-GM equality plus
the triangle-inequality equality). With phi_y = 0 the profile is
y-independent, and phi_x = +sqrt(2V) (increasing wall) is the
first-order BPS equation phi' = 2 sqrt(mu) sin(3 phi / 2) on
(0, 2 pi / 3), whose solutions with the adjacent-vacuum limits are
exactly the translates of phi_BPS(x) = (4/3) arctan(exp(3 sqrt(mu) x))
(mu = 1: (4/3) arctan(exp(3x))). So equality holds iff the wall is
an unshifted BPS wall: y-independent **and** tension-minimizing
per slice. This is exactly the equality characterization already
stated in the ledger row for claim 6b; the earlier incorrect
claim that y-independence alone suffices is the k != 3 family
already falsified by `audit.wall_equality_counterexample`
(energy 4k/9 + 4/k, minimum 8/3 at k = 3, ratio 5/4 at k = 6).

## Numeric support already audited

- Slice energies from the profile itself match 4k/9 + 4/k to
  1.9e-13 (k = 1, 3, 6; minimum T = 8/3 at k = 3, mu = 1).
- Pointwise Bogomolny excess (phi')^2/2 + V - sqrt(2V)|phi'|
  vanishes to 4.4e-16 on the k = 3 BPS wall and equals exactly 2
  at the k = 6 centre (strict AM-GM away from BPS).
- y-shifted BPS families s(y) = A sin(y) on L_y = 2 pi exceed
  T L_y by exactly the shift-gradient excess (separable formula),
  with direct 2D quadrature agreeing to 5.3e-15 relative;
  equality only at A = 0, matching Step 1's equality condition.
- Records: `audit.wall_slice_bound`,
  `audit.wall_equality_counterexample` (two processes each).

These checks support each inequality and equality leg on concrete
families; they are not themselves the proof. The proof above is
the analytic step the owner is asked to accept or reject.

## Caveats the owner should weigh

1. **Regularity class.** The proof is written for absolutely
   continuous slices (H^1_loc suffices). Distributional or
   measure-valued walls are outside the statement as drafted.
2. **Per-slice adjacency is essential.** Walls whose slice
   endpoints wind or sit in the same vacuum for some y are not
   covered; the ledger statement already restricts to adjacent
   vacua per y, and this note keeps that restriction explicit.
3. **Finite-box numerics.** The finite-interval form needs faces
   pinned to exact vacua per slice; pinned-face simulations
   satisfy this, free-boundary ones need a tail argument.
4. **mu = 0 / negative mu** are degenerate or excluded (V must be
   nonnegative for sqrt(2V) and for Step 1's comparison).

## Decision requested

- **Accept**: the slice-wise argument is complete under the stated
  hypotheses. Then claim 6b may be upgraded from UNVERIFIED to
  PROVEN citing this note and the two audit records; the equality
  characterization above matches the ledger text.
- **Reject / amend**: state which hypothesis or step fails
  (regularity, adjacency, equality conditions) and the verdict
  stays UNVERIFIED with the reason recorded here.

Until one of those is recorded, claim 6b remains UNVERIFIED and
this note is an assessment draft, not a verdict change.
