# Claim 5b: free-rotor universal spectrum -- proof assessment

## Status and decision requested

This note drafts the complete proof that the free rotor spectrum is
E_n = n^2 / (2I) for all integers n and all I > 0, for **explicit
owner acceptance or rejection**. It does not by itself change the
ledger verdict: claim 5b stays **UNVERIFIED (general proof coverage
pending)** until the owner accepts this argument (then the upgrade
path in the last section applies) or rejects it with reasons. The
numeric legs cited below are already audited in two processes
(`audit.free_rotor_grid`, `audit.free_rotor_all_modes`); this note
assesses whether the analytic argument plus those legs closes the
universal statement. The candidate derivation previously sketched
in AUDIT_COVERAGE.md is expanded here with the determinant
computation made explicit.

## Statement to assess

The free-rotor Hamiltonian on the circle phi in [0, 2 pi] with
moment of inertia I > 0,

    H = -(1 / (2I)) d^2 / dphi^2,

with periodic domain (psi and psi' periodic), has eigenvalues

    E_n = n^2 / (2I),   n = 0, +/-1, +/-2, ...,

with multiplicity 1 for n = 0 and 2 for n != 0 (the +/- n pair).

## Hypotheses (load-bearing, stated explicitly)

1. **Configuration space is the circle.** phi is an angle, so
   wavefunctions live on S^1: psi(2 pi) = psi(0) and
   psi'(2 pi) = psi'(0). The domain is the periodic H^2 space on
   [0, 2 pi]. Other self-adjoint domains on an interval (Dirichlet,
   Neumann, twisted) would give different spectra and are not the
   rotor; periodicity is forced by the geometry, not chosen.
2. **I > 0.** The I-scaling is the exact factor 1/(2I) throughout;
   I <= 0 is not a rotor.
3. **One cited standard theorem.** Completeness of the Fourier
   basis {exp(i n phi) / sqrt(2 pi)} in L^2(S^1) is used as a
   standard input (like Tonelli/FTC in the claim-6b note), not
   re-proved here. Everything else below is elementary ODE and
   linear algebra.

## Proof

Let psi be a nonzero eigenfunction, H psi = lambda psi, in the
periodic H^2 domain. Elliptic regularity on a compact interval
makes psi C^2 (indeed smooth by bootstrap), satisfying

    -psi'' = 2 I lambda psi   on [0, 2 pi],  psi, psi' periodic.

**Step 1 (lambda >= 0).** Integrate by parts:

    2 I lambda ||psi||^2 = int |psi'|^2 dphi - [psi' conj(psi)]_0^{2 pi}.

The boundary term vanishes by periodicity of both psi and psi',
so lambda = (1 / (2I)) ||psi'||^2 / ||psi||^2 >= 0.

**Step 2 (lambda = 0).** Then psi' = 0 a.e., hence psi is constant:
the n = 0 mode with E_0 = 0, multiplicity 1.

**Step 3 (lambda > 0: periodicity forces integer wave number).**
Put k = sqrt(2 I lambda) > 0. The real general solution is
psi = A cos(k phi) + B sin(k phi). Periodicity at phi = 2 pi:

    A (cos 2 pi k - 1) + B sin 2 pi k = 0,
    -A sin 2 pi k + B (cos 2 pi k - 1) = 0.

Nontrivial (A, B) exists iff the determinant vanishes:

    (cos 2 pi k - 1)^2 + sin^2 2 pi k = 2 - 2 cos 2 pi k
                                     = 4 sin^2(pi k).

This is zero iff sin(pi k) = 0 iff k is a positive integer.
For integer k >= 1 both equations are 0 = 0, so (A, B) is free:
a 2-dimensional eigenspace span{cos k phi, sin k phi} (complex:
span{exp(i k phi), exp(-i k phi)}), with

    lambda = k^2 / (2I),   k = 1, 2, 3, ...

**Step 4 (no other spectrum).** Steps 1-3 classify every
C^2 periodic eigenfunction: its eigenvalue is n^2 / (2I) for some
integer n. By Hypothesis 3 the Fourier basis is complete in
L^2(S^1), and H acts diagonally on it with exactly these
eigenvalues (each basis vector is a Step-3 eigenfunction), so
there is no room for additional eigenvalues or continuous
spectrum: the spectrum is {n^2 / (2I) : n in Z} with the stated
multiplicities. The argument is simultaneous for all I > 0
because I enters only through the factor 1/(2I) from Step 1 on.

QED for the universal statement, modulo the one cited standard
theorem in Hypothesis 3.

## Numeric support already audited

- `audit.free_rotor_grid`: independent periodic-grid quadratic form
  at modes 0, +/-1, +/-3, I = 1; fine-grid max error < 5e-5 with
  1024-to-2048 refinement ratio near four (h^2 law).
- `audit.free_rotor_all_modes`: every mode |n| <= 200 at
  I = 0.5 / 1 / 2 / 7 obeys the exact FD dispersion bound
  (pi n / N)^2 / 3 (worst ratio 1.0) with refinement 3.963;
  max relative error 7.819e-3 at N = 4096, decreasing as h^2.
- Production rotor spectrum (`src/rotor.rs` checks) reproduces
  the mu -> 0 free levels against the same n^2 / (2I) values.

The numeric legs confirm the low modes and the all-mode FD error
law; they are not themselves the proof. The proof above is the
analytic step the owner is asked to accept or reject.

## Caveats the owner should weigh

1. **Fourier completeness is cited, not proved here.** It is the
   single standard input. Rejecting it means rejecting standard
   L^2 harmonic analysis; accepting the note means accepting that
   citation explicitly.
2. **Domain choice is physical, not arbitrary.** Periodic H^2 is
   the rotor on S^1. A rotor on an interval with walls would have
   a different spectrum and is a different claim.
3. **Regularity bootstrap.** Step 3 uses C^2 classical solutions;
   the H^2-domain to C^2 step is the standard ODE regularity for
   -psi'' = const * psi with continuous RHS. Weak/eigenfunction
   formulations land in the same class.

## Decision requested

- **Accept**: the argument is complete under the stated
  hypotheses plus the one cited standard theorem. Then claim 5b
  may be upgraded from UNVERIFIED to PROVEN citing this note and
  the two audit records; the finite-mode numeric records remain
  as complementary checks.
- **Reject / amend**: state which step fails (periodicity
  determinant, completeness citation, domain choice) and the
  verdict stays UNVERIFIED with the reason recorded here.

Until one of those is recorded, claim 5b remains UNVERIFIED and
this note is an assessment draft, not a verdict change.
