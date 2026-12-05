# Physical Koide relation and signed circulant branches

## Question and scope

Does physical Q=2/3 require the signed circulant condition |c|/|a|=1/sqrt(2)
when eigenvalues have mixed signs? Physical masses are m_i=lambda_i^2, so changing
any eigenvalue sign leaves all masses and Q unchanged. This is a parametrization
test, not a new mass prediction or a dynamical explanation of Koide's relation.

## Exact signed-root identity and its domain

Write z=b+i d=c exp(i delta), where a,b,d,c,delta are real, and let
omega=exp(2 pi i/3). The circulant has rows (a,z,z*), (z*,a,z),
(z,z*,a). Its Fourier columns (1,omega^k,omega^(2k)) are eigenvectors:
using 1+omega+omega^2=0, their eigenvalues are

    lambda_0 = a+2b,
    lambda_1 = a-b-sqrt(3)d,
    lambda_2 = a-b+sqrt(3)d.

Equivalently lambda_k=a+2c cos(delta+2 pi k/3). Summing the three
eigenvalues and their squares, or independently taking tr(M) and tr(M^2), gives

    S=3a, N=3a^2+6(b^2+d^2)=3a^2+6c^2.

For a != 0, Q_signed=N/S^2=1/3+2c^2/(3a^2). Moreover
3N-2S^2=9[2(b^2+d^2)-a^2], so Q_signed=2/3 if and only if
2c^2=a^2, equivalently |c|/|a|=1/sqrt(2). Both directions follow because
S^2 is nonzero. At a=0 the signed ratio is undefined; the result concerns
signed roots and does not assert the same formula for mixed-sign physical masses.

The independent program `examples/koide_exact_audit.rs` checks each Fourier
eigenvector equation and expands the quadratic coefficients exactly over
Z[sqrt(3),i], without importing the production circulant implementation.
It also derives N independently from tr(M^2). The six coefficients of
3N-2S^2 in (a^2,b^2,d^2,ab,ad,bd) are (-9,18,18,0,0,0). Changing one
eigenvalue coefficient triggers five Fourier and three moment mismatches;
the negative-a threshold point (-2,1,1) and an off-threshold control give
zero and -18 respectively. Two separately launched processes re-derived and
agreed on the records for claims 1a and 1c. The normal `verify` audit manifest
does not include this standalone check. These identities are algebraic; they
do not establish a dynamical origin for the Koide condition.

```text
cargo test --target x86_64-pc-windows-gnu --example koide_exact_audit
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_exact_audit
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_exact_audit
```

## Conditional positive-root hierarchy fit

For ordered positive roots, fix the middle root to 1 and let the first be
u=1/t, where t=sqrt(m_mu/m_e) >= 1. Imposing Q=2/3 makes the third root

    w = 2(1+u) + sqrt(3(1+4u+u^2)).

The minus quadratic root is below the middle root for t >= 1 and is excluded
by the ordering. The normalized product for roots summing to 3 is
p=27uw/(1+u+w)^3. This condition yields the familiar conditional Koide
comparison of the tau mass; it is not fixed by circulant symmetry alone.

The previous implementation searched only p in [1e-9, 0.207], excluding
valid ratios near t=1 and very large ratios; it also deduplicated a repeated
root and could accept NaN as a fit input. The solver now accepts finite t>=1,
including t=1, rejects nonfinite or unordered inputs, and computes the
conditional ratios directly without an ill-conditioned product round trip.
For p-to-roots reconstruction it uses trigonometric roots and Vieta's product
for the smallest root. Values extremely close to the double-root endpoint
remain limited by floating-point precision in p; unrepresentable ratios return
NaN. Unit tests compare the hierarchy result against the independent Koide
quadratic and check the boundary, wide ranges and invalid inputs.
`examples/koide_hierarchy_domain.rs` compares both routes at t=1, 1.001,
14.377, 10^5 and 10^100; two separate processes produced identical output.
These are numerical checks of selected inputs, not an independent proof over
the entire domain. Run `cargo run --example koide_hierarchy_domain` twice;
add `--target x86_64-pc-windows-gnu` on the project's GNU Windows setup.

## Matrix-level interpretation

Let V be the fixed unitary Fourier eigenvector matrix and let m_i be three
positive mass inputs. Define the Hermitian square-root matrix B_s and the
unitary sign map R_s for signs s_i in {-1,+1} by

    B_s = V diag(s_i sqrt(m_i)) V^dagger,
    R_s = V diag(s_i) V^dagger.

Then R_s^dagger R_s=I, B_s=R_s B_+, and every B_s has the same square
H=V diag(m_i) V^dagger. This is equality of the full matrix in the same
chosen basis, not merely equality of its eigenvalues. If a model assigns H as
its mass operator and depends on the auxiliary B only through H, these sign
choices cannot be distinguished within that model. This conditional statement
does not establish that H is the Standard Model Yukawa matrix, or that a UV
model has no other interaction depending on B.

For three distinct positive eigenvalues, these eight matrices exhaust the
Hermitian square roots of this fixed H: any Hermitian B with B^2=H commutes
with H, so it preserves each one-dimensional eigenspace and acts on it by
either +sqrt(m_i) or -sqrt(m_i). This argument depends on a fixed eigenbasis
and nondegenerate positive eigenvalues. With degeneracies, additional Hermitian
roots can mix vectors within a degenerate eigenspace; a zero eigenvalue also
removes its independent sign choice. The following finite calculations do not
independently establish the general algebraic argument.

`examples/koide_root_operator.rs` constructs B from the fitted circulant
entries and constructs R separately from Fourier projectors, then multiplies
the complex 3x3 matrices. On both the exact toy spectrum and the frozen pole
inputs it checks all eight choices. For the pole inputs, the maximum elementwise
differences are 2.3e-13 for B_s^2-H, 2.5e-14 for R_s B_+-B_s, and
4.8e-16 for R_s^dagger R_s-I. The changed-root and wrong-sign-map controls
produce nonzero differences. Two separate processes give identical output;
both execute the same code, so this demonstrates reproducibility rather than
an independent proof. The mass-operator conclusion holds only under the stated
identification H=B^2.

```text
cargo test --target x86_64-pc-windows-gnu --example koide_root_operator
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_root_operator
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_root_operator
```

## Candidate general derivation

For real signed roots lambda_i, let S=sum(lambda_i), A=sum(|lambda_i|), and
N=sum(lambda_i^2). For a Hermitian three-by-three circulant with diagonal a
and off-diagonal magnitude |c|, direct trace and squared-trace evaluation gives
S=3a and N=3a^2+6|c|^2. When S is nonzero and Q_phys=N/A^2,

    (|c|/|a|)^2 = (3 Q_phys (A/S)^2 - 1)/2.

At Q_phys=2/3 this becomes (A/S)^2-1/2. If the nonzero roots all share
one sign, A=|S| and |c|/|a|=1/sqrt(2). If both signs occur, A>|S|,
so the ratio is strictly larger. Zeros do not count as either sign.
The converse also follows within the Q_phys=2/3 slice. The numerical
checks below do not constitute an independent universal proof of this
physical-branch derivation; the signed-root claims are addressed separately above.

The S=0 case is not an omitted Q_phys=2/3 branch for three real roots:
unless all roots vanish, one sign group contains a single root of magnitude
t, and the other magnitudes p,q satisfy p+q=t. Hence
Q_phys=(t^2+p^2+q^2)/(4t^2) <= 1/2. The all-zero spectrum has undefined Q.

## Fixed-ratio phase range

As a separate question, fix |c|/|a|=1/sqrt(2), with a nonzero. Overall
rescaling and simultaneous sign reversal leave Q_phys unchanged; choose a=1
and nonnegative c. The roots are

    lambda_k = 1 + sqrt(2) cos(delta + 2 pi k/3), k=0,1,2.

Their sum is 3 and their squared sum is 6. A root is negative precisely
when its cosine argument lies in (3 pi/4, 5 pi/4) modulo 2 pi. The three
such phase intervals have width pi/2 and centers 2 pi/3 apart, so they do
not overlap: at most one root is negative. Their total length is 3 pi/2;
the remaining positive-root intervals have total length pi/2. The six
zero-root endpoints have measure zero and Q_phys=2/3.

If u is the magnitude of the negative root, or zero if none is negative,
the sum of absolute roots is 3+2u. Since 0 <= u <= sqrt(2)-1,

    Q_phys = 6/(3+2u)^2,
    6/(1+2 sqrt(2))^2 <= Q_phys <= 2/3.

The lower endpoint is 0.409364785776443, attained when one cosine is -1;
the upper endpoint holds throughout the nonnegative-root region. Continuity
gives every value between them. Thus the fixed signed ratio is insufficient
for physical Q=2/3 unless the roots are of one sign. These algebraic steps
are a candidate derivation; the finite scan below is not a universal proof.

The fraction 3/4 for mixed signs is a fraction of phase-circle length. It is
a probability only under an explicitly chosen uniform phase distribution;
the model here does not supply such a distribution. It is not a statistical
significance or a new measurement.

## Charged-lepton input sensitivity

The prior example used a constructed exact spectrum. For a more direct test,
use the project's frozen electron, muon and tau masses (in MeV):
0.51099895 +/- 0.00000000015, 105.6583755 +/- 0.0000023, and
1776.93 +/- 0.09. These are the values in the
[2025 PDG lepton summary](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf),
not a claim that they are the latest available measurements.

Fix the tau-root sign positive and enumerate all signs for the electron and
muon roots. The omitted four assignments are their global sign reversals,
which give the same |c|/|a|. The diagnostic fits all eight, compares the
two members of each pair and reconstructs their signed roots. It repeats this
at the eight corners obtained by moving each mass by its quoted uncertainty.

| Signs (electron, muon, tau) | Central ratio | Minimum and maximum at the eight corners |
| --- | ---: | ---: |
| + + + | 0.707104444281 | 0.707099052815 to 0.707109835422 |
| - + + | 0.745686626261 | 0.745682013490 to 0.745691238760 |
| + - + | 1.469544741611 | 1.469528700458 to 1.469560784250 |
| - - + | 1.552164455828 | 1.552145025773 to 1.552183887730 |

For these inputs the positive branch's corner interval contains 1/sqrt(2),
whereas all sampled mixed-sign corner values exceed it by more than 0.03.
The ratios are branch-dependent even though physical Q is the same for every
sign assignment at a given mass point. The largest reconstruction residual
at the tested points is 2.5e-14 in square-root MeV units; the direct fit and
the independent trace formula agree within 4.5e-16. Two separate processes
produced identical output. These corner values are a sensitivity check, not
a proven bound over the entire continuous box or a confidence interval;
correlations and input model uncertainties are not analyzed. The comparison
does not discriminate physically between branches without sign-sensitive
observables or a dynamics that selects one.

## Local running of the signed ratios

The corrected running audit in `src/rg_crosscheck.rs` uses positive square
roots. To test branch dependence without replacing that result, use its
diagonal one-loop equations and the same initial running masses at
M_Z=91.1876 GeV: (0.00048307, 0.101766, 1.72856) GeV, with
y_i=sqrt(2)m_i/246 GeV. These are running inputs, not the pole masses in the
previous section. The independent variable is t=ln(mu/GeV).

The lepton equation in this truncation has dy_i/dt=y_i(A+1.5 y_i^2)/(16 pi^2), with A common
to all three generations at each scale. A more general one-loop matrix
equation includes neutrino Yukawa terms, omitted here; see
[Xing and Zhou, 2018](https://doi.org/10.1088/1674-1137/42/10/103105).
For x_i=s_i sqrt(y_i), S=sum x_i,
N=sum y_i and r=|c|/|a|=sqrt((3N/S^2-1)/2), differentiation gives

    dr/dt = 3/(4r) [N'/S^2 - 2 N S'/S^3],
    N' = 2 k sum(y_i^3), S' = k sum(x_i y_i^2), k=3/(64 pi^2).

The common A contribution cancels from this local rate. These expressions
require S != 0 and r > 0; all listed inputs satisfy both. For tau sign fixed
positive, and with globally reversed signs giving the same r and rate:

| Signs (electron, muon, tau) | r at M_Z | dr/d ln(mu/GeV) at M_Z |
| --- | ---: | ---: |
| + + + | 0.708333248746 | +9.9236563e-8 |
| - + + | 0.746405690516 | +8.4984763e-8 |
| + - + | 1.466773537005 | -2.9369679e-7 |
| - - + | 1.547969675616 | -3.5511324e-7 |

`examples/koide_rg_branches.rs` compares the moment derivative with centered
finite differences of independently stepped lepton equations. It uses both
A=0 and A=0.7, held constant for each tiny local step, as a control for
common-term cancellation; both reproduce the analytic rates within 5e-13.
All rows have the same physical Q=0.667823994186 at the input. Two separate
processes produce identical results. The different rates, including their
opposite signs, describe alternative auxiliary square-root parameters for the
same local mass evolution. They are not separate observed RG flows.

This is a local calculation, not a scan to high scale or a proof that the
rate keeps its sign. It inherits the project's diagonal top/bottom-truncated
one-loop model and omits lighter quark Yukawas, flavor mixing, thresholds and
higher-loop corrections. It neither supersedes the independently audited
positive-branch finite-scale drift in claim 4b nor supplies a new mass
prediction or a physical mechanism that selects a sign branch.

```text
cargo test --target x86_64-pc-windows-gnu --example koide_rg_branches
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_rg_branches
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_rg_branches
```

## Sampled running to the high-scale endpoint

To test whether the local sign pattern persists on the existing numerical
trajectory, `examples/koide_rg_full_branches.rs` samples the same corrected
log-state RK4 integrator in `src/rg_crosscheck.rs`, with the same inputs and
endpoint 10^16 GeV. One shared set of positive Yukawas supplies every sign
branch. The integration uses 1,600 steps, including both endpoints; an
800-step calculation checks refinement.

| Signs (electron, muon, tau) | Start r | End r | End minus start |
| --- | ---: | ---: | ---: |
| + + + | 0.708333248746 | 0.708336551745 | +3.3029982e-6 |
| - + + | 0.746405690516 | 0.746408519157 | +2.8286413e-6 |
| + - + | 1.466773537005 | 1.466763761672 | -9.7753329e-6 |
| - - + | 1.547969675616 | 1.547957856122 | -1.1819494e-5 |

The local derivative evaluated at all 1,601 grid points is positive for the
first two branches and negative for the other two. The minimum |S|/sum|x|
on this grid is 0.588, so none of the sampled branch ratios is close to its
zero-trace singularity. The largest change in an endpoint drift between 800
and 1,600 steps is 1.8e-15. The positive-branch drift and physical Q drift
(+3.1195052e-6) reproduce the prior audit; this is a regression comparison,
not an independent integration, because it reuses that audit's integrator.
Two separately launched processes give identical output.

These signs are checked on a finite grid, not proved between samples, and the
small refinement difference is not an error bound for omitted physics. The
same diagonal one-loop truncation and sign-observability caveats above apply;
no independent running mass spectrum or physical branch is inferred.

```text
cargo test --target x86_64-pc-windows-gnu --example koide_rg_full_branches
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_rg_full_branches
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_rg_full_branches
```

## Numerical check and controls

The exact positive roots (1, 2, 6+sqrt(39)) satisfy Q_phys=2/3 because
the third root solves x^2-12x-3=0. `examples/koide_sign_branches.rs`
fits all eight independent sign assignments to a circulant, reconstructs
the roots, and compares the fitted ratio with the trace formula above.
Two separate processes produced identical complete output. Both same-sign
choices gave |c|/|a|=0.707106781186548. The six mixed-sign choices gave
three sign-paired values: 0.908186061078642, 1.156702067890266 and
1.489697848472550. The largest reconstruction residual was 5.8e-15.
The example tests a zero-trace control and a perturbed non-Koide spectrum.
At fixed |c|/|a|=1/sqrt(2), it also evaluates 12,000 evenly spaced phase
midpoints: 9,000 have mixed signs, and the sampled Q range is
0.409364806505157 to 0.666666666666667. Direct root-based Q and the
negative-root formula differ by at most 8.9e-16 on this grid; separately
evaluated extremum and zero-root boundary give 0.409364785776443 and 2/3.
Two separate processes produced identical complete output, but they execute
the same code and share the root inputs; this is reproducibility evidence.

Reproduce on a Windows host with the GNU target (omit `--target` where the
default Rust target works):

```text
cargo test --target x86_64-pc-windows-gnu --example koide_sign_branches
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_sign_branches
cargo run --quiet --target x86_64-pc-windows-gnu --example koide_sign_branches
```

These runs test one deliberately chosen physical spectrum and its eight sign
assignments. The fitted ratio and the trace formula are different calculations,
but they share the input roots and run in the same program; process agreement
is reproducibility evidence, not independent experimental evidence. Neither
the signed eigenvalues nor the distinct matrices are claimed to be separately
observable in a physical model. A model must specify a physical sign-sensitive
coupling before these branches can be experimentally distinguished.
