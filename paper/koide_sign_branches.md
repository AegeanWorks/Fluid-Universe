# Physical Koide relation and signed circulant branches

## Question and scope

Does physical Q=2/3 require the signed circulant condition |c|/|a|=1/sqrt(2)
when eigenvalues have mixed signs? Physical masses are m_i=lambda_i^2, so changing
any eigenvalue sign leaves all masses and Q unchanged. This is a parametrization
test, not a new mass prediction or a dynamical explanation of Koide's relation.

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
derivation, so they do not change the status of claims 1a or 1c.

The S=0 case is not an omitted Q_phys=2/3 branch for three real roots:
unless all roots vanish, one sign group contains a single root of magnitude
t, and the other magnitudes p,q satisfy p+q=t. Hence
Q_phys=(t^2+p^2+q^2)/(4t^2) <= 1/2. The all-zero spectrum has undefined Q.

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
