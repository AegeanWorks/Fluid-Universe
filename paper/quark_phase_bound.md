<!-- coderabbit-ai-generated:v1 -->

# A continuous phase bound for the quark texture

The [joint phase scan](quark_texture_joint.md) checked a finite grid
at three fixed mass points. At each point, the texture writes the
mixing amplitudes as sums of the same three unit phases:

    Vub = Σ ub_i z_i,    Vcb = Σ cb_i z_i,    |z_i| = 1.

For any real number alpha, the triangle inequality gives

    |Vub| ≤ |alpha| |Vcb| + Σ |ub_i − alpha cb_i|.

Choose alpha as one of the three ratios ub_i/cb_i; each ratio is fixed
by the masses and cancels one term. Report the smallest of these three
valid upper bounds, conditional on |Vcb| ≤ 0.0432. The latter is the
upper edge of the exploratory V_cb window in the preceding scan. The
V_ub exploratory window starts at 0.00294.

| Charm / strange shifts | Conditional upper bound on V_ub | Below V_ub window? |
|---|---:|---|
| 0% / 0% | 0.00249432 | true |
| 28.75% / -28.75% | 0.00210333 | true |
| 30% / -30% | 0.00208809 | true |

At all three tested mass points, the bound is below the V_ub window.
Consequently no choice of continuous phases can place both entries
inside those two exploratory windows for these fixed inputs, subject
to ordinary floating-point evaluation of the texture coefficients.
The gaps are much larger than rounding at the printed precision. The
bound does not test all other mass shifts or different textures; the
windows are not experimental confidence intervals.

Run: cargo run --locked --example quark_texture_prediction -- analytic-bound

The [CSV](../results/quark_phase_bound.csv) includes alpha and the
cancelled term. A phase grid independently checks the inequality.
