<!-- coderabbit-ai-generated:v1 -->

# Quark texture exclusion over the continuous stress box

The [fixed-mass phase bound](quark_phase_bound.md) excluded simultaneous
agreement with the two exploratory mixing windows at three choices of
mass inputs. Here the charm and strange masses each vary continuously
from 50% to 150% of their recorded values. The other four masses,
texture zeros and windows are held fixed.

Partition the two mass axes into equal dyadic intervals. For each
closed rectangle, use outward-rounded binary64 interval operations to
enclose the mass-texture eigenvectors and their mixing coefficients.
The recorded decimal masses and window edges are enclosed around
their binary64 representations. The sign branch with the largest
eigenvalue positive has C > 0 throughout the box. A² requires an odd
number of negative light eigenvalues. The first-negative branch has
B² < 0 because the three signed pairwise sums are positive. This
leaves the middle-negative branch used in the calculation.

On each rectangle, the triangle inequalities either exclude its
entire V_cb interval from [0.0412, 0.0432], or bound V_ub conditional
on V_cb lying inside that window. For the latter test choose one
fixed alpha for the rectangle and enclose

    |alpha| 0.0432 + Σ |ub_i − alpha cb_i|.

Any real alpha is valid; a midpoint coefficient ratio only chooses
the value and is not used as an enclosure. If the bound lies below
0.00294, the rectangle cannot contain a joint hit.

| Tiles per axis | Excluded by V_cb | Excluded by conditional V_ub | Unresolved |
|---:|---:|---:|---:|
| 64 | 3183 | 894 | 19 |
| 128 | 13500 | 2880 | 4 |
| 256 | 55511 | 10025 | 0 |

On the final partition, every closed rectangle is excluded by one
of the two checks. The largest conditional bound among rectangles
surviving the first check is less than 0.002842. This excludes
simultaneous agreement with the two *exploratory* windows at every
mass and phase in this specific stress box, for this specified
texture and the other fixed masses. It does not test other textures
or mass ranges; the windows are not experimental confidence intervals.

Run: cargo run --locked --example quark_texture_prediction -- stress-box

The [CSV](../results/quark_stress_box.csv) gives the partition counts.
Focused tests check interval eigenvector enclosure against the
original numerical reconstruction at the rectangle edges.
