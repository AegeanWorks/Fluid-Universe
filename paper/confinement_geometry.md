# Does confining geometry supply the Koide ratio?

**Question.** A confined field's rest energy is geometric: the Cornell potential
`V(r) = -A/r + sigma*r` has a dimensionless confinement strength
`lambda = sigma/A^2`, so the natural question is whether that geometry also
supplies the Koide ratio `Q = 2/3` parameter-free.

**Simulation.** Solve the radial Schrodinger equation on `[0,24]` (N=50,
hbar=m=1) for the three lowest s-wave levels, shift the lowest to zero and form
`Q = sum m / (sum sqrt m)^2`. Scan `lambda = 0..4` (`cargo run -- simulate
confinescan`). The N=60 checks give `Q(lambda=0)=0.500967` (Coulomb) and
`Q(lambda=1)=0.508583` (confined).

**Result.** `Q` rises monotonically from 0.50099 at `lambda=0` to 0.50902 at
`lambda=4`; at `lambda=1` it is 0.50852 (N=50). It stays near `1/2`, the
equal-spacing value, and never approaches `2/3`. Data:
`results/confinement_scan.csv`.

**Verdict.** The Cornell confinement geometry supplies a mass **scale** but not
the Koide **ratio**: the parameter-free `Q=2/3` premise is falsified over the
scanned range. This is consistent with the earlier result that the
Z3/circulant structure does not force `Q=2/3` (claim 1b). Only the three lowest
s-wave levels of one potential family are tested; other potentials, the full
angular spectrum and a genuinely light-like confinement remain open.

**Power-law scan.** Generalizing to `V=-A/r+lambda*r^p` (`p=0.5..4` in 0.25
steps, `lambda=0.01..100`, N=50) gives `Q` from 0.501 to **0.577** (maximum at
`p=4, lambda=100`). `Q` increases monotonically with both `p` and `lambda` but
stays below `2/3` across the scanned range. The trend is consistent with a
stiffer confinement pushing `Q` upward; whether it reaches `2/3` at larger `p`
is the next test, with a convergence check (N=100, larger `r_max`) because the
stiff-potential wavefunction narrows near the origin. Data:
`results/confinement_power_scan.csv`.
