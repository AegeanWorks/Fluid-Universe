# Programme status: what the simulation corpus establishes (2026-12-12)

## The corpus

116 claims: **22 PROVEN, 27 FALSIFIED, 56 NUMERIC, 10 UNVERIFIED, 1
RETRACTED**. The proven items are exact algebra and kinematics (Koide
identities, Derrick scaling, the Madelung dictionary, acoustic horizons); the
falsified items are attempts to derive mass ratios or a unified dynamics.

## The two-tier picture

1. **Scale sector** (geometric/dynamical): Derrick `E2 ~ lambda`, `E4 ~ 1/lambda`,
   `V ~ lambda^3`; the confinement level spacing; the ordering time `tau_ord`.
2. **Ratio sector** (algebraic): the circulant `Q = 1/3 + 2r^2/3`; only the
   charged leptons sit at `r = 1/sqrt2` (`Q=2/3`).

## What the field simulations closed (the Z3 sector)

- The corrected generator and bins give a **Z3-symmetric** state **early**: vacua
  `1/3` to 0.6% (the old 8% excess was the generator's azimuth bias, ADR-318).
  The recorded quench is **fully periodic** after ADR-342 fixed the driver mode.
  The three vacua are **exactly degenerate**: the 48-seed initial condition is
  unbiased (mean deltas `+0.00006/+0.00002/-0.00008`, all under 0.6 sigma) and the
  solver is exactly Z3-covariant (a +120 deg rotated continuation reproduces the
  rotation of the original to 1e-14, with bins mapping as `rot=(f2,f0,f1)`;
  ADR-342). No vacuum can be preferred, so the late-time fractions redistribute
  as seed-specific fluctuations: the clean seed-1 run reads
  `0.3460/0.3368/0.3171` at t=72 (deltas `+0.0127/+0.0035/-0.0162`), and the
  contaminated seed-1 reading `0.3430/0.3383/0.3186` is superseded (ADR-343).
  Two seeds agreeing in ordering has probability 1/6 under the permutation
  symmetry, so **"seed-independent direction" (ADR-341) is retracted** as a
  two-sample coincidence. The texture phase does not rotate (`theta < 1.4e-4`
  rad), so the redistribution is domain conversion. Local sub-volumes are not
  reliable samples (32^3 spread `+-0.02`). **Seed 3 (ADR-350)** clean to t=36
  repeats seed 1's ordering (`wvac = 0.3444/0.3283/0.3273`, vac0 high, vac2
  low; `Z3w = 0.93255`), the 1/6 coincidence branch; the likely seed is the
  initial condition's tiny `d0 > 0, d1 < 0` (shared by seeds 1-3), amplified
  5-18x. Seed 4 has the opposite initial sign (`d0 = -1.5e-3`). **Seed-4
  result (ADR-351):** vac0 came out LOW (`0.3278/0.3408/0.3313`,
  `d = -0.0055/+0.0075/-0.0020`), the reverse of seeds 1/3, confirming the
  initial-sign memory and falsifying the additive common-drift model; the
  amplification is nonlinear (d0 ratio 18.1/5.3/3.6) and `Z3w(36) = 0.93213`
  stays universal.
- The quench orders on two clocks and **converges**: a clean periodic re-run
  (ADR-343) gives `Z3w` `0.366` (t=1.8) -> `0.8318` (12.0) -> `0.91871` (30.0)
  -> `0.95094` (48.0) -> **`0.97125` (72.0)**. Late-window single-exponential
  fits give `A = 0.9820 / 0.9856 / 0.9843` for `t>=18 / 30 / 48` with
  `tau = 24.3 / 27.3 / 25.7` (RMS 6e-4 to 4e-5), stable to `+-0.002`, so
  **`A = 0.985 +- 0.002`, `tau = 26 +- 2`**; the full-window two-exponential
  form gives `A=0.9813`, `tau_f=3.20`, `tau_s=24.0` at RMS `7e-4`. The wall
  keeps decaying (`0.6445 -> 0.5908` over t=3..72), so the texture is frozen
  only relative to the phase clock. **Pre-registered forward test passed**
  (ADR-344): five points from t=78 to t=99.9 land within `+0.0007` of the
  prediction, with `Z3w(99.9) = 0.98111` against `0.9804`. **Second test at
  t=120 met at the edge** (ADR-347): `Z3w(120) = 0.98479` against the
  pre-registered `0.983 +- 0.002`, the four residuals all positive (+0.0009 to
  +0.0017). The refit
  on t<=120 pushes the late-window `A` again (0.9860/0.9873/0.9880/0.9894 for
  t>=18/30/48/72), so `A = 0.986` is withdrawn: the tail is slower than an
  exponential at the few-1e-3 level and `A > 0.989`, with stretched/algebraic
  forms pointing at 0.99-0.995. The late Hopf twist peaks at `+33.13` (t=90)
  and falls to `+23.10` (t=120). **Tail-form test at t=150 (ADR-348): the
  single exponential is rejected.** `Z3w(150) = 0.988127`; the lower
  single-exponential windows miss by +0.0014 to +0.0028, while
  stretched(0.9878) and algebraic(0.9884) land on it. Refit on t<=150: the
  algebraic form gives `A=0.9972/0.9961/0.9972` for t>=48/72/100 (`p~1.44`)
  - the most stable asymptote - with `Z3w = 0.997 - 12.5/t^1.445`, limit in
  `0.993-1.0`. Wall `0.5774`, vacua `0.3555/0.3335/0.3110`, energy `3808.4`,
  Hopf twist `11.07` at t=150. **Second swarm audit (ADR-349)** confirmed the
  non-exponential tail and the exponential energy decay (`E_inf~3300`,
  `tau~39.5`), killed a Hopf plateau at `H~22` (`H(150)=11.07`, twist decays to
  zero `tau~68`), and corrected the wall slope to ~2e-4/unit.
- **Third swarm audit (ADR-352, 20 agents).** Tail: stretched and algebraic
  tied, exp rejected; asymptote `A = 0.995 +- 0.003`; `Z3w(180) ~ 0.990`,
  `Z3w(200) ~ 0.9908` (exp 0.9889). Wall nearly at its plateau (stretched
  `A = 0.5779`, `tau = 49.9`, `beta = 1.36`). Hopf decay accelerating
  (stretched `40 exp(-(t/144)^3.41)`; finite-time extinction candidate
  `t ~ 163`; H(180)=5+-5). Four clocks (tau_E~38, tau_Z~46-81, tau_H~68) and
  a 1-D slow manifold in (E, wall, Z3w) with `E-3300 ~ (1-Z3w)^2.07`; the
  analytic seed is exponential (`tau~1.5`). DH-3 independent recompute
  matches ADR-337; the cross-term is required but the multiplicative
  constraint is not proven. DH-4 conditional `g_wall < ~2.1e-3` (wall
  variant) from the DH-3 residual only. **Microstructure audit (ADR-353, run
  directly because the free pools were exhausted):** the clean quench is a
  **staggered** texture - rho autocorrelation ~0 at r=1 but +0.76 at r=2, 52%
  of sites |nz|>0.8; the potential vanishes at the poles as well as the planar
  vacua; each label is one percolating network (0.277/0.260/0.243) plus small
  pieces; the 0.577 label wall is half genuine vacuum mismatch (P=0.50 among
  rho>0.7 sites) and half low-rho phase noise (0.63); xi = 5.7->7.8 cells
  (t=36->150); the spectral Hopf port matches the driver table exactly. The
  ADR text repair for the
  PowerShell-escape corruption of ADRs 331-350 is in the CHANGELOG.
- **Fourth swarm wave and toy (ADR-354/355, 2026-12-16).** The continuous rho2 toy
  reproduces the slow tail and Z3w/wall decoupling but not the frozen wall
  (ADR-354). The second wave on the new free providers added: Hopf numpy port exact,
  finite-time extinction candidate `tc=159-163`; tail algebraic on t>=72
  (`A=0.9961(15)`, `p=1.543`, envelope `A=0.995+-0.003`, `Z3w(180)=0.9899-0.9902`);
  frozen three-network mosaic (giant domains constant ~26-27%, `xi_1e` 4.99->10.88,
  C(2) 0.33->0.52, no vortices); ODE `p=1.66-1.81`; seeds 3/4 Z3w identical to
  <6e-4; N=128 t=36 not recommended; tanh drift map predicts seed 5; theta(0) phase
  claim rejected; DH-3 precision dominated by input masses (`Q_nu`); one-parameter
  CKM fix fails (ADR-355).
- **t=165/180 extension (ADR-356).** H(165)=+4.252, H(180)=-2.069: the Hopf twist
  crosses zero at t=174.85 and drifts negative linearly (-0.433/unit t after
  t~156), falsifying all four t>=90 decay fits (exp 9.2, stretched 4.7, logistic
  5.6, finite-time 0 predicted at t=180). `Z3w(180)=0.990038` hits the
  stretched/algebraic envelope; wall 0.5762, E=3291.3 (below the 3300 estimate),
  vacua 0.3586/0.3313/0.3101.
- **Swarm5 on the reset free pools (ADR-357, 2026-12-17).** The Hopf twist is a
  linear drift through zero after t~156 (slope -0.433/unit, RMS 0.065), carried by
  low-k shells (m=4 +11.08->+2.09), not an oscillation; (Z3w, H) is a 2-D
  overdamped slow manifold (eigs -0.033/-0.005). Tail refit with t=180: algebraic
  wins t>=72 (`A=0.99594`, `p=1.5595`), `Z3w(200)=0.9908-0.9911`,
  `Z3w(300)=0.9927-0.9933`. E crossed below the 3300 estimate (exp-plateau
  A=3006; 1/E gamma falls 1.54e-6 -> 1.38e-6; E ~ (1-Z3w)^0.77), wall below
  the 0.5779 plateau (late plateau ~0.5752). Drift is linear
  (`d0=0.0044+1.18e-4 t`; the tanh map is refuted). Microstructure at t=180:
  sharpening at ~2/3 rate (`<cos3phi> 0.9313`, `1-Z3w=0.00996`), `xi_1e`
  stalled 10.93, giant domains 0.741; the wall drop 150->180 is discrete label
  flips of polar sites (13805 sites, rho mean 0.185). nz spectator is slow and
  decoupled from H. DH-3 is conditional on `Q_nu` (determines `r_nu=0.6117`).
- **t=210 extension (ADR-358).** `H(210) = -19.5897`: the negative branch continues and
  accelerates (dH/dt -0.38 at 180-183 -> -0.75 at 204-207), hitting the coarse
  pre-registered region H<-12 but missing the linear prediction -15.2 by 4.4 (28-sigma).
  `Z3w(210)=0.991424` and `d0(210)=0.02917` hit; `wall(210)=0.5760` (decline nearly
  stalled); `E(210)=2932.2` favours the 1/E law (pred 2849) with gamma still falling
  (1.23e-6). Next decisive point t=240 (cosine trough ~-31 vs quadratic -41 to -45).
- **Swarm6 (ADR-359, 2026-12-17).** H is seed-specific (H(36)=+0.41/-2.03/+7.73 for
  seeds 1/3/4 while Z3w agrees to 4.2e-4); psi=3phi clock vortices carry the annealing
  1-Z3w defect (18086 -> 1984 +/- pairs, density/(1-Z3w) 0.51-0.68, 97% paired by
  t=180); u=1-cos3phi is uncorrelated per site (nn corr 0.007); mu=20,
  tau0=1/sqrt(2mu)=41.45 vs E tau 43.1; m=4 reverses via 20 sign-flips and negative
  deepening, not amplitude drain; local helicity (cancelling +-800 to net 10) flips
  in the bulk planar pattern, not at defects; analytic seed H=+1.0 vs quench -5.6;
  the m=1 fundamental (S1 -2.43 at 180 -> -14.33 at 210) drives the post-180
  acceleration; CKM rotation spurions are parametrizations only.
- **Swarm7 and t=240/t=270 (ADR-360, 2026-12-17).** The Hopf twist is a bounded
  excursion: peak +33.13 (t=90), zero 174.85, slope max -0.7473 (204-207), floor
  -29.0290 at t=245.4 (chunk 818), rebound to -24.7940 at t=270 (slope +0.336).
  All pre-registered floor/linear extrapolations missed the rebound (best H(240)
  forecast: Riccati t>=180 -28.5, err +0.26). S1 saturates at -22.8 (no
  reversal); S2 rises to +14.2 and carries the rebound; m=1 is a 1/k²-weighted
  alignment mode (B² grows only +8%; 6 axis modes flip sign); N=128 at L=10
  cannot test it (L=20 needed). H not slaved to E/Z3w/wall (2-D linear closure
  falsified, -37.1 at 270). Wall rose back to 0.5779 at 270 (min 0.57595);
  clock-vortex pairs stalled ~1470 then fell to 1348; Z3w(270)=0.99283,
  E(270)=2489.2, d0(270)=0.03517 hit; gamma 0.985e-6.
- **Swarm8 and t=300 (ADR-361, 2026-12-17).** The rebound continues and decelerates:
  H(300) = -14.6246 (from the floor -29.029 at 245.4); slopes +0.384..+0.395
  (270-288) then +0.347, +0.283, +0.223, +0.193 (297-300). Pre-registered linear
  267-270 extrapolation -14.66 (err -0.04) and member 08 weighted -14.503 hit;
  quadratic -6.92, cosine -20.18, Hopf normal form -24.5 missed. Shells: S2=+22.98
  exceeds |S1|=21.33; S1 recovered slightly; S4/S6 recover; S30+ -0.36; m=1 axis
  phases static, amplitudes +6%. Gradient flow is explicit Euler descent -> no
  limit cycle; transient nonlocal alignment functional. Microstructure: Z3w 0.993414,
  wall 0.57811, cos3phi 0.9475, rho 0.5367, |nz|>0.8 0.5578, xi 12.94, psi pairs
  1033 (annihilation restarted); E(300)=2318.6 hits 1/E (2318.9); gamma ~0.985e-6.
- **Swarm9 and t=330 (ADR-362, 2026-12-17/18).** The slope dip at 294-300 (+0.19)
  was transient; the rebound re-accelerated (slope +0.30..+0.32 at 324-330) and
  H(330) = -6.6334 with still no crest. Pre-registered slope-hold region [-12,-7]
  hit at the edge; best number linear 288-300 -6.80 (err -0.17); the slope-fade
  crest class [-17,-13] is missed. Shells at 330: S2=+29.36 (largest, still
  growing) and S6=-0.10 drive the rise; S1 plateau ~-21.5; S4/S5 recovering.
  Zero crossing projected t~348-356 (linear 355.7, quadratic 347.7, cubic 349.5,
  dcos48 344.3). Microstructure: Z3w 0.99393, wall 0.57763, cos3phi 0.9493,
  rho 0.5326, |nz|>0.8 0.5629, xi 12.96, psi pairs 1069 (up from 1033).
  E(330)=2169.6 hits 1/E (2168.5); gamma plateau ~0.987e-6; tail refits low by
  2-3e-4.
- **t=360, seed 5 and swarm10 (ADR-363, 2026-12-18).** H(360) = -1.9140: the zero
  crossing is delayed past 360. Slopes +0.265 (330-333) .. +0.068 (354-357) then
  +0.149 (357-360); the slope is modulated (dips at 297-300 and 354-357). Pre-registered
  delayed region [-5,+1] hit; crossing forecasts missed; quadratic t>=270 -2.61 best.
  Shells at 360: S2=+34.56 (largest, rising), S6=+0.90, low1-6=+0.60 (positive);
  S4=-12.57. E(360)=2045.4 (+7.3), Z3w 0.994314, wall 0.5772 (easing), d0(360)=0.04137
  (drift deceleration significant: quadratic t-stat -8.89, AIC winner; d0(500)~0.053).
  Seed 5: d(36)=(+0.01407,-0.02193,+0.00787) at the saturating band edge (tanh +0.0117);
  ratio 8.71 fits positive-d0 saturation order 18.2/8.7/5.3; d2 sign flips; H(36)=+1.092
  with a completely different early trajectory from seed 1 while Z3w/wall/E match to
  3e-5..2.6e-4 - H seed-specific, backbone seed-universal.
- **t=390, seed-3 extension and swarm11 (ADR-364, 2026-12-18).** The Hopf twist
  crossed zero at t=367.53 and reached H(390)=+8.0826 with an accelerating slope
  (+0.43 at 372-375, then +0.32..0.35); the crossing class [+1,+6] was exceeded
  (region >+6 hit); long-window linear fits t>=300/312/318 were closest. Shells
  360->390: S2 +34.56 -> +40.02 (rate stabilized 0.173->0.182, no saturation),
  S3 +11.12, S5 +1.51, S1 +0.84 recovery, S6 +1.71, S4 -13.31 deepening.
  Seed-3 extension: H(36)=-2.03 -> zero 39.60 -> H(66)=+24.573 (seed 1 at 66:
  +9.29) - the big positive swing is generic, earlier/steeper in seed 3; Z3w/E
  match seed 1 to ~1e-5/0.2%, wall -0.0035. Aux: Z3w 0.994670 (+2.8e-4 above
  tail refits; 05's 0.9946 hit), E 1937.12 (+11.5; gamma 9.09e-7), wall 0.57830
  (rising; 06's 0.5760 missed), d0 0.04277 (drift deceleration continues).
- **t=420, seed-3 peak and swarm12 (ADR-365, 2026-12-18).** H(420) = +18.483,
  still rising steadily (slope ~+0.34-0.38 through 390-420, no crest); pre-registered
  [+10,+20] region and the linear forecasts t>=360/375/381 hit; dcos and the seed-1
  lobe analogy missed. Shells at 420: S1 -18.288 (recovering from -21.106), S2 +44.622
  (rate slowing 0.19->0.15), S3 +13.933, S4 -15.267, S5 -6.294. Seed-3 peak run:
  H(90) = +45.769 still rising, crest ~+45.8 at ~91 - 1.38x seed 1's +33.13 while the
  max slope is the same (~1.5): twist amplitude is seed-specific, rise rate universal;
  the gap sits in S2/S6/S30+. Seed-1 early scan: sustained zero-up is 48.85 (33.44 was
  a wiggle). Aux 420: Z3w 0.994940 (+2.5e-4 above tail refits; local p 0.806->0.758),
  E 1846.39 (+2.4..+11), gamma 8.46e-7, wall 0.57840 (flat), d0 0.04407 (slope 4.42e-5).
- **t=450, seed-3 crest and swarm13 (ADR-366, 2026-12-18).** H(450) = +27.803 still rising
  but the slope turned over after 432 (+0.363 -> +0.226; linear-fade crest ~+31.3 at t~481,
  quadratic ~+36.3 at ~515). Pre-registered [+20,+30] steady-rise region hit; [+28,+35]
  not yet reached. Shells 420->450: S2 slowed (rate 0.153->0.086), S3 took over (0.094->0.112),
  S1 recovery slowed (0.094->0.064); S4 -16.11. Seed-3 crest: H = +46.096 at t=96.6 (chunk 322),
  1.39x seed 1's +33.13, flat 6 units then slow decay (H(102)=45.44); height band hit, time
  band missed (+4.8 late). Backbone universal through both peaks. Aux 450: Z3w 0.995210 (two-pop
  consensus hit; single-form refits 3e-4 low), E 1769.41 (linear-gamma 1767.4), gamma 7.86e-7,
  wall 0.57860, d0 0.04497 (slope 3.91e-5).
- **t=480, seed-3 decay and swarm14 (ADR-367, 2026-12-18).** Seed 1's second positive lobe
  crested at H = +29.192 at chunk 1563 (t=468.9), 0.881x the first lobe (+33.128 at 90);
  H(480) = +28.478 and falling (-0.084/unit). Pre-registered "<+30: crest before 480" hit;
  all four H(480) forecasts (quad +31.6, slope-fade +32.4, quad +33.9, linear +35.3) were
  high by 3.1-6.8 and the crest came 14-46 units early. Shells: S2 re-accelerated
  (+0.086 -> +0.142) while S1 reversed (+0.064 -> -0.102) and S4/S30+ deepened; the crest
  was not an S2 stall. Seed-3 decay: dip to +43.905 at t=110.1 (chunk 367), rebound to
  +44.329 at 114; band [43,46] hit, seed-1-scaled +38.0 missed. Backbone = seed 1 at matched
  t (Z3w 0.98403 vs 0.98405; E 4808.98 vs 4814.00). Aux 480: Z3w 0.995419 (hit), E 1700.65
  (below band; lin-gamma hit), gamma 7.62e-7, wall 0.5782 (miss), d0 0.04557 (miss).
- **Unification routes wave (ADR-368, 2026-12-19).** Route 1 (DH-4): the small-g response
  is linear in the mean local texture contrast across the whole quench trajectory and both
  seeds: delta r = g [1.39 delta<Z3w> + 1.44 delta<wall> + 0.0163 delta<grad2>] (scatter
  <=0.7%; K ~ 1/mu2 within 5-6%). Finite-g responses are concave (17-27% quadratic at
  g=0.05) and op2 is superlinear (linear coefficient 0.0054, g=0.01 secant 0.0233); the
  pre-registered <10% linearity band was missed. z3w slope difference flips sign at
  Z3w ~ 0.977 (dK01 -0.4965 at t=3 -> +0.0206 at t=480); wall dK01 stays within -11.4% of
  +0.875. Moving r by the observed spread 0.2965 needs g ~ 0.3-0.4 (nonlinear); a
  conditional lepton-Koide bound gives g <= 5e-6 (wall). Route 2: free doublet fit rms
  0.0010703 with kappa = 0.0712672 (not alpha/5 = 0.070711; +0.79%; hypothesis rms 0.0011508,
  +7.5%) and alpha = 1/(2 sqrt 2) to 0.02% in the profile; residual is the 4.1% lepton-quark
  splitting non-universality; the law misses the lepton r by 1.1e-3. Route 3: the Koide
  point is the 45-degree cone (cos theta = 1/sqrt(3Q); lepton 44.9999 deg) and the zero of
  the S3-symmetric quartic (2 S1^2 - 3 S2)^2/(4 S2^2) = (9/4) cos^2(2 theta), flat in delta;
  an attractor form, not a derivation. Routes 4 and 5 unchanged (spurion hierarchy ~98x;
  spin/gauge/generation missing).
- **t=510, seed-3 rebound and swarm15 (ADR-369, 2026-12-19).** Seed-1 post-crest decay is
  slow overall but non-monotone: a local minimum 27.3485 at t=490.5, a bump to 27.4896
  at 497.1 (fast oscillation period ~13.2), then H(510)=+26.3390 (-0.122/unit at the
  end); pre-registered [+25.5,+27.5] slow-decay band hit; parent constant-slope +26.0
  closest. S2 accelerates (+0.179, +0.217) offsetting S1/S4/S30+ deepening (-0.073,
  -0.099, -0.052). Aux 510: Z3w 0.995627 (power-law point 0.995627 exact; band edge
  +7e-6), E 1634.244 (pre-reg hit; gamma 7.964e-7 up from 7.617e-7, dlnE/dt flat), wall
  0.5779 (hit; slide continues), d0 0.046467 (pre-reg miss; slope rebounded to 3.0e-5).
  Seed-3 rebound: H(126)=+48.4755, still rising; crosses the old crest 46.0964 at ~120.1;
  second crest >=1.0516x the first and >=1.660x seed 1's second crest (seed-1 ratio
  0.881), so the two seeds' twist amplitudes are not a single scale. Rebound carried by
  S4 (+1.74), S6 (+1.75), S2 (+0.83) and mid-shells 7..29 (+1.76) against S5 (-1.32).
  Backbone near-universal at 126 (Z3w 0.98573 vs ~0.98561; E 4381.6 vs ~4422; wall
  0.5828 vs ~0.5796).
- **Unification routes wave 2 (ADR-370, 2026-12-19).** Route 4: the exact mass-preserving
  non-circulant spurion for the measured CKM is dense and effectively rank 2; its
  Frobenius norm is 10.051 GeV in the up sector (5.9735% of ||D_u||_F; max entry 6.951 GeV;
  singular values 7.117/7.097/0.0203) or 0.16782 GeV in the down sector (5.9103%; max
  0.1175 GeV; singular values 0.1195/0.1178/0.00166); the small-angle estimate sqrt(2)
  s23 (m3-m2) matches within 1%; the cost ratio (up/down)^2 = 3587 puts the optimal split
  entirely in the down sector; two real angles give |V_ub|=0.00947 (2.40x) and J=0.
  Route 2: solving the three charged-fermion shapes exactly gives r0=0.802541, alpha=
  0.356748 (+0.90% vs 1/(2sqrt2)), kappa=0.072363 (kappa/alpha=0.202840, +1.42% vs 1/5)
  and r_nu*=0.611674 (residual -0.003585 vs the 0.615259 input); with r_nu free the law
  is exact (this supersedes the conditional ADR-368 pin); F-test kappa=alpha/5 vs free
  F=0.129, p=0.78. Q_nu*=0.582763 -> normal ordering m1=0.649 ueV = 649 neV (set A;
  0.600 ueV = 600 neV set B), sum m_nu=58.78 meV; rms=0.002 at m1=5.3e-6 eV; inverted ordering rms 32x worse.
  Route 1: the DH-4 coupling energy per site at g=0.005 (z3w operator) is 7.0x the smooth
  texture energy, 5.7x clean_t480, 2.0x s3_t384; thresholds |coupling|=texture energy at
  g=0.71e-3 (smooth z3w), 0.88e-3 (clean_t480 z3w), 1.5e-3 (clean_t480 wall); force ratio
  g|O|/(mu vol) 0.097 at g=0.001, 0.485 at g=0.005. The frozen-texture linear response is
  self-consistent only below g ~ 1e-3; a two-way calculation is required. Routes 3/5
  unchanged.
- **Routes follow-up (ADR-371, 2026-12-19).** Route 4: the exact CKM spurion in the
  circulant family basis is 99.92% (up) / 99.93% (down) off-diagonal: off-diagonal
  fractions 0.999213099 / 0.999331664, squared 0.998426818 / 0.998663775; up total 10.051
  GeV (diag 0.3987, off 10.043, largest off-diagonal 6.9507 GeV at k=2,1), down total
  0.16782 GeV (diag 0.00613, off 0.16771, largest 0.11755 GeV). A k-diagonal (circulant)
  spurion gives CKM = identity exactly; the DH-4 templates Q1=diag(-2,1,1) and Q2=I are
  family-diagonal (zero off-diagonal projection; Q1 explains <0.02% of H), so any
  DH-4-style coupling T(n)Q is circulant and cannot generate CKM: route 4 needs a
  family-off-diagonal spurion. Route 1: the two-way coupled relaxation (op2 coupling,
  40 rounds x (5 lambda sweeps + 5 normalised-GD n steps), g=0.005/0.02/0.05) screens the
  frozen family response by 0.17-0.52% on clean_t3 and 1.15-1.42% on clean_t480 (grad2
  down 0.3-0.7%; negative feedback); screening is small because 200 normalised steps are a
  short arc even though the op2 coupling energy is 30-558% of the texture energy at
  g=0.005 (clean_t3/t480) and the force ratio reaches 2.8-28 at g=0.05. Correction to
  ADR-370: the smooth z3w mean is 0.9790 (atan2 form; was 0.7530 with the 1e-12-softened
  polynomial), so the smooth z3w coupling at g=0.005 is 9.10x the texture energy (not
  7.00x) and the threshold is g*=0.55e-3 (not 0.71e-3); other rows unchanged.
- **Routes wave (ADR-372, 2026-12-19).** Route 4: the exact CKM spurion in the family
  basis is a nearly real (k=1,k=2) pair block: down pair (1,2) Re +0.117545031, Im
  +0.000039583 explains 98.12% of ||H_d||^2, pair (0,2) 0.85%, pair (0,1) 0.90%; up
  pair (1,2) Re -6.949402768, Im +0.135117470 explains 95.65%, pair (0,2) 4.12%, pair
  (0,1) 0.07%. Split of ||H||^2: diagonal 0.13-0.16%, real-symmetric off 99.12-99.13%,
  imaginary off 0.72-0.73%; rank-2 0.999996 (up) / 0.999902 (down). Up/down overlap
  -0.970303019 (purely real), H_d ~ -0.016201 H_u with 5.85% squared residual. A pure
  off-diagonal template shifts m_u by -48.3x (up) and m_d by -96.5% (down): the
  family-diagonal entries are the second-order compensation (down to <=1.7%) and are
  obligatory. Single-site templates capture only the generation-diagonal part (22.5% /
  42.0%). S3-invariant potentials give equal off-diagonals; the pair-selective lambda_1
  lambda_2 cross term (Hessian R_12) is the leading template and breaks S3 to 1<->2.
  Route 1: the 2000-step long two-way run screens the frozen response by 4.59% (clean_t3,
  g=0.05), 11.42% (clean_t480, g=0.05) and 13.53% (clean_t480, g=0.02), but the coupled
  response equals the frozen response on the final texture to 2e-4 relative
  (coupled/frozen_final_coupled 1.000018, 1.000025, 1.000202): the family tracks the
  instantaneous texture quasi-statically and the screening is entirely texture smoothing
  (grad2 vs control -2.60% t3, -6.80% t480 g=0.05, -6.36% g=0.02; z3w 0.9946 -> 0.9736
  on t480; wall 0.5782 -> 0.5389). Both g values reach nearly the same smoothed state
  (grad2 0.47% apart). Pre-registered bands (a,b,c,e,f) hit; (d) missed (g=0.02 ratio
  0.865 below the [0.93,0.995] band).
- **Routes wave 3 (ADR-373, 2026-12-19).** Seed-1 t=540 (chunks 1701-1800, 29.6 min):
  H(510)=+26.338985 -> H(540)=+22.707753547, monotone; bins -0.0899 (510.3-513.3), -0.0614,
  -0.0721, -0.1212, -0.1341, -0.1386, -0.1443, -0.1467, -0.1464, last 3 units -0.1600;
  pre-registered accelerating band [+22,+24.5] HIT. Shells 1700/1750/1800: S1
  -21.0363/-22.9983/-25.3152; S2 +57.0267/+59.6350/+62.1817; S3 +17.6725/+17.1753/+15.7657;
  S4 -21.9147/-22.4894/-22.4456; S5 -5.4324/-5.4613/-5.5245; S6 +2.9997/+2.7308/+2.3468;
  S30+ -4.5157/-4.8028/-5.0656; mid7-29 +1.5393/+1.1235/+0.7645. Rates 510-525|525-540:
  S1 -0.1308|-0.1545, S2 +0.1739|+0.1698, S3 -0.0331|-0.0940, S4 -0.0383|+0.0029; total
  -0.0951|-0.1470. Aux 540: Z3w 0.995822 (band 0.99580-0.99590 hit; increment +0.000190; p
  0.778), E 1572.818 (band hit; gamma 7.9659e-7, flat), wall 0.5774 (miss by 0.0001),
  d0 0.047467 (miss +0.000067; slope 3.33e-5); wvac 0.3808/0.3223/0.2969. Seed-3 ext
  (chunks 421-460, 14.1 min): second crest +50.956734 at chunk 452 (t=135.6; quad
  135.68/50.9566), H(138)=+50.650164; [48,52] band hit; crest 1.105x the first and
  1.746x seed 1's second; half-swings 2.19 vs 7.05 (growing); shells 420/440/460: S1
  -0.6622/-1.3920/-3.0505; S2 +24.0186/+24.5144/+24.9070; S3 -3.4625/-3.4128/-2.6926;
  S4 +25.1040/+25.9029/+26.2554; S6 +8.5769/+8.8288/+8.7522; S30+ -8.3450/-7.7393/-7.2173;
  mid +3.7275/+4.0650/+4.1647; the turn is S1 plunging (rate -0.276). Backbone at
  132/138 matches seed 1 (Z3w 0.98645 vs 0.98636; 0.98705 vs 0.98704; E -1.0%/-0.9%;
  wall +0.0036/+0.0044). Route 1: the high-g sweep saturates the texture state
  (clean_t480 at 2000 steps: grad2 1.744674/1.740795/1.737838 at g=0.05/0.1/0.2, z3w
  0.9736/0.9715/0.9701; clean_t3 g=0.1 grad2 1.929731, z3w 0.6219): normalised GD
  approaches the g-infinity direction; the g=0.1/0.2 drop bands missed, saturation
  hit; quasi-static coupled/frozen_final_coupled = 1.000001-1.000002. Route 4:
  truncation ladder maps V_cb to R12 (V_cb 0.0414/0.0421 alone), V_us to R02/R01,
  and V_ub/J to Im H_02 (dropping it gives V_ub 0.00222/0.00163, J 1.1e-5/5.2e-7);
  real off-diagonals + exact diagonal give V_ub 0.001631 and J = 0. Heavy-mass
  scaling holds for (1,2) Re (0.25%), (2,2) diag (1.5%) and Im (0,1) (0.27%), not for
  other real entries. The Koide quartic Hessian is rank 1 along w = (-0.1691,
  0.6969, 0.6969), overlapping 0.9963 (up) and 0.9631 (down) with the symmetric (1+2)
  spurion eigenvector. Implied c_12 up = -3.71/-12.02/-6.99 for grad2/wall/z3w (all
  |c|>1, outside the linear DH-4 regime); down 0.063/0.203/0.118.
- **Routes wave 4 (ADR-374, 2026-12-19).** Seed-1 t=570 (chunks 1801-1900, CHUNKS 1900):
  H(540)=+22.7078 -> H(570)=+15.507958432, monotone; 3-unit-bin slopes -0.1920, -0.2372,
  -0.2675, -0.3129, -0.3334 (max at 552.3-555.3), -0.3056, -0.2548, -0.1935, -0.1577, last
  3 units -0.1426; mean -0.2400. Pre-registered "<+16 collapse" band HIT; all parent
  forecasts (+17.9/+18.3/+19.1/+17.2) high. The slope eased from -0.333 to -0.143 at the
  window end. Shells 1800/1850/1900: S1 -25.3152/-27.9271/-30.2707; S2
  +62.1817/+63.5826/+64.5309; S3 +15.7657/+14.1009/+12.5842; S4
  -22.4456/-22.3311/-21.9794; S5 -5.5245/-5.5868/-5.4993; S6 +2.3468/+1.9708/+1.6622;
  S30+ -5.0656/-5.4469/-5.7609; mid +0.7645/+0.3634/+0.2409. Rates 540-555|555-570:
  S1 -0.1741|-0.1562, S2 +0.0934|+0.0632, S3 -0.1110|-0.1011, S4 +0.0076|+0.0234, S6
  -0.0251|-0.0206, S30+ -0.0254|-0.0209. Aux 570: Z3w 0.995964584 (increment +0.000140;
  band 0.99595-0.99605 hit; p 0.630), E 1523.131 (band 1508-1522 miss +1.1; gamma
  6.9136e-7, down 13%), wall 0.5771 (hit), d0 0.048467 (hit); wvac 0.3818/0.3222/0.2961.
  Seed-3 ext2 (chunks 461-500): H(150)=+44.340217035; bins -0.4348 (138.3-141.3),
  -0.5597, -0.6000, last 3 units -0.5397; mean -0.5258; band [44,48] decay-continues HIT;
  all parent forecasts high by 4.3-6.2; drop from crest 2 (50.9567) 6.6165 (12.99%) over
  14.4 units; shells 460/480/500: S1 -3.0505/-5.4070/-8.1229; S2
  +24.9070/+25.4147/+26.2103; S3 -2.6926/-2.1946/-2.0287; S4
  +26.2554/+26.3734/+26.9192; S5 -0.4687/-1.2260/-2.3294; S6 +8.7522/+7.8994/+6.9955;
  S30+ -7.2173/-6.9966/-7.1578; mid +4.1647/+3.8944/+3.8541. Backbone at 144/150 matches
  seed 1 (Z3w 0.98762 vs 0.98762 and 0.98809 vs 0.98813; E -0.83%/-0.76%; wall +0.0051/
  +0.0062); aux 150: Z3w 0.98809 hit, E 3779.33 hit, wall 0.5836 miss +0.0004, d0 0.01987
  hit; gamma 1.4911e-6 -> 1.4429e-6. Route 1 8000-step two-way at g=0.05: t480 coupled
  grad2 1.350310 (-27.8% vs control 1.870599), z3w 0.8684, wall 0.4186, E_n 0.011933;
  ratio_initial 0.564071, ratio_final_ctrl 0.564965, quasi-static ratio 1.000046; t3
  coupled grad2 1.820218 (-8.45% vs control 1.988177), z3w 0.6579, wall 0.6148, E_n
  0.124893; ratios 0.851253/0.856088/1.000022; control on clean_t3 coarsens strongly
  (z3w 0.6087 -> 0.7303, E_n -14.3%); all six pre-registered bands hit. Route 4 S3
  decomposition: up E fraction 0.7732 (realoff_E1 0.7451, realoff_A1 0.2236), down E
  0.5792 (realoff_E1 0.5714, realoff_A1 0.4182); trace 0; up/down copy scales: diagonal
  +0.01413 (cos +0.9180), realoff -0.016248 (cos -0.9731), imag -0.016354 (cos -0.9701);
  irrep scales A1 -0.022727 (cos -0.9992, res2 0.0016), E -0.014287 (cos -0.9887, res2
  0.0225); A1-only and E-only projections both miss the CKM (V_us 0.65/0.50 and
  0.63/0.44).
- **Routes wave 5 (ADR-375, 2026-12-19).** Seed-1 t=600 (chunks 1901-2000, CHUNKS
  2000, 42.1 min): the descent eases to a local minimum 12.999037 at chunk 1995
  (t=598.5; quad refine 598.61/12.99898) then upticks to H(600)=+13.006367306;
  3-unit-bin slopes -0.1276 (570.3-573.3), -0.1191, -0.1022, -0.1067, -0.1121,
  -0.0878, -0.0709, -0.0581, -0.0358 (594.3-597.3), last 3 units -0.0018; mean
  -0.0834. Pre-registered >+12.5 flattening/turn band HIT; parents +11.2/+12.5/+8.6/
  +8.3 low. Drop from crest 16.1859 (55.45%); at the same post-peak age (t=221.1)
  the first lobe was -24.995: the second lobe is strongly damped. Shells
  1900/1950/2000: S1 -30.2707/-31.6063/-32.4813; S2 +64.5309/+65.2027/+65.5765;
  S3 +12.5842/+10.9718/+9.4743; S4 -21.9794/-21.6102/-20.8355; S5
  -5.4993/-5.1706/-4.5406; S6 +1.6622/+1.4405/+1.3500; S30+
  -5.7609/-5.8518/-6.0492; mid +0.2409/+0.4186/+0.5120. Rates 570-585|585-600:
  S1 -0.0890|-0.0583, S2 +0.0448|+0.0249, S3 -0.1075|-0.0998, S4 +0.0246|+0.0516,
  S5 +0.0219|+0.0420, S6 -0.0148|-0.0060, S30+ -0.0061|-0.0132; total
  -0.1142|-0.0526. Aux 600 (four bands hit): Z3w 0.996080402 (inc +0.000120; p
  0.588), E 1479.300 (gamma 6.4844e-7), wall 0.5770, d0 0.049167 (slope 2.333e-5);
  wvac 0.3825/0.3223/0.2952. Seed-3 ext3 (chunks 501-540, 17.4 min):
  H(162)=+39.077521852; bins -0.3584 (150.3-153.3), -0.3678, -0.4837, last 3 units
  -0.5567; mean -0.4386; band [37,40] HIT; parents 38.3/37.9/39.9/36.3; drop from
  crest 2 11.8792 (23.31%) over 26.4 units; aux 162: Z3w 0.98887 hit, E 3555.581
  miss below 3580-3640 by 24.4 (gamma 1.3680e-6), wall 0.5844 hit, d0ex 0.01967
  miss by 3e-5; backbone vs seed 1 at 156/162: Z3w 0.98849 vs 0.98856 and 0.98887
  vs 0.98900, E -0.71%/-0.63%, wall +0.0070/+0.0077. Seed-3 shells 500/520/540:
  S1 -8.1229/-10.6987/-13.0140; S2 +26.2103/+27.0768/+27.4409; S3
  -2.0287/-2.1439/-2.8348; S4 +26.9192/+27.8011/+28.0768; S5
  -2.3294/-2.9980/-3.2507; S6 +6.9955/+6.1932/+5.3921; S30+ -7.1578/-7.0905/-6.9086;
  mid +3.8541/+4.0172/+4.1759; rates 500-520|520-540: S1 -0.4293|-0.3859, S2
  +0.1444|+0.0607, S3 -0.0192|-0.1152, S4 +0.1470|+0.0459, S6 -0.1337|-0.1335;
  total -0.3638|-0.5133. Route 4 irrep model: rank-1 k=-0.016201190 res2
  0.058512052; irrep-split A1 scale -0.022727132 (cos -0.999201, res2 0.001598),
  E scale -0.014287197 (cos -0.988681, res2 0.022509), combined res2 0.013709
  (down) / 0.017767 (up); A1/E ratios 0.541562/0.852413 (ratio 1.573987): a
  fixed-ratio single multiplet is excluded at 5.85% squared; two real templates
  (R12, R_A1) leave 25.26%/24.82% of ||H||^2 (R02/R01 asymmetry essential);
  second-order diagonal matches down to 1.7%; post-hoc rational scales A1 -1/44
  (6.2e-6), E 1/70 (1.04e-4).
- **Routes wave 6 (ADR-376, 2026-12-20).** Seed-1 t=630 (chunks 2001-2100, CHUNKS
  2100, 60 min): the turn at 598.5 was a brief bump - local max 13.0161 at chunk 2006
  (t=601.8; quad 601.85/13.01619) - then descent resumed to H(630)=+10.637230717;
  3-unit bins +0.0004 (600.3-603.3), -0.0261, -0.0603, -0.0858, -0.0917, -0.1103,
  -0.1103, -0.1108, -0.1198, last 3 units -0.0867; mean -0.0790; pre-registered
  [+10.5,+12.5] renewed slow descent HIT. Drop from crest 18.5550 (63.56%); first lobe
  at the same age (t=251.1) was -28.916: the second lobe is heavily damped. Shells
  2000/2050/2100: S1 -32.4813/-33.6065/-35.3439; S2 +65.5765/+66.1500/+66.3480; S3
  +9.4743/+7.9144/+6.6033; S4 -20.8355/-19.8433/-18.6238; S5 -4.5406/-3.7415/-3.2490;
  S6 +1.3500/+1.1328/+0.8670; S30+ -6.0492/-5.8274/-5.5752; mid +0.5120/+0.0703/-0.3893.
  Rates 600-615|615-630: S1 -0.0750|-0.1158, S2 +0.0382|+0.0132, S3 -0.1040|-0.0874,
  S4 +0.0661|+0.0813, S5 +0.0533|+0.0328, S6 -0.0145|-0.0177, S30+ +0.0148|+0.0168,
  mid -0.0294|-0.0306; total -0.0505|-0.1074. Aux 630: Z3w 0.996197471 (inc +0.000120;
  band hit; p 0.637), E 1435.781 (hit; gamma 6.8299e-7), wall 0.5772 (miss +0.0002;
  slide reversed), d0 0.049467 (miss -0.000133; slope 1.0e-5); wvac 0.3828/0.3224/0.2948.
  Seed-3 ext4 (chunks 541-580, 28.9 min): H(174)=+31.010483070; bins -0.6890, -0.7101,
  -0.6677, last 3 units -0.6257; mean -0.6723; band [30,34] hit; drop from crest 2
  19.9463 (39.14%) over 38.4 units; aux 174: Z3w 0.98957 hit, E 3365.168 hit (gamma
  1.3332e-6, 1.3192e-6), wall 0.5853 hit, d0ex 0.01937 miss -0.00013; backbone vs seed 1
  at 168/174: Z3w 0.98923 vs 0.98936 and 0.98957 vs 0.98970, E -0.55%/-0.47%, wall
  +0.0083/+0.0090. Seed-3 shells 540/560/580: S1 -13.0140/-14.7803/-15.9147; S2
  +27.4409/+26.9901/+26.5814; S3 -2.8348/-3.7260/-4.8600; S4
  +28.0768/+27.5001/+26.4122; S5 -3.2507/-3.5203/-3.5737; S6 +5.3921/+4.9660/+4.6693;
  S30+ -6.9086/-6.6632/-6.3294; mid +4.1759/+4.1346/+4.0254; every shell except S30+
  now falls; total rate -0.6961|-0.6484. Route 4 two-multiplet: A1 shape cos -0.99920,
  E cos -0.98868, E realoff -0.99323, diag +0.91801, imag -0.95647; A1/E scale ratio
  1.590734 (no simple mass function within 25%; nearest m_b/m_c 65% off in inverse
  direction); real two-template alpha R_A1 + beta R_E1: residual 15.0% (up) / 4.2%
  (down) of the off-diagonal norm, reconstructed V_us 0.8147 (up) / 0.1477 (down), J=0:
  imaginary and E2 components essential; shared-shape res2 0.01777/0.01371.
- **Routes wave 7 (ADR-377, 2026-12-20).** Seed-1 t=660 (chunks 2101-2200, CHUNKS
  2200, 54.9 min): descent slows with a fast wiggle (local min 9.81468 at chunk 2156,
  t=646.87; local max 9.84274 at chunk 2174, t=652.26) to H(660)=+9.561205442; bins
  -0.0665 (630.3-633.3), -0.0698, -0.0614, -0.0428, -0.0240, -0.0013, +0.0068, -0.0031,
  -0.0319, last 3 units -0.0632; mean -0.0359; pre-registered [+8.0,+10.5] slow
  descent HIT; parents +7.3/+6.1/+8.5/+10.6. Drop from crest 19.6311 (67.25%);
  H(660)/peak2 0.3275. Shells 2100/2150/2200: S1 -35.3439/-36.9100/-38.3041; S2
  +66.3480/+66.6013/+67.0388; S3 +6.6033/+5.7369/+5.2366; S4
  -18.6238/-17.2306/-15.5243; S5 -3.2490/-2.9775/-2.6388; S6 +0.8670/+0.6514/+0.3535;
  S30+ -5.5752/-5.5281/-5.8857; mid -0.3893/-0.5154/-0.7149. Rates 630-645|645-660:
  S1 -0.1044|-0.0929, S2 +0.0169|+0.0292, S3 -0.0578|-0.0334, S4 +0.0929|+0.1138, S5
  +0.0181|+0.0226, S6 -0.0144|-0.0199, S30+ +0.0031|-0.0238, mid -0.0084|-0.0133;
  total -0.0540|-0.0178: S4 nearly cancels S1/S3. Aux 660: Z3w 0.996298278 (inc
  +0.000100; band hit; p 0.573), E 1393.403 (band 1395-1415 miss -1.6; gamma 7.0608e-7),
  wall 0.5770 (hit), d0 0.049567 (miss -3e-5; slope 3.333e-6); wvac 0.3829/0.3226/0.2945.
  Seed-3 ext5 (chunks 581-620, 25.6 min): H(186)=+24.586220960; bins -0.5557, -0.4941,
  -0.5370, last 3 units -0.5507; mean -0.5354 (eased from -0.6723); band [22,26] hit;
  drop from crest 2 26.3705 (51.75%); aux 186: Z3w 0.99015 miss below by 5e-5, E
  3197.031 miss above by 17 (gamma 1.3055e-6, 1.2992e-6), wall 0.5864 hit, d0ex 0.01907
  hit; backbone vs seed 1 at 180/186: Z3w 0.98987 vs 0.99004 and 0.99015 vs 0.99037, E
  -0.38%/-0.31%, wall +0.0097/+0.0103. Seed-3 shells 580/600/620: S1
  -15.9147/-16.5236/-17.8926; S2 +26.5814/+26.0272/+25.4289; S3
  -4.8600/-5.5885/-5.6742; S4 +26.4122/+25.0376/+23.2355; S5
  -3.5737/-3.3224/-2.5274; S6 +4.6693/+4.3540/+4.0695; S30+ -6.3294/-5.9722/-5.6408;
  mid +4.0254/+3.8235/+3.5874; rates 580-600|600-620: S1 -0.1015|-0.2282, S2
  -0.0924|-0.0997, S3 -0.1214|-0.0143, S4 -0.2291|-0.3003, S5 +0.0419|+0.1325, S6
  -0.0526|-0.0474, S30+ +0.0595|+0.0552; total -0.5291|-0.5416; S4 now the main
  driver. Route 4 contraction models: anticomm rank 9 (sv 3.365e2/2.460e-3),
  shared-from-up down residual 0.666461; icomm rank 6 (sv 1.683e2/0), sep residuals
  0.056048/0.051661, shared-from-up down 0.231332; sandwich rank 6 (sv
  2.831e4/1.5e-6), shared-from-up down 0.999144; combined shared-S ALS: up
  a=0.999936, b=-0.000155, residual 0.004977; down a=-0.885262, b=0.036185, residual
  0.340254. No single shared spurion S explains both sectors; the two-copy A1+E
  structure is irreducible at the contraction level.
- **Routes wave 8 (ADR-378, 2026-12-20).** Seed-1 t=690 (chunks 2201-2300,
  CHUNKS 2300, 35.8 min): wiggle ended, descent resumed monotonically to
  H(690)=+7.568117526; bins -0.0707 (660.3-663.3), -0.0751, -0.0562, -0.0381,
  -0.0562, -0.0948, -0.0923, -0.0664, -0.0508, last 3 units -0.0622; mean
  -0.0664; pre-registered [+6.5,+8.5] slow descent resumes HIT; parents
  +9.5/+8.4/+6.6/>+10; drop from crest 21.6241 (74.07%); H/peak2 0.2593.
  Shells 2200/2250/2300: S1 -38.3041/-39.2028/-40.3095; S2
  +67.0388/+67.0053/+67.0567; S3 +5.2366/+4.5285/+3.7719; S4
  -15.5243/-13.7321/-12.5575; S5 -2.6388/-2.3235/-1.8532; S6
  +0.3535/+0.0174/-0.1497; S30+ -5.8857/-6.5390/-7.0805; mid
  -0.7149/-1.0800/-1.3101. Aux 690: Z3w 0.996440003 (inc +0.000142; pre-reg
  0.99638-0.99645 HIT), E 1351.344 (pre-reg 1350-1370 HIT at edge; gamma
  7.2962e-7), wall 0.5769 (pre-reg 0.5768-0.5772 HIT), d0 0.049367 (pre-reg
  0.0496-0.0500 MISS -0.000233; slope -3.33e-6); wvac 0.3827/0.3232/0.2941.
  Seed-3 ext6 (chunks 621-660, 9.8 min): H(198)=+21.811971304; bins -0.4330,
  -0.2923, -0.1166, last 3 units -0.0366; mean -0.2312 (from -0.5354); band
  [+18,+22] HIT by value, easing [+22,+25] MISS by 0.19; drop from crest 2
  29.1448 (57.20%); aux 198: Z3w 0.99068 HIT, E 3047.757 MISS above by 27.8
  (gamma 1.2671e-6), wall 0.5879 HIT, d0ex 0.018367 MISS -0.00043; backbone at
  192/198: Z3w 0.99042 vs 0.99069 and 0.99068 vs 0.99095, E -0.26%/-0.30%, wall
  +0.0110/+0.0118. Seed-3 shells 620/640/660: S1 -17.8926/-19.0609/-19.6891;
  S2 +25.4289/+25.0667/+24.7473; S3 -5.6742/-5.4415/-4.9817; S4
  +23.2355/+21.4860/+20.2925; S5 -2.5274/-1.5848/-0.5615; S6
  +4.0695/+3.9981/+3.9793; S30+ -5.6408/-5.5371/-5.3703; mid
  +3.5874/+3.3991/+3.3954. Route 4 S3 audit: under out[p(i)][p(j)]=m[i][j]
  the 9d Hermitian space has characters 9/+1/0, so 2A1+A2+3E (not 3A1+3E);
  legacy imag_A1 maps under (01) to (1/3)b2 -0.471405 b7 -0.816496 b8 (8/9 of
  its squared norm in legacy E); strict A2 singlet in legacy = (1/3)b2
  -0.471405 b7 +0.816496 b8; strict ratios A1/E 1.599303, A2/E 1.432900,
  A1/A2 1.116131; legacy A-block/E 1.590734103 reproduced. Two-tensor model
  H_s = a_s^A {D_s,S_A} + a_s^E {D_s,S_E}: legacy traceful normalized res2 up
  0.000963794 down 0.000588781 (obj 0.001552576); unnormalized up 1.9124e-5
  down 0.016700847; strict two-tensor 0.000824084/0.000470027; strict
  three-tensor A1+A2+E 0.000824963/0.000360655; A2+E only
  0.014133/0.026370. Fitted A1/E double ratio 1.104045/1.089660 and
  contraction-trace double ratio 0.992578/1.141167: both MISS the 1.59 +/- 25%
  band; the two-tensor model fits both spurions but does not predict 1.59.
- **Routes wave 9 (ADR-379, 2026-12-20).** Seed-1 t=720 (chunks 2301-2400, CHUNKS
  2400, 25.1 min): descent slows and re-steepens to H(720)=+5.887182083; bins
  -0.072624 (690.3-693.3), -0.072383, -0.068121, -0.069527, -0.046921, -0.033025,
  -0.048868, -0.056714, -0.049114, last 3 units -0.040615; mean -0.056031;
  pre-registered [+5.5,+7.0] slow descent HIT; parents +5.6/+5.7/+4.6/+6.7; drop from
  crest 23.3051 (79.83%); H/peak2 0.2017. Shells 2300/2350/2400: S1
  -40.3095/-41.3507/-41.9364; S2 +67.0567/+66.8785/+66.6209; S3
  +3.7719/+3.5111/+3.4151; S4 -12.5575/-12.1903/-11.9905; S5
  -1.8532/-1.2648/-0.9081; S6 -0.1497/-0.1652/-0.2668; S30+ -7.0805/-7.3322/-7.4350;
  mid -1.3101/-1.5183/-1.6120. Aux 720: Z3w 0.996529486 (inc +0.0000895; pre-reg
  0.99646-0.99650 MISS +0.00003), E 1315.523 (pre-reg 1310-1325 HIT; gamma
  6.9017e-7), wall 0.5771 (pre-reg 0.5767-0.5771 HIT at edge), d0 0.049067 (pre-reg
  0.0492-0.0495 MISS -0.000133); wvac 0.3824/0.3238/0.2938. Seed-3 ext7 (chunks
  661-700, 10.0 min): H(210)=+21.009853359; bins -0.027815, -0.039580, -0.079974,
  last 3 units -0.126781; mean -0.066843; band [+20.5,+22.5] HIT; drop from crest 2
  29.9469 (58.77%), H/crest2 0.4123; aux 210: Z3w 0.991140 MISS below by 6e-5, E
  2915.837 HIT (gamma 1.2301e-6), wall 0.5888 HIT, d0ex 0.017767 HIT; shells
  660/680/700: S1 -19.6891/-19.7250/-19.2420; S2 +24.7473/+23.6733/+21.9375; S3
  -4.9817/-4.3091/-3.6940; S4 +20.2925/+19.3716/+18.3262; S5
  -0.5615/+0.3685/+1.0910; S6 +3.9793/+3.8716/+3.7630; S30+ -5.3703/-5.0817/-4.7487;
  mid +3.3954/+3.4482/+3.5768; S2 now the main negative driver (-0.289/unit). Route
  4 correction: reconstructing the fitted H and projecting onto the strict basis
  gives A1/E 1.608377 (legacy traceful normalized), 1.605952 (legacy tracezero),
  1.611300 (strict two-tensor singlet+E), 1.610724 (strict three-tensor) vs exact
  1.599303; the strict two-tensor singlet+E normalized also gives A2/E 1.455490
  (exact 1.432900) and A1/A2 1.107050 (exact 1.116131). Every normalized fit
  reproduces the strict A1/E ratio to <=0.8%; ADR-378's raw coupling double ratio
  1.104 was not the irrep ratio. Invariant audit: tracezero8 chars 0/-1, full9 1/0;
  S3-invariant dims tracezero8 1,8,21,59; full9 2,10,31,90; CP quartic split 36/23;
  CP-odd fractions 0.007196879 up / 0.007335432 down; E-copy orientation spreads
  32.355 deg (up) and 28.814 deg (down); down-up offset spread 16.693 deg -> single
  S3-breaking orientation parameter excluded; S3 invariance alone (59 quartics) cannot
  predict the ratios.
- **Routes wave 10 (ADR-380, 2026-12-20).** Seed-1 t=750 (chunks 2401-2500,
  CHUNKS 2500, 26.3 min): the descent turned at a local minimum 5.704450 at chunk
  2425 (t=727.5; quadratic refine t=727.573, H=5.704399) and rebounded monotonically
  to H(750)=+8.181292221; bins -0.031003 (720.3-723.3), -0.022325, +0.007260,
  +0.065156, +0.094414, +0.113581, +0.127396, +0.137864, +0.142407, last 3 units
  +0.147922; mean +0.076470; pre-registered >+6.5 rebound HIT (descent bands MISS);
  parents +4.2/+4.7/+3.5/+5.0; drop from crest 21.0110 (71.97%) at 750 and 23.4879
  (80.46%) at the minimum; H/peak2 0.2803. Shells 2400/2450/2500: S1
  -41.9364/-41.5979/-39.9440; S2 +66.6209/+66.5004/+66.3730; S3
  +3.4151/+3.3770/+3.6779; S4 -11.9905/-11.7585/-11.3696; S5
  -0.9081/-0.9118/-1.0327; S6 -0.2668/-0.4717/-0.6914; S30+ -7.4350/-7.4284/-7.3635;
  mid -1.6120/-1.5229/-1.4685; S1 rising accounts for +1.992 of the +2.294 rebound.
  Aux 750: Z3w 0.996616101 (inc +0.0000866; pre-reg 0.99656-0.99662 HIT at edge), E
  1280.984 (pre-reg 1280-1295 HIT at edge; gamma 6.9187e-7), wall 0.5780 (pre-reg
  0.5770-0.5774 MISS +0.0006), d0 0.049167 (pre-reg 0.0488-0.0491 MISS +0.000067).
  Seed-3 ext8 (chunks 701-740, 12.0 min): H(222)=+19.311589689; bins -0.113043,
  -0.111726, -0.139306, last 3 units -0.205417; mean -0.141522; band [+18,+19.5]
  steepening HIT, [+19.5,+21.0] renewed descent MISS by 0.188; drop from crest 2
  31.6451 (62.10%); aux 222: Z3w 0.991574 HIT, E 2799.485 HIT (gamma 1.1688e-6), wall
  0.5902 HIT, d0ex 0.017467 HIT; shells 700/720/740: S1
  -19.2420/-18.6643/-18.0932; S2 +21.9375/+20.0314/+18.1243; S3
  -3.6940/-2.9173/-2.1351; S4 +18.3262/+16.9680/+15.3447; S5
  +1.0910/+1.8801/+2.7032; S6 +3.7630/+3.7492/+3.7222; S30+ -4.7487/-4.3524/-3.9721;
  mid +3.5768/+3.6374/+3.6177; S2 steady -0.318/unit, S4 steepening -0.271/unit.
  Route 4 rank test: sym-averaged gradient Gram ranks are 8 for all degrees 2-4,
  CP-even, CP-odd and degree2+4 CP-even in both sectors (piv_min 2.585e-2 up /
  8.823e-3 down), so S3+quartic cannot predict the ratios and CP-odd coupling is not
  symmetry-forced. Standardized E-copy angles (intertwiners Q_realoff/Q_imag): up
  diag -22.304606, realoff -110.140151, imag -162.215242 (mods -22.304606,
  69.859849, 17.784758; spread 92.164455 deg); down 1.058586, 63.189765, 32.245026
  (spread 62.131180 deg); common-direction fit residual 0.006586650 up / 0.004095358
  down (realoff dominance, not alignment); single-E-multiplet band (<10 deg) MISS:
  the three E copies need independent orientations.
- **Routes wave 11 (ADR-381, 2026-12-20).** Seed-1 t=780 (chunks 2501-2600,
  CHUNKS 2600, 25.5 min): the rebound decelerated after a mid-window slope maximum
  to H(780)=+11.415152050; bins +0.149659 (750.3-753.3), +0.151493, +0.151265,
  +0.157442, +0.134120, +0.100062, +0.068083, +0.054461, +0.050754, last 3 units
  +0.050612; mean +0.107795; pre-registered [+9.5,+11.5] slow-rebound band HIT at
  the upper edge; [+11.5,+14.0] MISS by 0.085; parents +12.6/+10.5/+9.7/+6.7; drop
  from crest 17.7771 (60.90%); H/peak2 0.3910. Shells 2500/2550/2600: S1
  -39.9440/-37.5487/-35.5292; S2 +66.3730/+65.6359/+64.3990; S3
  +3.6779/+3.8939/+4.0363; S4 -11.3696/-10.7048/-10.3598; S5
  -1.0327/-1.3363/-1.6538; S6 -0.6914/-0.8490/-0.9314; S30+ -7.3635/-7.1830/-7.2171;
  mid -1.4685/-1.4844/-1.3288; S1 +4.415 leads the +3.234 rebound, S2 -1.974 offsets.
  Aux 780: Z3w 0.996734591 (inc +0.0001185; pre-reg 0.99664-0.99672 MISS by 1.5e-5),
  E 1245.662 (pre-reg 1245-1265 HIT at edge; gamma 7.2648e-7), wall 0.5786 (pre-reg
  0.5775-0.5790 HIT), d0 0.049467 (pre-reg 0.0491-0.0494 MISS by 6.7e-5). Seed-3 ext9
  (chunks 741-780, 10.0 min): H(234)=+14.627619075; bins -0.306974, -0.425440,
  -0.439690, last 3 units -0.405937; mean -0.390331; pre-registered collapse band
  <+15 HIT (all other bands MISS); parents 16.85/17.61/18.11/19.07 all above; drop
  from crest 2 36.3291 (71.29%), H/crest2 0.2871; aux 234: Z3w 0.991937 HIT, E
  2697.028 HIT (gamma 1.1180e-6), wall 0.5909 HIT, d0ex 0.017367 MISS above by
  1.67e-4; shells 740/760/780: S1 -18.0932/-17.6750/-17.6912; S2
  +18.1243/+16.3136/+14.8195; S3 -2.1351/-1.7036/-1.7581; S4
  +15.3447/+13.6787/+12.3576; S5 +2.7032/+3.4174/+4.1605; S6 +3.7222/+3.5242/+3.2307;
  S30+ -3.9721/-3.8805/-3.9414; mid +3.6177/+3.5003/+3.4500; S2 and S4 drive the
  collapse, S5 offsets. Route 4 by-degree and joint ranks: single-direction ranks
  up/down identical (d1 1/1/0, d2 7/6/2, d3 8/8/7, d4 8/8/8 for all/even/odd);
  invariant dims d1 1, d2 8 (6/2), d3 21 (14/7), d4 59 (36/23). Joint unit up+down
  rank/inv/nullity: d2 8/8/0 (even 6/6/0, odd 2/2/0); d3 16/21/5 (even 14/14/0, odd
  7/7/0); d4 16/59/43 (even 16/36/20, odd 16/23/7); d23 16/29/13; d24 16/67/51; d34
  16/80/64; d234 16/88/72 (even 16/56/40, odd 16/32/16). No nonzero quadratic
  S3-invariant potential makes both exact spurion shapes stationary; cubic/quartic
  potentials do but leave 43-72 couplings free after 16 conditions.
- **Routes wave 12 (ADR-382, 2026-12-20).** Seed-1 t=810 (chunks 2601-2700,
  CHUNKS 2700, 25.5 min): the rebound re-accelerated after the brief deceleration at
  780, reaching H(810)=+14.039486927; bins +0.049411 (780.3-783.3), +0.075325,
  +0.092474, +0.097748, +0.084228, +0.080647, +0.092474, +0.101030, +0.105811, last
  3 units +0.101863; mean +0.087478; pre-registered re-accelerating band [+13.5,+16.0]
  HIT; [+11.5,+13.5] MISS above by 0.539; parents +12.9/+14.7/+12.0/+15.9/+9.9; drop
  from crest 15.1528 (51.91%), H/peak2 0.4809. Shells 2600/2650/2700: S1
  -35.5292/-33.6902/-31.5087; S2 +64.3990/+63.1014/+61.8419; S3
  +4.0363/+4.2070/+4.4981; S4 -10.3598/-10.0797/-9.9908; S5
  -1.6538/-1.6678/-1.6228; S6 -0.9314/-1.0135/-1.0365; S30+ -7.2171/-7.3440/-7.5417;
  mid -1.3288/-0.9108/-0.6000; S1 +4.021 leads the +2.624 rise, S2 -2.557 offsets,
  mid +0.729 and S3/S4 +0.831 add. Aux 810: Z3w 0.99682 HIT (inc +0.000084), E
  1213.649 HIT (gamma 7.0246e-7, dE -32.013), wall 0.5795 HIT, d0 0.049767 HIT; all
  four aux bands HIT. Seed-3 ext10 (chunks 781-820, 10.5 min): H(246)=+10.307967970;
  bins -0.352566, -0.348661, -0.366292, last 3 units -0.372037; mean -0.359971;
  pre-registered plunge-continues band [+8.5,+11.0] HIT; parents 9.76/9.94/11.63/8.63;
  drop from crest 2 40.6488 (79.77%), H/crest2 0.2023; aux 246: Z3w 0.99225 HIT, E
  2604.062 HIT (gamma 1.0966e-6, dE -45.393/6 units), wall 0.5920 HIT, d0ex 0.017167
  HIT; backbone vs seed 1 at 240/246: dZ3 -0.00010/-0.00008, dE -1.38%/-1.55%, dwall
  +0.0149/+0.0152. Shells 780/800/820: S1 -17.6912/-17.0890/-16.5908; S2
  +14.8195/+13.4439/+12.2497; S3 -1.7581/-2.1191/-2.4526; S4
  +12.3576/+11.1916/+9.8537; S5 +4.1605/+4.8166/+5.2614; S6 +3.2307/+2.8537/+2.5253;
  S30+ -3.9414/-3.9754/-3.8991; mid +3.4500/+3.3990/+3.3606; S2/S4 drive the collapse,
  S1/S5 rises offset. Route 4 jet ranks: single-direction jet 43/43 of 44 (up/down
  identity-Hessian residual 3.8e-16/1.7e-16); joint up+down jet 81 of 88
  (identity-target residual 6.6e-14); degree joint ranks/residuals: d2 8/0.3065, d3
  21/0.9903, d4 59/0.1650, d23 29/0.3060, d24 67/0.1542, d34 80/2.6e-13, d234
  81/6.6e-14. A cubic+quartic S3-invariant potential exists making both exact
  normalized shapes nondegenerate positive-definite minima (Hessian I); quadratic
  addition adds only one rank; generic S3 potentials remain non-predictive.
- **Routes wave 13 (ADR-383, 2026-12-20).** Seed-1 t=840 (chunks 2701-2800,
  CHUNKS 2800, 51.0 min): H(840)=+15.871099730; bins +0.073028, +0.055073,
  +0.049382, +0.060808, +0.061031, +0.062344, +0.064701, +0.068544, +0.062870, last
  3 units +0.049717; mean +0.061054; numeric band [+15.5,+18.0] HIT, but the slope
  eased from +0.102 to +0.050 (closer to the +15.2 deceleration forecast);
  [+18.0,+21.0] MISS below by 2.13; drop from crest 13.3212 (45.63%), H/peak2 0.5437.
  Shells 2700/2750/2800: S1 -31.5087/-29.6825/-28.2837; S2
  +61.8419/+60.1190/+58.3041; S3 +4.4981/+5.1885/+6.0152; S4
  -9.9908/-10.0302/-9.9922; S5 -1.6228/-1.5583/-1.4763; S6
  -1.0365/-0.9031/-0.6566; S30+ -7.5417/-7.8241/-7.9890; mid
  -0.6000/-0.3627/-0.0504; S1 +3.225 nearly cancelled by S2 -3.538, S3 +1.517, mid
  +0.550. Aux 840: Z3w 0.99690 HIT, E 1182.593 HIT (gamma 6.9355e-7, dE -31.056),
  wall 0.5801 MISS below by 0.0002, d0 0.050167 HIT. Seed-3 ext11 (chunks 821-860,
  22.3 min): H(258)=+5.573382290; bins -0.390712, -0.390409, -0.380890, last 3 units
  -0.415897; mean -0.394549; pre-registered plunge-continues band [+4.5,+7.5] HIT;
  parents 5.84/5.99/7.31/4.31; drop from crest 2 45.3834 (89.06%), H/crest2 0.1094;
  aux 258: Z3w 0.99254 HIT, E 2517.050 HIT (gamma 1.1082e-6, dE -42.842), wall 0.5937
  HIT, d0ex 0.016767 MISS below by 0.000033; backbone vs seed 1 at 252/258: dZ3
  -0.00006/-0.00004, dE -1.70%/-1.85%, dwall +0.0161/+0.0163. Shells 820/840/860:
  S1 -16.5908/-16.1777/-15.9567; S2 +12.2497/+11.4007/+10.9296; S3
  -2.4526/-2.9385/-3.7201; S4 +9.8537/+8.3335/+7.0230; S5
  +5.2614/+5.6362/+6.0023; S6 +2.5253/+2.2890/+1.9453; S30+ -3.8991/-3.9033/-4.0589;
  mid +3.3606/+3.3261/+3.4089; S4/S2/S3 drive, S5/S1 offset. Route 4 OMP sparse
  audit: support 81 of 486 (d2 8, d3 20, d4 53), final residual 3.14e-14; step
  residuals 0.8661 (1), 0.7077 (2), 0.5600 (3), 0.4346 (4), 0.2810 (5), 0.1494 (10),
  0.1270 (20), 0.1233 (50), 0.0949 (69), 0.0774 (79), 1.1067e-4 (80), 3.14e-14 (81);
  threshold steps 0.1 at 69, 0.01/1e-3 at 80, 1e-4/1e-6/1e-10 at 81. Greedy support
  equals full jet rank: no small sparse invariant subset; generic/sparse S3 potentials
  exhausted.
- **Routes wave 14 (ADR-384, 2026-12-21).** Seed-1 t=870 (chunks 2801-2900,
  CHUNKS 2900, 32.9 min): H(870)=+17.629905370; bins +0.038125, +0.051656, +0.067560,
  +0.067988, +0.071815, +0.070373, +0.058738, +0.056535, +0.049790, last 3 units
  +0.055010; mean +0.058627; pre-registered steady-ascent band [+16.5,+18.5] HIT;
  [+18.5,+21.0] MISS below by 0.870; drop from crest 11.5624 (39.61%), H/peak2 0.6039.
  Shells 2800/2850/2900: S1 -28.2837/-26.4430/-24.9653; S2
  +58.3041/+56.6723/+55.1160; S3 +6.0152/+6.6795/+7.3022; S4
  -9.9922/-10.2730/-10.2429; S5 -1.4763/-1.4530/-1.5150; S6
  -0.6566/-0.3185/-0.0460; S30+ -7.9890/-8.1631/-8.1930; mid
  -0.0504/+0.0512/+0.1739; S1 +3.318 vs S2 -3.188, S3 +1.287, S6 +0.611, mid +0.224.
  Aux 870: Z3w 0.99697 HIT, E 1155.965 HIT (gamma 6.4365e-7, dE -26.628), wall 0.5811
  HIT, d0 0.050867 MISS above by 0.000167. Seed-3 ext12 (chunks 861-900, 13.0 min):
  H(270)=+0.029143038; bins -0.458493, -0.499223, -0.456891, last 3 units -0.434281;
  mean -0.462020; pre-registered near-zero-positive band [0.0,+2.5] HIT; no zero
  crossing (extrapolated near t=270.07); drop from crest 2 50.9276 (99.943%), H/crest2
  0.000572; aux 270: all four hit - Z3w 0.99276, E 2435.933 (gamma 1.0921e-6, dE
  -39.512), wall 0.5948, d0ex 0.016467; backbone vs seed 1 at 264/270: dZ3
  -0.00003/-0.00007, dE -2.02%/-2.14%, dwall +0.0168/+0.0169. Shells 860/880/900:
  S1 -15.9567/-16.0295/-16.1482; S2 +10.9296/+10.1670/+9.1174; S3
  -3.7201/-4.7138/-5.3672; S4 +7.0230/+5.9357/+4.7520; S5 +6.0023/+6.4738/+6.9759; S6
  +1.9453/+1.5431/+1.2440; S30+ -4.0589/-4.2046/-4.3043; mid +3.4089/+3.5463/+3.7593;
  S4/S2/S3 drive, S5/mid offset. Route 4 fixed-coupling boundedness audit: OMP support
  81 (d2 8, d3 20, d4 53); QR coefficient solve relative residual 1.788845e-12;
  coefficient norm 5.874089e6 (max +1.682579e6, min -4.051532e6); potential up/down F2
  +3.807927351, F3 -5.410569801, F4 +2.153963675, total +0.551321225 (equal); random
  F4 min -2.019826e5, max +2.960964e5, mean -2.662007e3; refined F4 min -2.283361e5
  -> quartic form indefinite, potential unbounded below; existence proof is a
  fine-tuned local-minimum interpolation, not a stable UV potential.
- **Routes wave 15 (ADR-385, 2026-12-21).** Seed-1 t=900 (chunks 2901-3000,
  CHUNKS 3000, 26.9 min): H(900)=+19.094538299; bins +0.042599, +0.043068, +0.045310,
  +0.045025, +0.051413, +0.053227, +0.058680, +0.052118, +0.050594, last 3 units
  +0.045547; mean +0.048821; pre-registered steady-ascent band [+18.0,+20.5] HIT;
  [+20.5,+23.0] MISS below by 1.405; drop from crest 10.0977 (34.59%), H/peak2 0.6541.
  Shells 2900/2950/3000: S1 -24.9653/-23.4358/-21.4995; S2
  +55.1160/+53.4067/+51.5292; S3 +7.3022/+7.8019/+7.9740; S4
  -10.2429/-10.0175/-9.6495; S5 -1.5150/-1.5671/-1.7126; S6
  -0.0460/+0.1090/+0.3471; S30+ -8.1930/-8.1870/-8.1993; mid
  +0.1739/+0.2034/+0.3053; S1 +3.466 vs S2 -3.587, S3 +0.672, S4 +0.593, S6 +0.393.
  Aux 900: Z3w 0.99701 MISS low by 0.000012, E 1131.560 HIT (gamma 5.9988e-7, dE
  -24.405), wall 0.5822 HIT, d0 0.051767 MISS high by 0.000067. Seed-3 ext13 (chunks
  901-940, 10.5 min): first chunk negative H(270.3)=-0.101761713; zero crossing at
  t=270.0668; H(282)=-5.008260878; bins -0.466115, -0.493553, -0.400884, last 3 units
  -0.310708; mean -0.419784; pre-registered band [-7.0,-4.5) HIT; drop from crest 2
  55.9650 (109.83%), H/crest2 -0.0983; aux 282 all four HIT: Z3w 0.99302, E 2360.230
  (gamma 1.1037e-6, dE -37.475), wall 0.5955, d0ex 0.016067; backbone vs seed 1 at
  276/282: dZ3 -0.00006/-0.00004, dE -2.27%/-2.43%, dwall +0.0176/+0.0176. Shells
  900/920/940: S1 -16.1482/-16.4387/-16.6512; S2 +9.1174/+8.0301/+7.3182; S3
  -5.3672/-5.8170/-6.3686; S4 +4.7520/+3.3323/+2.2578; S5 +6.9759/+7.4818/+7.8933; S6
  +1.2440/+1.0386/+0.8428; S30+ -4.3043/-4.4289/-4.4435; mid
  +3.7593/+3.9581/+4.1429; S4/S2/S3 drive, S5/mid offset. Route 4 positive radial
  quartic tail mu=300000 + degree-2+3 min-norm refit: F4_new random min +9.801745e4,
  refined min +7.166388e4; gradient residual 2.456784e-9, alpha norm 1.484955e6;
  Hessian up min -1.270077e5 max 2.395143e6, down min -1.940198e5 max 2.400051e6,
  psd=false; totals up -2.990309e5, down -2.999421e5. Positive tail removes the
  unbounded quartic direction and restores stationarity, but both exact shapes become
  saddles; recovering minima needs the 13-dim gradient-nullspace optimization or a
  restricted/sextic stabilization.
- **Routes wave 16 (ADR-386, 2026-12-21).** Seed-1 t=930 (chunks 3001-3100,
  CHUNKS 3100, 22.8 min): H(930)=+18.781188661; local max at chunk 3026 (t=907.8,
  H=19.274279175; refine t=907.836653, H=19.274282443); bins +0.037782, +0.014836,
  +0.001561, -0.001142, -0.005307, -0.023201, -0.034868, -0.030710, -0.030961, last 3
  units -0.041236; mean -0.010445; pre-registered decelerating band [+18.0,+19.5] HIT;
  [+19.5,+21.5] MISS below by 0.719; drop from crest 10.4111 (35.66%), H/peak2 0.6434.
  Shells 3000/3050/3100: S1 -21.4995/-19.3215/-17.2828; S2
  +51.5292/+49.3956/+47.2954; S3 +7.9740/+7.6774/+7.1951; S4
  -9.6495/-9.4706/-9.4653; S5 -1.7126/-1.8138/-1.9633; S6
  +0.3471/+0.4829/+0.6100; S30+ -8.1993/-8.2548/-8.4592; mid
  +0.3053/+0.5615/+0.8513; S1 +4.217 vs S2 -4.234, S3 -0.779, mid +0.546. Aux 930: all
  four HIT - Z3w 0.99705, E 1107.033 (gamma 6.8414e-7, dE -24.527), wall 0.5832, d0
  0.052667. Seed-3 ext14 (chunks 941-980, 9.8 min): local min at chunk 959 (t=287.7,
  H=-5.675765452; refine t=287.798282, H=-5.675939220); H(294)=-5.287735211; bins
  -0.161029, -0.035139, +0.070768, last 3 units +0.066739; mean -0.023290;
  pre-registered rebound band [-5.5,-2.0) HIT; drop from crest 2 56.2445 (110.38%),
  H/crest2 -0.1038; aux 294: Z3w 0.99325 HIT, E 2289.508 HIT (gamma 1.0880e-6, dE
  -34.739), wall 0.5967 HIT, d0ex 0.015567 MISS low by 0.000033; backbone vs seed 1 at
  288/294: dZ3 -0.00003/-0.00004, dE -2.53%/-2.66%, dwall +0.0181/+0.0185. Shells
  940/960/980: S1 -16.6512/-16.3663/-15.8573; S2 +7.3182/+7.0287/+7.2582; S3
  -6.3686/-6.9061/-7.4133; S4 +2.2578/+1.4610/+0.9049; S5 +7.8933/+8.3677/+8.7904; S6
  +0.8428/+0.7873/+0.8411; S30+ -4.4435/-4.3057/-4.1146; mid
  +4.1429/+4.2581/+4.3028; S3/S4 drag, S1/S5/S30+/mid turn positive. Route 4 nullspace
  optimization: basis 29, grad rank 16, null dim 13; subgradient 3x12000 finds psd=true:
  up min +277.0867 max 2.399837e6, down min +277.0202 max 2.396869e6; gradient residual
  3.086139e-9; alpha norm 3.356841e6, beta norm 2.695958e6; potentials up -2.990041e5,
  down -2.990067e5; positive-tail quartic -> bounded S3-invariant potential with both
  exact shapes as strict local minima (condition ~8660, fine-tuned). Pre-registered
  negative-optimum and psd=false bands MISSED favorably (prototype local search stalled).
- **Routes wave 17 (ADR-387, 2026-12-21).** Seed-1 t=960 (chunks 3101-3200,
  CHUNKS 3200, 24.4 min): H(960)=+16.324647820; bins -0.036321, -0.034727, -0.047469,
  -0.060945, -0.077983, -0.092502, -0.107069, -0.114829, -0.121371, last 3 units
  -0.133928; mean -0.081885; pre-registered steeper-descent band [+15.5,+17.5) HIT;
  [+17.5,+19.0) MISS below by 1.175; drop from crest 12.8676 (44.08%), H/peak2 0.5592.
  Shells 3100/3150/3200: S1 -17.2828/-14.9702/-12.8433; S2
  +47.2954/+44.6423/+41.7718; S3 +7.1951/+6.6420/+5.6800; S4
  -9.4653/-9.6199/-9.7762; S5 -1.9633/-2.0052/-2.0512; S6
  +0.6100/+0.6853/+0.7041; S30+ -8.4592/-8.5695/-8.7968; mid
  +0.8513/+1.2169/+1.6361; S2 -5.524 and S3 -1.515 drive, S1 +4.439 and mid +0.785
  offset. Aux 960: all four HIT - Z3w 0.99712, E 1080.842 (gamma 7.6650e-7, dE -26.191),
  wall 0.5841, d0 0.053867. Seed-3 ext15 (chunks 981-1020, 10.1 min): local max at chunk
  983 (t=294.9, H=-5.280654804; refine t=294.761891, H=-5.280450767); H(306)=-6.305601654;
  bins -0.019323, -0.068024, -0.112705, last 3 units -0.154145; mean -0.084822;
  pre-registered band [-6.5,-4.8) HIT numerically; drop from crest 2 57.2623 (112.37%),
  H/crest2 -0.1237; aux 306 all four HIT: Z3w 0.99347, E 2224.903 (gamma 1.0442e-6, dE
  -31.451), wall 0.5976, d0ex 0.015267; backbone vs seed 1 at 300/306: dZ3
  -0.00004/-0.00005, dE -2.69%/-2.68%, dwall +0.0190/+0.0196. Shells 980/1000/1020:
  S1 -15.8573/-15.5344/-15.1679; S2 +7.2582/+7.4879/+7.6161; S3
  -7.4133/-8.3532/-9.7204; S4 +0.9049/+0.3765/-0.1041; S5 +8.7904/+9.1612/+9.4213; S6
  +0.8411/+0.9595/+1.1329; S30+ -4.1146/-3.9486/-3.8018; mid
  +4.3028/+4.3320/+4.3182; S3/S4 drive, S1/S5/S2/S6/S30+ offset. Route 4
  landscape/robustness: 5000 random radial directions target depths up -2.990041e5 /
  down -2.990067e5, random min -2.952802e5, gap +3726.5, below_target 0, best r 0.996425;
  scaling d2+3 min eig s0.99 +1.2274e4, s1.0 +277, s1.01 -1.1720e4, threshold 1.000231;
  mu min eig 275k -9.972e4, 300k +277, 325k +1.00277e5, threshold 299930.737. No lower
  radial minimum found, but positivity corridor only ~0.023% in scaling and mu (extreme
  fine-tuning).
- **Routes wave 18 (ADR-388, 2026-12-21).** Seed-1 t=990 (chunks 3201-3300,
  CHUNKS 3300, 29.7 min): H(990)=+8.987204240; bins -0.163998, -0.187137, -0.209289,
  -0.231742, -0.270215, -0.288166, -0.288951, -0.283118, -0.269872, last 3 units
  -0.264967; mean -0.244581; pre-registered fast-collapse band <+10.0 HIT; [13,15)
  MISS below by 4.013; [10,13) MISS below by 1.013; drop from crest 20.2051 (69.21%),
  H/peak2 0.3079. Shells 3200/3250/3300: S1 -12.8433/-11.3628/-11.1561; S2
  +41.7718/+38.8070/+35.9526; S3 +5.6800/+4.2368/+3.0196; S4
  -9.7762/-9.8316/-9.9380; S5 -2.0512/-2.1795/-2.2372; S6
  +0.7041/+0.7538/+0.7161; S30+ -8.7968/-9.1085/-9.3715; mid
  +1.6361/+1.8625/+2.0016; S2 -5.819 and S3 -2.660 drive, S1 +1.687 and mid +0.365
  offset. Aux 990: Z3w 0.99718 HIT, E 1055.857 HIT (gamma 6.8561e-7, dE -24.985), wall
  0.5848 MISS low by 0.0001, d0 0.055267 HIT. Seed-3 ext16 (chunks 1021-1060, 10.8 min):
  H(318)=-8.077562052; bins -0.185733, -0.189270, -0.137024, last 3 units -0.072097;
  mean -0.147663; pre-registered descent-continues band [-8.5,-7.0) HIT; drop from crest 2
  59.0343 (115.85%), H/crest2 -0.1585; aux 318: Z3w 0.99367 MISS low by 0.000009, E
  2165.470 HIT (gamma 1.0196e-6, dE -29.071), wall 0.5984 HIT, d0ex 0.015067 HIT;
  backbone vs seed 1 at 312/318: dZ3 -0.00007/-0.00007, dE -2.69%/-2.70%, dwall
  +0.0201/+0.0203. Shells 1020/1040/1060: S1 -15.1679/-14.8133/-14.0116; S2
  +7.6161/+7.7954/+7.8948; S3 -9.7204/-11.2413/-12.6259; S4
  -0.1041/-0.7454/-1.3326; S5 +9.4213/+9.5418/+9.4299; S6 +1.1329/+1.2937/+1.4242;
  S30+ -3.8018/-3.5542/-3.1536; mid +4.3182/+4.2932/+4.2972; S3/S4 drive, S1/S30+/S6/S2
  offset. Route 4 mu scan: per-mu 13-dim nullspace re-optimization gives best_min
  -1.997396e5 (250k, psd false), -9.978514e4 (275k, false), +2.641093e2 (300k, true),
  +1.002415e5 (325k, true), +2.002452e5 (350k, true); slope 3.999848, zero crossing
  299936.792, fixed-beta threshold 299930.737 (diff +6.055), mu_bound 228336.117. All
  pre-registered bands HIT; fine-tuning threshold is intrinsic to the Hessian family.
- **Routes wave 19 (ADR-389, 2026-12-21).** Seed-1 t=1020 (chunks 3301-3400,
  CHUNKS 3400; resumed from field_3349.bin after a provider interruption, final 51 chunks
  24.7 min): H(1020)=+3.134790884; bins -0.257940, -0.232737, -0.205214, -0.183356,
  -0.182948, -0.186354, -0.180112, -0.169363, -0.168889, last 3 units -0.174283; mean
  -0.195080; pre-registered easing band [2.5,5.0] HIT; [0.0,2.5] MISS above by 0.635;
  drop from crest 26.0575 (89.26%), H/peak2 0.1074; new post-crest minimum 2.570 below
  the 5.704 at t=727.57 (all-time record -29.029 at t=245.4). Shells 3300/3350/3400: S1
  -11.1561/-11.2972/-11.6616; S2 +35.9526/+34.1001/+32.8308; S3 +3.0196/+2.1466/+1.4376;
  S4 -9.9380/-10.1171/-10.6203; S5 -2.2372/-2.2161/-2.0357; S6 +0.7161/+0.6486/+0.5317;
  S30+ -9.3715/-9.5969/-9.6870; mid +2.0016/+2.1081/+2.3393; S2 -3.122, S3 -1.582 and S4
  -0.682 drive, mid +0.338 and S5 +0.201 offset. Aux 1020 all hit: Z3w 0.99722
  (increment +0.000046), E 1034.684 (gamma 6.3672e-7, dE -21.173), wall 0.5853, d0
  0.056667. Seed-3 ext17 (chunks 1061-1100, t=318.3..330.0, 25.6 min):
  H(330)=-9.764572362; bins -0.039276, -0.098817, -0.183172, last 3 units -0.260575;
  mean -0.140584; pre-registered descent-continues band [-10.0,-8.5) HIT; drop from crest 2
  60.7213 (119.16%), H/crest2 -0.1916; aux 330: Z3w 0.99382 HIT at the low edge (driver
  0.993820410), E 2112.500 HIT (gamma 9.4671e-7, dE -25.657), wall 0.5990 MISS low by
  0.0001, d0ex 0.015067 MISS high by 0.000067; backbone vs seed 1 at 324/330: dZ3
  -0.00009/-0.00011, dE -2.67%/-2.63%, dwall +0.0207/+0.0214. Shells 1060/1080/1100: S1
  -14.0116/-12.9121/-12.4148; S2 +7.8948/+8.0401/+8.0560; S3 -12.6259/-13.7506/-14.7379;
  S4 -1.3326/-2.0821/-2.8183; S5 +9.4299/+9.2020/+8.8856; S6 +1.4242/+1.5142/+1.5145;
  S30+ -3.1536/-2.7682/-2.5619; mid +4.2972/+4.2936/+4.3122; S3 -2.112 and S4 -1.486
  drive, S1 +1.597 and S30+ +0.592 offset. Route 4 log-det margin optimization: damped
  Newton converged in 9 iterations (J 209.012310, grad norm 2.27e-12; up min/max
  +1.376047e3/+1.590820e7; down min/max +3.392019e3/+1.173873e7; psd true; jet-grad
  residual 1.93e-8); scaling s=0.99 min +1.336294e4/+1.563126e4, s=1.01
  -1.061087e4/-8.959757e3, threshold 1.001148; mu=290000 min -3.862611e4/-3.804362e4,
  mu=310000 +4.137793e4/+4.388184e4, threshold 299656.007 (margin 343.993). All
  pre-registered bands HIT; minimum curvature ~5x-12x higher and both positivity corridors
  ~5x wider than the subgradient solution, but fine-tuning remains intrinsic to the
  affine Hessian family.
- **Routes waves 20-21 (ADR-390, 2026-12-22).** Seed-1 t=1050 (chunks 3401-3500,
  CHUNKS 3500): H(1050)=-2.288077122; the twist crossed zero at t=1036.9005 for the first
  time since the crest; bins -0.176213, -0.183044, -0.182985, -0.191989, -0.193859,
  -0.184052, -0.178169, -0.171733, -0.172262, last 3 units -0.173051; mean -0.180762;
  pre-registered near-zero-crossing band [-2.5,0.0) HIT; [-5.0,-2.5) MISS above by 0.212;
  drop from crest 31.4803 (107.84%), H/peak2 -0.0784. Shells 3400/3450/3500: S1
  -11.6616/-12.1441/-12.7243; S2 +32.8308/+31.8760/+31.1169; S3
  +1.4376/+0.6197/-0.0697; S4 -10.6203/-11.2549/-11.7591; S5
  -2.0357/-1.9636/-2.0314; S6 +0.5317/+0.3828/+0.2088; S30+ -9.6870/-9.7842/-9.9346;
  mid +2.3393/+2.6231/+2.9055; S2 -1.714, S3 -1.507, S4 -1.139 and S1 -1.063 drive,
  mid +0.566 offsets. Aux 1050: Z3w 0.99727 HIT (+0.000047), E 1014.176 HIT (gamma
  6.6238e-7, dE -20.508), wall 0.5854 MISS low by 0.0001, d0 0.058067 HIT. Seed-3 ext18
  (chunks 1101-1140, 11.9 min): H(342)=-13.595414106; bins -0.257223, -0.277683,
  -0.342246, last 3 units -0.410645; mean -0.319237; pre-registered accelerating band
  <-12.0 HIT; drop from crest 2 64.5521 (126.68%); aux 342: Z3w 0.99397 HIT, E 2064.644
  HIT (gamma 9.0599e-7, dE -23.435), wall 0.5997 HIT, d0ex 0.015167 HIT; backbone vs
  seed 1 at 336/342: dZ3 -0.00011/-0.00011, dE -2.58%/-2.49%, dwall +0.0219/+0.0225.
  Seed-3 ext19 (chunks 1141-1180, 11.9 min): H(354)=-19.883157613; bins -0.455850,
  -0.496022, -0.559806, last 3 units -0.597997; mean -0.523979; pre-registered run-away
  band [-20.0,-17.5) HIT; drop from crest 2 70.8399 (139.02%); aux 354: Z3w 0.99411 HIT,
  E 2020.192 HIT (gamma 8.8104e-7, dE -21.807), wall 0.6004 HIT, d0ex 0.015167 MISS low
  by 0.000033; backbone vs seed 1 at 348/354: dZ3 -0.00013/-0.00013, dE -2.39%/-2.32%,
  dwall +0.0229/+0.0233. Route 4 log-det audit: negative Hessian eigenvalues
  1.718652e-16 to 8.443420e-9 (psd, cond 4.912816e7); multistart 20/20, max|dJ|
  1.293643e-9, max bdiff 1.636976e-6; landscape target -2.930620e5, random_min
  -4.110525e8, below 98, best_r 8.870233: strict locally unique maximum of J but fails the
  global radial landscape. Pareto interpolation: t=0 up min +277.09/down +277.02,
  scale_limit 1.000231, below 0; t=0.10 443.11/742.34, 1.000369, below 0; t=0.20
  570.24/1130.70, 1.000475, below 0; t=0.30 683.63/1501.00, 1.000570, below 0, gap
  +1.7749e4; t=0.40 790.39/1863.64, 1.000659, below 1, rmin -3.201250e6; t=0.50
  893.26/2222.05, 1.000745, below 10; t=1.00 1376.05/3392.02, 1.001148, below 98, rmin
  -4.110525e8. Post-hoc grid 0.28..0.40: last clean t=0.32 (up min +705.39, down min
  +1573.98, gap +1.850856e4, below 0), first break t=0.33 (below 1, rmin -4.074434e5,
  best_r 2.476802). Sweet spot t~0.30-0.32 gives 2.5x curvature/corridor at zero landscape
  cost before the cliff at t*=0.33. Route 1 high-g sweep: g=0.5,1,2 ratios 1.000000,
  1.000000, 1.000001; grad2 1.734337, 1.731505, 1.733678; z3w 0.9688, 0.9679, 0.9683;
  wall 0.5350, 0.5338, 0.5338; E_n 0.007165, 0.007189, 0.007163; g=5 NaN (fixed-step
  DT=0.05 integrator instability, force_ratio 2804). Quasi-static equivalence holds to
  g=2 (10x prior max).
- **Routes wave 22 (ADR-391, 2026-12-22).** Seed-1 t=1080 (chunks 3501-3600,
  CHUNKS 3600, 33.0 min): H(1080)=-8.836439415; bins -0.170547, -0.169913, -0.187722,
  -0.192370, -0.200990, -0.218558, -0.238260, -0.266636, -0.272632, last 3 units -0.275263;
  mean -0.218279; pre-registered accelerating band [-10.5,-8.5) HIT; [-8.5,-6.5) MISS below
  by 0.336; no extrema or zero crossings; drop from crest 38.0287 (130.27%), H/peak2
  -0.3027; all-time record -29.029 at t=245.4 still ahead. Shells 3500/3550/3600: S1
  -12.7243/-13.6830/-15.1430; S2 +31.1169/+30.4869/+29.7138; S3
  -0.0697/-0.6451/-1.2742; S4 -11.7591/-12.1904/-12.4609; S5
  -2.0314/-2.1254/-2.2592; S6 +0.2088/+0.0181/-0.2669; S30+ -9.9346/-9.9823/-10.1521;
  mid +2.9055/+3.0789/+3.0060; S1 -2.419, S2 -1.403, S3 -1.204, S4 -0.702 drive, S6
  crossed negative. Aux 1080: Z3w 0.997323326 (metric 0.99732; increment +0.000052; MISS
  above by 3.3e-6 on driver value), E 993.852 HIT (gamma 6.6955e-7, dE -20.324), wall
  0.5853 MISS below by 0.0002, d0 0.059467 HIT. Seed-3 ext20 (chunks 1181-1220, 14.9
  min): H(366)=-27.887624938; bins -0.622892, -0.637712, -0.692704, last 3 units
  -0.725578; mean -0.667039; pre-registered run-away-continues band [-29.0,-26.5) HIT; drop
  from crest 2 78.8444 (154.73%); aux 366: Z3w 0.994232659 MISS below by 1.7e-5, E
  1977.275 HIT (gamma 9.0097e-7, dE -21.363), wall 0.6011 HIT, d0ex 0.015067 MISS below by
  0.000133; backbone vs seed 1 at 360/366: dZ3 -0.00014/-0.00016, dE -2.28%/-2.26%, dwall
  +0.0236/+0.0237; shells 1180/1200/1220: S1 -15.1417/-16.6001/-18.2069, S2
  +8.4698/+8.6826/+8.5324, S3 -18.8467/-20.0220/-21.1805, S4 -4.8897/-5.6100/-6.4413, S5
  +7.7079/+7.2560/+6.8468, S6 +1.1497/+1.0666/+1.1114, S30+ -2.7143/-2.8353/-3.0460, mid
  +4.3819/+4.4087/+4.4965; S1 -3.065 now slightly exceeds S3 -2.334 as top driver, S4
  -1.552 and S5 -0.861 follow. Route 4 Pareto bifurcation: bracket [0.324,0.326] width
  0.002, first break t_first=0.326 (random_min -3.197305e5, gap -2.266175e4, below 1,
  best_r 2.433530); the same fixed direction x=(0.254310,-0.080187,0.402382,-0.836134,
  0.093630,-0.007494,0.169150,-0.174444) is deepest at every t from 0.326 to 0.340; radial
  V(r)=A r^2+B r^3+C r^4 with C=2.497137e5 constant: t=0.326 A=1.316853e6, B=-1.171000e6,
  r1=2.433530 v1=-3.197305e5, r2=1.083498 v2=+4.005958e5; t=0.400 A=1.608682e6,
  B=-1.399489e6, r1=3.195184 v1=-3.201250e6, r2=1.008096 v2=+4.589788e5: a pre-existing
  radial minimum crossing below target. Norm-constrained max-min at N32=1.080102e7: trial 0
  min +1.137734e3/+1.138348e3 scale 1.000949 but BROKEN (below 1, gap -9.277943e4,
  r 2.455253); trial 1 min +1.064475e3/+1.068562e3 scale 1.000888 CLEAN (gap
  +2.049289e4); trial 2 min +1.113081e3/+1.113218e3 scale 1.000928 CLEAN (gap
  +2.423741e4): up 1.51-1.61x the t=0.32 bottleneck +705.39 with clean landscape in 2 of 3
  restarts; the clean set is not convex. Route 1 reduced-DT (--dt-l=0.01, results/
  dh4_two_way_dtl001.csv): no NaN at g=2,5,10; ratios final_coupled 1.000172, 1.000020,
  1.000008; grad2 1.728201, 1.723137, 1.719293; z3w 0.9668, 0.9651, 0.9636; frozen_initial
  delta_r 0.182283824, 0.218870996, 0.237212738 monotone; dt_l=0.01 vs 0.05 at g=2 differs
  by 8.82e-4 in r and 5.48e-3 in grad2 (fixed-sweep finite-dt/under-relaxation error);
  no back-reaction up to g=10 (50x prior max).
- **Route 2 wave 23 (ADR-392, 2026-12-22).** No simulation re-run; two
  pre-registered analysis tasks (uni-phase-doublet, uni-phase-scale) extending
  examples/flavor_phase_doublet.rs (results/flavor_phase_doublet.csv, 50 lines).
  Phases (heaviest-first koide_params): e 0.222224623 (pole), nu 0.422616077 (NH
  set A), u 0.051826346, d 0.100017486 (M_Z); Y=(-1/2,-1/2,1/6,1/6),
  tau=(+1,-1,+1,-1). 2x2 table SVD s1 0.490588589, s2 0.000659822 (rank-1 rms
  3.29911e-4 rad). The SM-doublet multiplicative law delta = delta0 (1+aY)(1+b
  tau) fits with delta0=0.137639741, a=-2.684526768, b=-0.311109151, rms
  3.299109e-4 rad, max 5.684963e-4 (e -1.341177e-4, nu +7.046895e-5, u
  +5.684963e-4, d -2.987028e-4); additive OLS rms 3.805008e-2 (115x worse,
  alternating signs; ratio 8.670440e-3); exponential NLS identical rms
  3.299109e-4; weighted chi2 (PDG-set sigmas plus assumed sigma_nu=1e-3)
  multiplicative 0.103920, additive 1102.949891. b has inverted sign relative to
  the shape law (the heavier member of each SM doublet has the smaller phase).
  3-sector prediction: b3=-0.317373050, delta_nu_pred=0.428861956 vs observed
  0.422616077 (+1.4779084%); the NH phase maximum is 0.425033247 at m1=0, so
  the central prediction sits 0.003828709 rad above the NH ceiling and no NH
  m1>=0 reaches it (0/20001 scan points); set B 0.423020981, IH 1.040907422.
  Informational sigma propagation: rel 4.5134%, abs 0.019356 rad (down-phase
  dominated), z vs observed 0.3227, z over NH max 0.1978 (soft). Complex
  c = r exp(i delta): multiplicative rms 1.971878e-2 (4.079/5.410/2.458/3.279%),
  additive rms 1.149759e-2 (2.300/2.643/1.783/2.062%): no single complex
  bilinear law for shape and phase. Constants: |b|/kappa 4.365391369, |a| alpha
  0.948899669, |b| sqrt10 0.983813519, delta0/((sqrt2-1)/3) 0.996875189; none
  within 0.31% of its candidate closed form. Common-scale (M_Z MS-bar lepton
  masses 0.48307/101.766/1728.56 MeV): delta_e=0.221129392 (-0.492849%);
  multiplicative delta0=0.137471727, a=-2.682439261, b=-0.313222446, rms
  2.184876e-4 (0.6622625x pole), max 3.768527e-4; additive rms 3.832389e-2
  (175.4x); pred3 0.426748316 (+0.9777760%), excess over NH max 0.001715069,
  0 solutions. All pre-registered bands HIT. Unit correction: ADR-370's
  m1*=6.49218e-7 eV is 0.649218 ueV = 649.218 neV (the 0.65 neV prose label was
  1000x low; numeric eV columns correct; living paper docs corrected).
- **Route 2 wave 24 (ADR-393, 2026-12-22).** No simulation re-run; one
  pre-registered analysis task (uni-phase-neutrino) extending
  examples/flavor_phase_doublet.rs with section (G) (results/
  flavor_phase_doublet.csv 58 lines; 2 unit tests pass). Joint shape+phase
  doublet prediction of the NH neutrino oscillation ratio R=dm31/dm21 with
  r_nu*=0.6116737394 (Q_nu*=0.582763, ADR-370), rho_nu_star2=0.748289527,
  observed R=33.921832884: R(pole_pred 0.428861956)=32.574888 (-3.9707%),
  R(MZ_pred 0.426748316)=33.023919 (-2.6470%), R(obs_delta 0.422616077)=
  33.921833 (ratio-exact, rel 1e-9), R(m1=0 0.425033247)=33.393342 (-1.5580%),
  R(rule 13/30=0.433333333)=31.647185 (-6.7056%). Exact d=3 rule substitution
  delta_nu = delta_e delta_d/delta_u = 13/30, b3 = -19/59 = -0.322033898,
  excess over NH max 0.008300086 rad (+1.9528% vs max, +2.5359% vs observed);
  needed delta 0.422616077 (equal to observed to 1.4e-10). All pre-registered
  bands HIT. The neutrino sector is the consistent weak side of both doublet
  laws (shape r_nu* -0.58% vs the m1=0 input; phase +0.98..+1.48%; R -2.6..-4.0%),
  a soft bias given the 0.019 rad down-dominated prediction uncertainty.
- **Route 2 wave 25 (ADR-394, 2026-12-22).** No simulation re-run; one
  pre-registered analysis task (uni-doublet-precision), new example
  examples/flavor_doublet_precision.rs (results/flavor_doublet_precision.csv,
  45 lines; 1 unit test passes). Weighted fits (PDG-set widths plus
  oscillation-propagated neutrino sigmas; sigma_R/R 0.03041): shapes F0
  0.80434247, a 0.35667650, b 0.06991573, chi2 0.8068 (p 0.369), z
  (+0.001,-0.358,-0.086,+0.819); phases delta0 0.13706448, a -2.70617911,
  b -0.31098481, chi2 0.1007 (p 0.751), z (-0.0003,+0.058,+0.049,-0.308).
  The ADR-368/392 headline constants are the unweighted rank-1 projections:
  shapes (0.80301799, 0.35346940, 0.07126733) leave a +153 sigma lepton shape
  residual; phases (0.137639741, -2.684526769, -0.311109151) leave -15.96
  sigma. The weighted constants supersede them. Closed-form alpha = 1/(2
  sqrt2): fixing it raises chi2 by dchi2 11.88 (assumed) / 14.71 (pdg) / 3.52
  (hz), profile z 3.45 / 3.84 / 1.88 sigma; the one-scale model (alpha and
  kappa=alpha/5 fixed, F0 free) has chi2 14.63 / 16.22 / 4.79 (p 0.0022 /
  0.0010 / 0.188), PDG up-shape z -3.90. So "alpha pinned to 0.02%" was an
  unweighted-fit artifact and is not supported by weighted data; kappa vs
  alpha/5 remains compatible (-0.67 sigma). 3-point charged fits: pole shape
  pred r_nu 0.611674227 (-0.583%), pole phase pred delta_nu 0.428861956
  (+1.478%); M_Z shape 0.612737090 (-0.410%), M_Z phase 0.426748316 (+0.978%).
  Phase vs NH set-A +1.734 sigma; NH ceiling 0.425033247, excess 0.003828709
  rad = 1.063 sigma (osc) / 0.194 sigma (combined with the 0.019356 prediction
  error). Shape vs r_nu(m1=0) -2.277 sigma is not a tension: it implies m1*
  6.4904e-7 eV (sigma 5.717e-7, 88%) and sum m_nu 58.7843 meV. R = 33.921833:
  pole 32.574957 (z -1.306), M_Z-phase 33.023989 (z -0.870), M_Z-both
  33.176019 (z -0.723). Cross-ratio test: shape -0.583% (sigma_rel 0.652%,
  z -0.894, MC p 0.459, 4/24 permutations, best other 0.586%); phase +1.478%
  (sigma_rel 4.593%, z +0.322, MC p 0.238, 8/24 permutations, best other
  1.456%): both consistent, neither yet significant. Discriminating power for
  3 sigma: phase sigma_rel <= 0.493% (9.3x better; down phase ~0.3%), shape
  sigma_rel <= 0.194% (3.36x better), phase ceiling combined sigma <= 0.001276
  rad (prediction 15.2x, oscillation 2.8x). Alternatives: d=3 rule slots r =
  sqrt(5/12) (+4.91%), Q = 11/18 (+4.34%), delta(0) = 1/3 (-21.1%) are far
  from the neutrino data compared with the doublet completions (-0.58%,
  +1.48%/+0.98%).
- **Routes wave 26 (ADR-395, 2026-12-22).** Two pre-registered analysis tasks
  (no coupled re-run; host ~98% loaded). uni-normcap2 (examples/
  spurion_potential.rs; results/spurion_potential.csv 264 lines): trials 0-2
  reproduce ADR-391 exactly; new restarts 3-9 at N32 all break the landscape
  (below_target 1,3,5,19,16,3,3; best_r 2.61,2.87,3.08,3.31,3.49,2.62,1.44)
  so only 2/10 restarts are clean; the scaled beta(0.32) norm scan is clean
  only for caps 0.80-0.98 N32 (min +926.9, +1033.2, +1089.2, +1119.112 with
  scale_limit 1.000933, gap +1.8355e4, best_r 0.995390 at 0.98) and breaks at
  1.02 N32 (min +1160.310, gap -2.211e5, below 1, best_r 2.524, norm
  1.1017e7) in the same fixed direction x=(0.254310,-0.080187,0.402382,
  -0.836134,0.093630,-0.007494,0.169150,-0.174444); min keeps rising
  monotonically (+1355.4 at 1.20, +1672.5 at 1.50 with scale 1.001396, +1885.0
  at 1.70 with below 14 and gap -2.925e7) but every cap >=1.02 N32 has 1-14
  spurious directions; hi-cap restarts at 1.50 N32 are all broken (below
  8,2,2,2). The Python prototype's wide clean branch to 1.62 N32 was an
  endpoint artifact. The last clean cap 0.98 N32 (+1119.112, norm 1.0585e7) is
  the best clean Route-4 point, marginally above ADR-391 trial 2 (+1113.081),
  and does not reach the logdet values (+1376/+3392, scale 1.001148). The
  clean Pareto frontier caps near N32. uni-dh4-relaxaudit
  (examples/dh4_two_way_long.rs --relax-audit; results/dh4_relax_audit.csv
  22 lines): frozen relaxation on fixed clean_t480 chunk-1600 g2_init gives at
  g=2 delta_r +0.183139350 (dt 0.05/200), +0.183134962 (0.05/1000),
  +0.182283824 (0.01/200), +0.182293992 (0.01/1000 and 0.01/3000); at g=10
  dt=0.05 is NaN (200 and 1000 sweeps) while dt=0.01 gives +0.237212738,
  +0.237212836, +0.237212836. Under-relaxation at 0.01/200 is only 1.02e-5;
  the dt=0.05 vs 0.01 converged frozen difference is 8.41e-4 (0.46% of
  delta_r), a genuine first-order O(dt) error of the explicit Euler lambda
  update (Richardson dt->0 estimate +0.182084). This corrects ADR-391's
  interpretation of control (e): the control miss was time-discretisation
  error, not an under-converged 200-sweep relaxation. The ADR-390 dt=0.05
  numbers carry an O(dt) error (~5e-4 in frozen delta_r at g=2); the
  quasi-static ratios (within 2e-4) and the no-back-reaction-to-g=10
  conclusion are unaffected.
- **Routes wave 27 (ADR-396, 2026-12-23).** Three pre-registered tasks.
  Seed-1 t=1110 (chunks 3601-3700, CHUNKS 3700, 31.2 min): H(1110)=-16.878171667;
  bins -0.278179, -0.301339, -0.293353, -0.273667, -0.264498, -0.265357,
  -0.253207, -0.249275, -0.249277; last-3 -0.250266; mean -0.268058;
  pre-registered band [-19.0,-16.0) accelerating descent HIT ([-16.0,-14.0)
  steady MISS below by 0.878); actual 0.216 above the last-3 parent (-17.09),
  1.493 below the mean parent (-15.38): brief acceleration to -0.301 then
  monotone easing to -0.250/unit; drop from crest 46.0704 (157.82%), H/peak2
  -0.5782; shells 3600/3650/3700: S1 -15.1430/-16.4862/-18.1227, S2
  +29.7138/+28.6296/+27.7544, S3 -1.2742/-2.0314/-2.8237, S4
  -12.4609/-12.7196/-12.7975, S5 -2.2592/-2.3551/-2.2374, S6
  -0.2669/-0.5823/-0.8653, S30+ -10.1521/-10.3060/-10.3299, mid
  +3.0060/+2.7807/+2.5439; S1 -2.980, S2 -1.959, S3 -1.549 drive, S6 -0.598
  and mid -0.462 drag; aux 1110 ALL FOUR HIT: Z3w 0.997372289 (increment
  +0.000048963), E 975.074 (gamma 6.4591e-7, dE -18.778), wall 0.5852, d0
  0.060667. Seed-3 chunks 1221-1260 (13 min): H(378)=-35.231211440; bins
  -0.691902, -0.652981, -0.562659, last-3 -0.522420; mean -0.611966;
  pre-registered easing band [-35.5,-32.5) HIT; run-away band [-39.0,-35.5)
  MISS above by 0.269; parents: 1.36 above last-3 (-36.59), 0.66 above mean
  (-35.89), 0.60 above accel (-37.49), 2.54 below easing (-32.69); drop from
  crest 2 86.1879 (169.14%), H/crest2 -0.6914; aux 378: Z3w 0.994366837 HIT,
  E 1935.674 HIT (gamma 9.0578e-7; dE -20.737/6 units), wall 0.6014 MISS low
  by 0.0001, d0ex 0.015067 HIT; backbone vs seed 1 at 372/378: dZ3
  -0.00018/-0.00019, dE -2.22%/-2.16%, dwall +0.0234/+0.0236; shells
  1220/1240/1260: S1 -18.2069/-19.6029/-20.6239, S2 +8.5324/+8.1006/+8.0337,
  S3 -21.1805/-22.1529/-23.0303, S4 -6.4413/-7.2774/-8.0748, S5
  +6.8468/+6.5291/+6.2490, S6 +1.1114/+1.1833/+1.1917, S30+
  -3.0460/-3.2708/-3.5238, mid +4.4965/+4.5378/+4.5473; easing from S1
  slowing (-0.233 -> -0.170), S2 nearly stopping (-0.072 -> -0.011), S3/S5
  slowing; S4 keeps -0.133. Route 1 lambda dt ladder (results/
  dh4_relax_audit.csv 40 lines): at g=2 every stable dt (0.0025, 0.005, 0.01,
  0.02, 0.04, 0.042) converges to exactly delta_r=+0.182293992 (9 digits); dt=
  0.045 residual oscillation 1.2e-7; dt=0.05 is an unstable period-2 limit
  cycle (sweeps 200/1000 +0.183139350/+0.183134962, sweeps 201/202
  +0.182065772/+0.183139277); at g=10 dt=0.02+ are NaN, dt<=0.01 all give
  exactly +0.237212836. Stability boundary: g=2 between 0.045 and 0.05; g=10
  between 0.01 and 0.02. Every first-order band MISSES: there is no O(dt)
  error inside the stable range, and ADR-395's Richardson estimate +0.1820838
  is invalid; the ADR-391 dt_l=0.01 runs are stable, ADR-390 dt=0.05 at g=2
  carries a ~8.8e-4 limit-cycle offset.
- **Routes wave 28 (ADR-397, 2026-12-23).** Three pre-registered tasks.
  Seed-1 t=1140 (chunks 3701-3800, CHUNKS 3800, 31.6 min):
  H(1140)=-25.601796225; bins -0.258365, -0.263518, -0.252644, -0.258242,
  -0.289853, -0.306037, -0.316044, -0.324208, -0.326086; last-3 -0.319762;
  mean -0.290787; pre-registered steady-descent band [-26.5,-23.5) HIT
  (easing [-23.5,-21.0) MISS below by 2.102; record bands MISS): flat ~-0.26
  for four bins then monotone re-acceleration to -0.326; 1.212 below the
  last-3 parent (-24.39) and 0.878 above the acceleration parent (-26.48);
  drop from crest 54.7941 (187.70%), H/peak2 -0.8770; all-time record
  -29.028971 at t=245.4 stands 3.427 below (reachable near t~1151 at
  -0.32/unit); shells 3700/3750/3800: S1 -18.1227/-20.3120/-22.8997, S2
  +27.7544/+26.8391/+25.7479, S3 -2.8237/-3.6670/-4.3537, S4
  -12.7975/-12.8927/-13.2062, S5 -2.2374/-1.9787/-1.9525, S6
  -0.8653/-1.0575/-1.1903, S30+ -10.3299/-10.1778/-9.9835, mid
  +2.5439/+2.4148/+2.2362; S1 -4.777 drives, S2 -2.007, S3 -1.530; S30+
  +0.346 and S5 +0.285 offset; mid -0.308 drag; aux 1140: Z3w 0.997417622
  HIT (increment +0.000045333), E 955.488 HIT but gamma 7.0076e-7 MISSES the
  6.2-6.6e-7 pre-reg above; wall 0.5852 HIT, d0 0.061967 HIT. Seed-3 ext22
  (chunks 1261-1300, 13.2 min): H(390)=-40.426497313; bins -0.468168,
  -0.430806, -0.419753, last-3 -0.405949; mean -0.432940; pre-registered
  easing-continues band [-41.0,-38.5) HIT (continues-at-0.55-0.65 band
  [-43.5,-41.0) MISS above by 0.574; all other bands MISS); easing kept
  decelerating monotonically slower than the -0.35 easing parent; drop from
  crest 2 91.3832 (179.33%), H/crest2 -0.7933; aux 390: Z3w 0.994476078 HIT,
  E 1896.765 HIT (gamma 8.8313e-7 over 378-390, last 6 units 8.6483e-7),
  wall 0.6024 HIT, d0ex 0.015167 HIT; backbone vs seed 1 at 384/390: dZ3
  -0.00020/-0.00019, dE -2.12%/-2.08%, dwall +0.0240/+0.0241; shells
  1260/1280/1300: S1 -20.6239/-21.4400/-22.1447, S2 +8.0337/+8.4497/+8.8242,
  S3 -23.0303/-23.8778/-24.6611, S4 -8.0748/-8.8397/-9.4947, S5
  +6.2490/+5.9485/+5.6428, S6 +1.1917/+1.1228/+1.0720, S30+
  -3.5238/-3.9148/-4.3728, mid +4.5473/+4.5985/+4.7079; S3 -1.631, S1
  -1.521, S4 -1.420 drive; S2 +0.791 and S30+ -0.849; almost every negative
  rate slowed except S30+. Route-1 lambda stability boundary
  (--relax-boundary; results/dh4_relax_boundary.csv 58 lines): references
  g=2 +0.182293992, g=5 +0.218871606, g=10 +0.237212836 (match ADR-396);
  dt_c(2) bracket [0.045351,0.045361], dt_c(5) [0.025870,0.025880], dt_c(10)
  [0.016111,0.016120]; dt_c(2) > dt_c(5) > dt_c(10); hyperbola fit
  dt_c=2/(a+b g): a=25.524, b=9.940, R^2=0.997941 (MISS vs >0.999: lambda_max
  2/dt_c = 44.10, 77.29, 124.14 with slope 11.06 then 9.37, consistent with a
  g-dependent profile). dt_l=0.01 is safe up to g~17.5, dt_l=0.02 up to
  ~7.5, dt_l=0.05 only up to ~1.46 (unstable at g=2: period-2 limit cycle;
  NaN for larger excess). ADR-396 rows reproduced by the classifier.
- **Routes wave 29 (ADR-398, 2026-12-24).** Three pre-registered tasks.
  Seed-1 t=1170 (chunks 3801-3900, CHUNKS 3900, 50.2 min):
  H(1170)=-33.559804729, a NEW ALL-TIME MINIMUM; the old record -29.028971 was
  crossed at t=1151.6633 (chunks 3838-3839). Bins -0.301192, -0.294314,
  -0.293620, -0.279981, -0.261081, -0.248607, -0.252229, -0.243415, -0.233770;
  last-3 -0.236442; mean -0.265267; pre-registered descent-continues band
  [-36.5,-33.5) HIT (accelerating [-38.5,-36.5) MISS above by 2.94; easing
  [-33.5,-31.0) MISS below by 0.060); 1.63 above the last-3 parent (-35.19),
  0.77 above the mean parent (-34.33), 0.76 below the easing parent (-32.80):
  the descent began at -0.30 and eased monotonically to -0.234; drop from
  crest 62.7521 (214.96%), H/peak2 -1.1496; shells 3800/3850/3900: S1
  -22.8997/-25.1730/-26.7282, S2 +25.7479/+24.7209/+23.4275, S3
  -4.3537/-4.7025/-4.7835, S4 -13.2062/-13.5069/-13.5804, S5
  -1.9525/-1.9034/-1.8607, S6 -1.1903/-1.3761/-1.5717, S30+
  -9.9835/-9.8394/-9.8790, mid +2.2362/+1.8690/+1.4163; S1 -3.828 and S2
  -2.320 drive, mid -0.820 drags; S3/S4 nearly stalled; aux 1170: Z3w
  0.997466337 HIT (+0.000048715), E 937.023 HIT (gamma 6.8746e-7; dE -18.465),
  wall 0.5851 HIT, d0 0.062967 MISS low by 3.3e-5 (slope 3.33e-5/unit).
  Seed-3 ext23 (chunks 1301-1340, 23.8 min): H(402)=-45.127930304; bins
  -0.405153, -0.406290, -0.388910, last-3 -0.366571; mean -0.391786;
  pre-registered descent-continues band [-45.5,-42.0) HIT (strong easing
  [-42.0,-39.5) MISS below by 3.128; accelerating <-45.5 MISS above by
  0.372); 0.17 above the last-3 parent (-45.30), 0.49 above the mean parent
  (-45.62), 0.50 below the easing parent (-44.63); drop from crest 2 96.0847
  (188.56%), H/crest2 -0.8856 (largest relative drop); aux 402: Z3w
  0.994586292 HIT, E 1860.884 HIT (gamma 8.4713e-7 over 390-402, last 6 units
  8.5265e-7), wall 0.6031 HIT, d0ex 0.015267 HIT; backbone vs seed 1 at
  396/402: dZ3 -0.00019/-0.00018, dE -2.04%/-2.00%, dwall +0.0244/+0.0246;
  shells 1300/1320/1340: S1 -22.1447/-22.8864/-23.5449, S2
  +8.8242/+8.9851/+8.9433, S3 -24.6611/-25.2969/-25.8880, S4
  -9.4947/-10.0754/-10.4752, S5 +5.6428/+5.3299/+5.0235, S6
  +1.0720/+1.0546/+1.0798, S30+ -4.3728/-4.8228/-5.2319, mid
  +4.7079/+4.8545/+4.9656; S1 -1.400, S3 -1.227, S4 -0.981 drive, S30+ -0.859.
  Route-2 look-elsewhere audit (new example flavor_doublet_constants.rs;
  results/flavor_doublet_constants.csv 50 lines; flavor_doublet_precision.rs
  +2 param_sigma rows): (J^T J)^-1 sigmas: F0 0.00095697, alpha 0.00081270,
  kappa 0.00118024, delta0 0.00084156, a 0.01370841, b 0.00378278. Formula
  family (21 atoms, depth up to 3 atoms, sqrt; 12-digit dedup): 40,019 unique
  values; hits at 1s/2s/3s: alpha 19/40/58, kappa 37/70/96, delta0 26/50/71,
  |a| 89/195/278, |b| 94/178/263; nearest |z| <= 0.086. Null (2000 shifts
  +-10%, seed 0x123456789ABCDEF0) p at 1s/2s: alpha 0.3435/0.2120, kappa
  0.3125/0.2065, delta0 0.3170/0.3475, |a| 0.9240/0.6860, |b| 0.1635/0.3030
  (all noise-like). Paired rules: shape (alpha, kappa) = (5/14, 1/14) is the
  only 2s rational pair (p=5,q=14,r=1; zx +0.5738, zy +1.2818; null p 0.042);
  kappa=alpha/5 is only the trivial 1/5 at 2s (z +1.2028, p 0.348); phase
  pairs/ratios have no hit within 2s (1/9 at 3s, z -2.7224). Named-candidate
  z: alpha vs 1/(2sqrt2) -3.8429; kappa vs (1/(2sqrt2))/5 +0.6735; kappa vs
  alpha_obs/5 +1.2028; |a| vs 6/sqrt5 -1.6703; |b| vs 0.88/(2sqrt2) +0.0376;
  delta0 vs (sqrt2-1)/3 +1.1962. All pre-registered bands HIT (plan typo
  "(5,14,14)" for (5,14,1)). Post-hoc note: exact (5/14, 1/14) with F0 from
  r_e gives r_nu 0.612824 (-0.396%) vs the weighted 3-point -0.583%.
- **Routes wave 30 (ADR-399, 2026-12-25).** Five pre-registered tasks launched
  together; the first process died mid-wave and the run was resumed.
  Seed-1 t=1200 (chunks 3901-4000, CHUNKS 4000; 97 chunks then 3998-4000
  resumed): H(1200)=-40.291452481; pre-registered descent-continues band
  [-43.0,-40.0) HIT at the lower edge; re-acceleration [-45.0,-43.0) MISS
  above by 2.71; strong easing [-40.0,-37.0) MISS below by 0.291; the new
  record is extended (H(1200) all-time minimum, old record crossed at
  t=1151.6633). Bins -0.235366, -0.236095, -0.231082, -0.224612, -0.218493,
  -0.212354, -0.206619, -0.201766, -0.225654; last-3 -0.251420; mean -0.219571
  (from -0.265267); the descent eased for eight bins then re-steepened in
  the last bin and last 3 units (0.36 above the last-3 parent -40.65, 1.23
  above the mean parent -41.52, 0.73 below the easing parent -39.56); drop
  from crest 69.4837 (238.02%), H/peak2 -1.3802; shells 3900/3950/4000: S1
  -26.7282/-28.0402/-29.5746, S2 +23.4275/+21.5426/+19.4001, S3
  -4.7835/-4.9347/-5.1837, S4 -13.5804/-13.5164/-13.3113, S5
  -1.8607/-1.6692/-1.3641, S6 -1.5717/-1.6872/-1.6967, S30+
  -9.8790/-9.7807/-9.4155, mid +1.4163/+1.0816/+0.8543; rates 3900-3950|3950-4000:
  S1 -0.0875|-0.1023, S2 -0.1257|-0.1428, S3 -0.0101|-0.0166, S4
  +0.0043|+0.0137, S5 +0.0128|+0.0203, S6 -0.0077|-0.0006, S30+
  +0.0066|+0.0243, mid -0.0223|-0.0152, total -0.2296|-0.2192; changes
  3900->4000: S1 -2.846, S2 -4.027, S3 -0.400, S4 +0.269, S5 +0.497, S6
  -0.125, S30+ +0.464, mid -0.562 (net -6.732); aux 1200: Z3w 0.997527571 HIT
  (increment +0.000061234), E 918.972 HIT (gamma 6.9874e-7 over 1170-1200,
  last 3 units 6.8621e-7; dE -18.051), wall 0.5851 HIT, d0 0.063867 HIT
  (slope 3.00e-5/unit).
  Seed-3 ext24 (chunks 1341-1380, 10.4 min): H(414)=-48.583635309;
  descent-continues band [-50.5,-48.0) HIT; easing [-48.0,-45.5) MISS below
  by 0.584; accelerating <-50.5 MISS above by 1.916; bins -0.315319,
  -0.275447, -0.281962, last-3 -0.272398, mean -0.283294; 0.95 above the
  last-3 parent (-49.53), 0.51 below the easing parent (-49.09); drop from
  crest 2 99.5404 (195.34%), H/crest2 -0.9534; aux: Z3w 0.994680127 HIT
  (+0.000093835), E 1826.130 HIT (gamma 8.5226e-7, last 6 units 8.5421e-7),
  wall 0.6042 HIT, d0ex 0.015167 MISS low by 3.3e-5 (flat); backbone vs
  seed 1 at 408/414: dZ3 -0.00021/-0.00021, dE -1.98%/-1.99%, dwall
  +0.0254/+0.0259; shells 1340/1360/1380: S1 -23.5449/-23.8954/-24.3116, S2
  +8.9433/+8.5088/+8.1245, S3 -25.8880/-26.4504/-27.0141, S4
  -10.4752/-10.7737/-11.0794, S5 +5.0235/+4.7687/+4.5966, S6
  +1.0798/+1.1282/+1.2140, S30+ -5.2319/-5.4497/-5.6806, mid
  +4.9656/+5.2435/+5.5669; S3 -1.126, S2 -0.819, S1 -0.767 drive, mid
  +0.601 offsets.
  DH-4 real texture (results/dh4_spectator_realtexture.csv, 49 lines; smooth
  analytic t=3.0 vs quench n64q_clean field_3900): all seven bands HIT.
  Smooth wall 0.0318, z3w 0.9790 reproduced; late quench wall 0.5851, local
  z3w 0.9969. op1 z3w delta_r +0.000234/+0.000409/+0.000689/+0.000932 at
  g=0.01/0.02/0.05/0.10 (the early sign flip -0.021124 is reversed;
  K_z3w 0.521 vs early 0.570); op1 wall delta_r
  +0.007907/+0.015363/+0.033762/+0.055207 (K_wall 0.998 vs early 0.978);
  op2 grad2 +0.000223/+0.001324/+0.008752/+0.024764 (6.5% below early
  0.026499); control r=0.707100 at g=0. The linear transfer law holds on two
  very different textures; the transfer coefficient is texture-independent
  at the 10% level.
  Dynamical Z3-breaking spurion (new example z3_breaking_mixing_dynamics.rs
  + recorded starts examples/z3_mixing_starts.txt 616 rows;
  results/z3_breaking_mixing_dynamics.csv 143 lines): Z3-invariant potential
  V = -1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 + (c/3) Tr Phi^3 + g |Tr(Phi P)|^2,
  11x7 grid, 8 starts per cell, vacua deduped at 1e-5; M_s = F diag(m_s)
  F^dag + y_s Phi fitted to |V_us|, |V_cb|, |V_ub|, |J| by multi-start LM.
  (The plan text said xorshift starts; the pre-registered prototype used
  numpy default_rng(7).normal*0.8 and the example reads that recorded stream
  so the prototype is reproduced exactly.) 136 vacua; best score 0.0034577
  at c=0, g=1.5, eig (-0.814165,-0.575368,-0.078018), y_u 1.735679, y_d
  0.361336, residuals (-0.019738,-0.041187,+0.000632,+0.037031), commutator
  ratio 0.919942, all eigenvalues negative; second 0.0268349 at (0,1.5);
  third 0.1306524 at (0,0); median 1.0615779; one cell <0.05, two cells
  <0.15; all seven bands HIT; 3 unit tests pass (0.49 s). The mechanism
  exists at the most anisotropic O(1) point only, with y_u/y_d = 4.80 (not
  the mass ratio); the c=0 line is a flat O(3) orbit, so the eigenvalue
  ratios are start-sampled, not predicted.
  N=160 stationarity rerun (hopfion_n160_long CHUNKS 60->90, t=45; series
  results/z3_ordering_n160_stat_series.csv): chunks 1-3 reproduce the
  registered series exactly in all printed metrics (t=0.5/1.0/1.5); chunks
  1-8 done at fold time (t=4.0: E 4409.835751583, H 0.999998626, Z3
  0.099773515, force_rms 0.003332296, max_bond 0.244978859, drift
  0.015311531); still far from a plateau; the run continues in the
  background (8-12 h).
- **Routes wave 31 (ADR-400, 2026-12-25).** Five pre-registered tasks.
  Seed-1 t=1230 (chunks 4001-4100, CHUNKS 4100, 25.4 min):
  H(1230)=-48.759515140; pre-registered re-acceleration-continues band
  [-50.0,-47.0) HIT; accelerating [-53.0,-50.0) MISS above by 1.24; easing
  [-47.0,-44.5) MISS below by 1.76; the all-time minimum is extended (every
  sample below the t=1200 record). Bins -0.264213, -0.264628, -0.278990,
  -0.288476, -0.288070, -0.280424, -0.283213, -0.290810, -0.294581; last-3
  -0.292419; mean -0.282269 (from -0.219571); the first two bins held then
  deepened monotonically to -0.295 (0.53 above the re-accel parent -49.29,
  0.93 below the last-3 parent -47.83); drop from crest 77.9518 (267.03%),
  H/peak2 -1.6703; shells 4000/4050/4100: S1 -29.5746/-31.2341/-32.8022, S2
  +19.4001/+16.8296/+14.4230, S3 -5.1837/-5.6187/-5.9840, S4
  -13.3113/-13.3164/-13.3983, S5 -1.3641/-1.0599/-0.8927, S6
  -1.6967/-1.7535/-1.8202, S30+ -9.4155/-8.9762/-8.6969, mid
  +0.8543/+0.6913/+0.4118; changes 4000->4100: S2 -4.977, S1 -3.228, S3
  -0.800, S4 -0.087, S5 +0.471, S6 -0.124, S30+ +0.719, mid -0.443 (net
  -8.468); aux 1230: Z3w 0.997566043 HIT (increment +0.000038472), E
  901.714 HIT (gamma 6.9423e-7 over 1200-1230, last 3 units 7.0275e-7; dE
  -17.258), wall 0.5856 HIT, d0 0.064867 HIT (slope 3.0e-5/unit).
  Seed-3 ext25 (chunks 1381-1420, 11.1 min): H(426)=-51.444205617;
  descent-continues band [-53.0,-50.5) HIT; easing [-50.5,-48.0) MISS below
  by 0.944; re-acceleration [-55.5,-53.0) MISS above by 1.556; bins
  -0.260453, -0.247183, -0.225892, last-3 -0.215067, mean -0.238381; on the
  easing parent (0.46 below -50.98, 0.41 above the last-3 parent -51.85);
  drop from crest 2 102.4009 (200.96%), H/crest2 -1.0096; aux: Z3w
  0.994761538 MISS low by 8.5e-6 (+0.000081411), E 1793.084 HIT (gamma
  8.4101e-7 over 414-426, last 6 units 8.4227e-7; dE -33.046), wall 0.6051
  HIT, d0ex 0.015067 MISS low by 3.3e-5; backbone vs seed 1 at 420/426:
  dZ3 -0.00022/-0.00024, dE -2.00%/-2.01%, dwall +0.0262/+0.0268; shells
  1380/1400/1420: S1 -24.3116/-24.6762/-25.1329, S2 +8.1245/+7.7321/+7.5115,
  S3 -27.0141/-27.5429/-28.0278, S4 -11.0794/-11.3806/-11.6256, S5
  +4.5966/+4.5907/+4.6718, S6 +1.2140/+1.3130/+1.4043, S30+
  -5.6806/-5.9701/-6.1753, mid +5.5669/+5.8197/+5.9298; changes 1380->1420:
  S3 -1.014, S1 -0.821, S2 -0.613, S4 -0.546, S5 +0.075, S6 +0.190, S30+
  -0.495, mid +0.363 (net -2.861).
  DH-4 spread inversion (new example examples/dh4_spread_inversion.rs;
  results/dh4_spread_inversion.csv 54 lines; realtex CSV normalised to
  UTF-8): 6/7 bands HIT, band 3 MISS via a plan-formula slip (the z3w g_req
  is 31.82 K_end / 19.01 small-g, not 0.34). Sector shapes: leptons
  0.707104564, neutrinos 0.615259, up 0.911786, down 0.788732; spread
  0.296527 (up-neutrino; ratio 1.481955, fractional 0.392377). Transfers:
  wall K_end 0.997777, K_small 1.428784; z3w 0.520670/0.871408; grad2
  0.132558/0.077044; early wall 0.977655/1.416938. Full-spread wall g_req
  0.537118/0.375091; pairwise (K_end) 0.166366, 0.370753, 0.147857, 0.537118,
  0.314223, 0.222896. At the clean_t480 wall threshold g_star=0.00151,
  delta_r=0.001543 (0.520% of the spread); at the DH-3 bound 2.1e-3,
  delta_r=0.002004 (0.676%); 10% of the spread needs g=0.037509 (linear) or
  0.043234 (quadratic); ratios 355.71 (K_end) and 248.40 (small-g) over
  g_star, 255.77 over the DH-3 bound. The texture-coupling route is closed
  as an explanation of the family-shape spread; only a sub-0.7% perturbation
  survives below g_star.
  Fine Z3 spurion scan and PMNS (new example z3_breaking_mixing_fine.rs +
  fixture examples/z3_mixing_fine_starts.txt 560 rows;
  results/z3_breaking_mixing_fine.csv 127 lines,
  results/z3_breaking_mixing_pmns.csv 141 lines): fine-scan bands 1-6 HIT:
  121 vacua; best score 0.0004567 at c=0, g=2.0, eig (-0.459230, 0.013184,
  0.888220), y_u 34.148, y_d 0.3938; second 0.0060095 at (0,1.25); c=0 cell
  best scores by g 0.1686/0.00601/0.08191/0.06939/0.000457; median 0.9215;
  cells <0.05: 2 ((0,1.25),(0,2.0)), <0.15: 4; c!=0 best 0.8037, none
  <0.15. PMNS bands 7-8 MISS via a prototype sign bug (|J| vs signed
  J=-0.02625); corrected PMNS: best score 0.0044368 at (-0.25,1.5), rank-1
  (eig 0,0,1.132782), y_e 4.82e18 eV, y_nu 3.41e-3 eV; 12 vacua <0.05, 24
  <0.15, median 0.7880; the CKM-best vacuum (0,1.5) gives PMNS 0.1950 with
  residuals (+0.2664,-0.2624,-0.0385,-0.2317); no vacuum has both scores
  <0.15 (best joint max 0.1950). The c=0 success is generic on the flat
  orientation manifold; c!=0 lifts the manifold and never fits; a single
  spurion orientation does not fit CKM and PMNS together.
  N=160 stationarity rerun resumed in a WMI-detached process (chunks 13..90;
  it survived the session): chunks 13-16 appended (t=6.5..8.0; chunk 16 E
  3886.755247432, Z3 0.197355578, force_rms 0.003189279, max_bond
  0.246139332, drift 0.015915567); no plateau; the t=35/40/45 bands and the
  stationarity verdict are PENDING the background run (~8-10 h remaining).
- **Routes wave 32 (ADR-401, 2026-12-25).** Three pre-registered tasks; the
  detached N=160 run from wave 31 kept running alongside.
  Seed-1 t=1260 (chunks 4101-4200, CHUNKS 4200, 24.7 min):
  H(1260)=-57.707601588; pre-registered steady-re-acceleration band
  [-59.0,-56.5) HIT; accelerating [-62.0,-59.0) MISS above by 1.29; easing
  [-56.5,-54.0) MISS below by 1.21; strong easing [-54.0,-51.5) MISS below
  by 3.71; the all-time minimum is extended continuously. Bins -0.279781,
  -0.269235, -0.268607, -0.274275, -0.273410, -0.287737, -0.314210,
  -0.323085, -0.341323; last-3 -0.357234; mean -0.298270 (from -0.282269);
  two flat bins then deepening over the last three bins (0.18 below the
  last-3 parent -57.53, 0.48 below mean -57.23, 0.55 below steady -57.16,
  1.55 above accel -59.26); drop from crest 86.8999 (297.68%), H/peak2
  -1.9768; shells 4100/4150/4200: S1 -32.8022/-34.4908/-36.8709, S2
  +14.4230/+12.7850/+11.1917, S3 -5.9840/-6.3818/-7.0761, S4
  -13.3983/-13.6708/-13.9442, S5 -0.8927/-0.8776/-0.8491, S6
  -1.8202/-1.8831/-1.8665, S30+ -8.6969/-8.4181/-8.1047, mid
  +0.4118/+0.0778/-0.1878; changes 4100->4200: S1 -4.069, S2 -3.231, S3
  -1.092, S4 -0.546, S5 +0.044, S6 -0.046, S30+ +0.592, mid -0.600 (net
  -8.948); aux 1260: Z3w 0.997599595 HIT (increment +0.000033552), E
  885.271 HIT (gamma 6.8662e-7 over 1230-1260, last-3 6.9853e-7; dE
  -16.443), wall 0.5859 HIT, d0 0.065767 HIT (slope 2.96e-5/unit).
  Seed-3 ext26 (chunks 1421-1460, 10.1 min): H(438)=-54.070885990;
  descent-continues band [-55.5,-53.5) HIT; easing [-53.5,-51.5) MISS below
  by 0.57; re-acceleration [-58.0,-55.5) MISS above by 1.43; bins -0.208223,
  -0.206471, -0.231906, last-3 -0.232063, mean -0.218890; flattened then
  deepened (0.18 below the last-3 parent -53.89, 0.23 above mean -54.30);
  drop from crest 2 105.0276 (206.11%), H/crest2 -1.0611; aux: Z3w
  0.994844631 HIT (+0.000083093), E 1761.086 HIT (gamma 8.4445e-7 over
  426-438, last-6 8.4723e-7; dE -31.999), wall 0.6059 HIT, d0ex 0.014767
  MISS low by 2.3e-4 (the flat line now falls at -2.5e-5/unit); backbone vs
  seed 1 at 432/438: dZ3 -0.00025/-0.00027, dE -2.05%/-2.09%, dwall
  +0.0270/+0.0277; shells 1420/1440/1460: S1 -25.1329/-25.7133/-26.4650, S2
  +7.5115/+7.6363/+7.8714, S3 -28.0278/-28.5080/-28.9859, S4
  -11.6256/-11.8479/-12.1177, S5 +4.6718/+4.6540/+4.5211, S6
  +1.4043/+1.4835/+1.5403, S30+ -6.1753/-6.3507/-6.5267, mid
  +5.9298/+5.9595/+6.0916; changes 1420->1460: S1 -1.332, S2 +0.360, S3
  -0.958, S4 -0.492, S5 -0.151, S6 +0.136, S30+ -0.351, mid +0.162 (net
  -2.627).
  Mass-preserving PMNS test (new example examples/z3_pmns_mass_test.rs;
  results/z3_pmns_mass_test.csv 144 lines; 2 unit tests pass): 7/8 bands
  HIT; band 6 median MISS (2.53e7 vs the prototype's >1e10 because the
  prototype unconstr search was weaker; minimum 718 HIT). Mass-preserving
  absolute best total 0.754146, PMNS part 0.543371 at c=0, g=1.5, eig
  (-0.544350, 0.096417, 0.833299), y_e=1.0e-6 eV (zero), y_nu=0.037436 eV,
  PMNS residuals (+0.5065, -0.4234, -0.2892, -0.1545), charged-lepton masses
  untouched, neutrino-mass deviations (-0.3080, +0.3404); second 1.515795
  at (0,0) (y_e=301.66 eV, y_nu=0.011728), third 1.680737; 0 vacua with
  mass-preserving PMNS part <0.5 (minimum 0.543371), 1 below 0.8; medians
  total 3.249930 / PMNS part 3.249860; 42 best fits with y_e<1e-3 eV.
  Unconstrained fits destroy the masses: median deviation 2.53e7, minimum
  718; ADR-400 PMNS-best vacuum 3.07e9; ADR-399 CKM-best vacuum mass-
  preserving PMNS part 3.249972 (y_e 3880.8 eV, y_nu 1.18e-15 eV),
  unconstrained 0.195022 at y_e 1.64e8 eV, deviation 1.24e5.
  N=160 detached run reached chunk 24 (t=12.0: E 3410.729153734, Z3
  0.291068254, force_rms 0.003031808, max_bond 0.250676640, drift
  0.016396556); no plateau; the t=35/40/45 bands remain PENDING.
- **Routes wave 33 (ADR-402, 2026-12-25).** Three pre-registered tasks; the
  detached N=160 run kept running alongside (chunk 50 -> 55).
  Seed-1 t=1290 (chunks 4201-4300, CHUNKS 4300, 33.9 min):
  H(1290)=-67.735222371; pre-registered re-acceleration-continues band
  [-70.5,-67.5) HIT at the upper edge; accelerating [-74.0,-70.5) MISS
  above by 2.76; easing [-67.5,-64.5) MISS below by 0.235; the all-time
  minimum is extended continuously. Bins -0.363349, -0.364089, -0.369463,
  -0.363176, -0.337305, -0.325277, -0.316807, -0.301869, -0.297015; last-3
  -0.297451; mean -0.334254 (from -0.298270); the first four bins steepened
  to a -0.369 peak then the last five eased monotonically to -0.297 (0.68
  above the last-3 parent -68.42, 1.09 below mean -66.65, 1.03 below steady
  -66.71, 2.53 below easing -65.21); drop from crest 96.9275 (332.03%),
  H/peak2 -2.3203; shells 4200/4250/4300: S1 -36.8709/-39.6686/-42.3583, S2
  +11.1917/+9.1675/+7.0109, S3 -7.0761/-7.5935/-7.6702, S4
  -13.9442/-14.1299/-14.0859, S5 -0.8491/-0.9107/-0.9832, S6
  -1.8665/-1.8243/-1.7776, S30+ -8.1047/-7.7906/-7.4406, mid
  -0.1878/-0.3593/-0.4304; changes 4200->4300: S1 -5.487, S2 -4.181, S3
  -0.594, S4 -0.142, S5 -0.134, S6 +0.089, S30+ +0.664, mid -0.243 (net
  -10.028); aux 1290: Z3w 0.997648714 HIT (increment +0.000049119), E
  868.880 HIT (gamma 7.1032e-7 over 1260-1290, last-3 7.5587e-7; dE
  -16.391), wall 0.5863 HIT, d0 0.066767 HIT (slope 3.3e-5/unit).
  Seed-3 ext27 (chunks 1461-1500, 14.6 min): H(450)=-55.855223710; easing
  band [-56.0,-54.0) HIT; descent-continues [-58.5,-56.0) MISS above by
  0.145; re-acceleration [-61.0,-58.5) MISS above by 2.64; bins -0.174866,
  -0.121024, -0.137216, last-3 -0.156689, mean -0.148695; eased past the
  easing parent (1.18 above the last-3 parent -57.03, 0.32 above easing
  -56.18); drop from crest 2 106.8120 (209.61%), H/crest2 -1.0961; aux:
  Z3w 0.994941459 HIT (+0.000096828), E 1729.614 HIT (gamma 8.6101e-7 over
  438-450, first-6 8.4897e-7, last-6 8.7305e-7; dE -31.472), wall 0.6068
  HIT, d0ex 0.014567 HIT (falling, -1.7e-5/unit); backbone vs seed 1 at
  444/450: dZ3 -0.00028/-0.00027, dE -2.15%/-2.25%, dwall +0.0282/+0.0282;
  shells 1460/1480/1500: S1 -26.4650/-26.7797/-26.8580, S2
  +7.8714/+8.1427/+8.2032, S3 -28.9859/-29.3117/-29.4647, S4
  -12.1177/-12.4458/-12.7083, S5 +4.5211/+4.3529/+4.1279, S6
  +1.5403/+1.5384/+1.4983, S30+ -6.5267/-6.6988/-6.8700, mid
  +6.0916/+6.2176/+6.2165; changes 1460->1500: S4 -0.591, S3 -0.479, S1
  -0.393, S5 -0.393, S2 +0.332, S6 -0.042, S30+ -0.343, mid +0.125 (net
  -1.784).
  Two-spurion lepton PMNS test (new example examples/z3_two_spurion_lepton.rs;
  results/z3_two_spurion_lepton.csv 278 lines; 1 unit test passes in 26.3 s):
  18,496 ordered pairs of independent charged-lepton/neutrino spurion
  orientations from the 136 ADR-399 vacua; 2 of 5 quantitative sub-bands
  MISS through the prototype's weaker LM (closeness 0.003215 vs <=0.001;
  y_e 2.79e5 above [1e3,1e5]; improvement 0.001637 vs <=0.001) and the
  qualitative conclusion is unchanged: best total 0.752509, PMNS part
  0.540156 at Phi_A (0,0.75; eig -0.788103,-0.041937,0.614113), y_e
  2.7888e5 eV, Phi_B (0,1.5; eig -0.544350,0.096417,0.833299), y_nu
  0.037436 eV; residuals (+0.5063,-0.4236,-0.2849,-0.1524,-0.0397,-0.0002,
  0,0,-0.3080,+0.3404). The best neutrino spurion is the same (0,1.5)
  vacuum as the single-spurion fit; 136 of 18,496 pairs are below 0.8 (all
  A with the best B); medians 3.250000/3.249985. The lepton failure is not
  orientation-commensurability but the neutrino spurion's shape; a new
  potential or representation would be needed.
  N=160 detached run reached chunk 55 (t=27.5: E 2027.209178116, Z3
  0.593223525, force_rms 0.002324852, max_bond 0.342017340, drift
  0.016280900); no plateau; the t=35/40/45 bands remain PENDING (~35 chunks,
  ~5.5 h at ~550 s/chunk to chunk 90).
- **Routes wave 34 (ADR-403, 2026-12-25).** Four pre-registered tasks after
  the wave-31 detached N=160 loop had completed all 90 chunks.
  N=160 FN+Z3 stationarity run completed and scored
  (examples/z3_ordering_n160_final.rs;
  results/z3_ordering_n160_final_summary.csv 28 lines; 2 unit tests pass):
  final chunk 90 t=45.0 E=1219.995504126, full-band H=0.675934692, Z3
  0.794213464, force_rms=0.001571030, max_bond=1.604624438, min_pre_norm=1.0,
  chunk_drift=0.012421237; driver criteria t=30.0 resolved=false
  topology_preserved=true. 16 scored items HIT, 3 MISS (t=40 max_bond 0.9397
  vs [0.45,0.75] MISS above by 0.19; t=45 max_bond 1.6046 vs [0.50,1.10]
  MISS above by 0.50; t=45 full-band H 0.6759 vs [0.85,0.99] MISS below by
  0.174). Chunks 1-60 reproduce the registered series exactly (0
  mismatches); t=35 E 1601.96, Z3 0.6969, force 0.001969, bond 0.5310 all
  HIT; t=40 E 1389.69, Z3 0.7509 HIT; t=45 E 1220.00, Z3 0.7942 HIT; no
  plateau (max plateau run 0; registered NO HIT); non-stationary at t=40..45
  HIT (minimum force 1.571e-3, minimum |drift| 0.012421); max_bond crosses
  0.5 at chunk 69 t=34.5; topology min_pre_norm 1.0 HIT. The Claim-15
  t=30 stationarity question is answered toward continued slow monotonic
  relaxation through t=45, not a plateau.
  Resolved low-pass Hopf charge (hopf_charge_lowpass.rs on field_60.bin and
  field_90.bin, N=160; results/z3_ordering_n160_lowpass.csv 27 lines;
  elapsed 2572.7 s and 2328.5 s): unit Hopf charge INTACT through t=45.
  t=30: full-band 0.995327, kc=2 0.041576, kc=4..64 all 1.000000. t=45:
  full-band 0.675935, kc=2 0.038859, kc=4 0.999999, kc=6..24 1.000000,
  kc=32 0.999998, kc=48 0.999964, kc=64 0.998515. 7/8 bands HIT, band (d)
  MISS above (kc=64 0.998515 vs [0.50,0.95], a stronger positive: the charge
  survives even at kc=64). The full-band decay is confined to the top band
  beyond kc=64 (Nyquist 80); the resolved charge is 1 at every cutoff at
  t=45.
  Seed-1 t=1320 (chunks 4301-4400, CHUNKS 4400, 54.9 min):
  H(1320)=-76.375382550; easing-continues band [-78.5,-75.5) HIT; strong
  easing [-75.5,-72.5) MISS above by 0.875; re-accel [-82.0,-78.5) MISS
  above by 2.12; all-time minimum extended continuously. Bins -0.307512,
  -0.320293, -0.329525, -0.331077, -0.313324, -0.293654, -0.263592,
  -0.239854, -0.234296; last-3 -0.240442; mean -0.288005 (from -0.334254);
  steepened to -0.331 then eased monotonically to -0.234 (0.28 above the
  last-3 parent -76.66, 0.36 above steady -76.74, 1.14 below easing
  -75.24); drop from crest 105.5676 (361.63%), H/peak2 -2.6163; shells
  4300/4350/4400: S1 -42.3583/-45.2365/-47.7256, S2
  +7.0109/+4.5468/+2.9153, S3 -7.6702/-7.3899/-7.0685, S4
  -14.0859/-14.0470/-14.0252, S5 -0.9832/-0.8847/-0.8011, S6
  -1.7776/-1.7434/-1.6663, S30+ -7.4406/-7.2290/-7.1717, mid
  -0.4304/-0.5567/-0.8323; changes 4300->4400: S1 -5.367, S2 -4.096, S3
  +0.602, S4 +0.061, S5 +0.182, S6 +0.111, S30+ +0.269, mid -0.402 (net
  -8.640); S2 collapsing toward zero, S3 turned positive; aux 1320: Z3w
  0.997688009 HIT (increment +0.000039295), E 853.116 HIT (gamma 7.0888e-7
  over 1290-1320, first 15 units 7.3501e-7, second 15 units 6.8275e-7; dE
  -15.764), wall 0.5863 MISS low by 1e-4, d0 0.067567 MISS low by 3.3e-5
  (slope 2.67e-5/unit).
  Seed-3 ext28 (chunks 1501-1540, 23.5 min): H(462)=-57.143604793;
  slow-descent band [-58.0,-56.5) HIT; easing-to-stall [-56.5,-55.0) MISS
  below by 0.644; re-accel [-59.5,-58.0) MISS above by 0.856; bins -0.096121,
  -0.091165, -0.115496, last-3 -0.126413, mean -0.107365; nearly on the
  easing parent (0.08 below -57.06, 0.59 above the last-3 parent -57.73);
  drop from crest 2 108.1003 (212.14%), H/crest2 -1.1214; aux: Z3w
  0.995016864 HIT (+0.000075405), E 1699.457 MISS low by 2.5 (gamma
  8.5497e-7 over 450-462, first-6 8.5573e-7, last-6 8.5422e-7; dE -30.157),
  wall 0.6074 HIT, d0ex 0.014367 HIT (falling -1.7e-5/unit); backbone vs
  seed 1 at 456/462: dZ3 -0.00027/-0.00028, dE -2.32%/-2.39%, dwall
  +0.0283/+0.0288; shells 1500/1520/1540: S1 -26.8580/-26.7144/-26.5133, S2
  +8.2032/+8.2350/+8.2188, S3 -29.4647/-29.4638/-29.4247, S4
  -12.7083/-12.9347/-13.2698, S5 +4.1279/+4.0016/+3.9332, S6
  +1.4983/+1.3973/+1.2488, S30+ -6.8700/-7.1021/-7.3738, mid
  +6.2165/+6.1534/+6.0372; changes 1500->1540: S1 +0.345, S4 -0.561, S30+
  -0.504, S6 -0.249, S5 -0.195, mid -0.179 (net -1.288); S1 turned positive,
  S4 sole large driver.
- **Routes wave 35 (ADR-404, 2026-12-26).** Four pre-registered tasks; the
  session was cut mid-wave after chunks 4402 and 1542 and both chains were
  relaunched detached from 4403/1543 (all chunks logged once).
  N=160 stationarity is resolved-carried (new example
  examples/z3_ordering_n160_resolved.rs; results/z3_ordering_n160_resolved.csv
  22 lines; 7/7 bands HIT): with the field and tangential force low-passed at
  kc=48, E48/E_full = 1.0000152 (t=30), 1.0000853, 1.0004678, 1.0022353
  (t=45) (99.78-100% of energy resolved); |Z3_48-Z3_full| <= 3.5e-5;
  |E32-E48|/E_full <= 2.7e-5; bond48(45)=0.416210 (bond_full 1.604624);
  force_48/force_full = 0.99965, 0.99868, 0.99069, 0.97753; drift_48 =
  0.031780, 0.029611, 0.026933, 0.024321 per unit t (full 0.031785,
  0.029637, 0.027078, 0.024842; ratio within 2.1%); force_48(45)=1.535723e-3
  (15x the 1e-4 plateau), drift_48(45)=0.024321 (24x the 1e-3). Wall reported
  only: full-band label wall 0.0130-0.0131, low-passed 0.170-0.198. The
  ADR-403 no-plateau verdict is resolution-robust; the missed full-band items
  were high-k tail.
  c=0 lepton manifold closed in the continuum (new example
  examples/z3_manifold_wide.rs; results/z3_manifold_wide.csv 30 lines;
  2 unit tests): Part A best total 0.332279, PMNS part 0.262245, y_e=1e-6 eV
  (at the start value, fit insensitive), y_nu=0.031386 eV, eigenvalues
  (-0.509864, 0.062063, 0.858013), residuals (+0.069191, -0.503699,
  +0.015027, -0.059325 | 0,0,0 | 0, -0.033947, +0.262452), CKM score at best
  0.667344; p10 0.332279, median 0.332320, 35/48 below 0.35, 0 below 0.15;
  F-basis diagonal deviation 2.2e-16; 5/6 bands HIT (A5 missed: 35/48 < 90%).
  Target T = U diag(m_nu) U^dag - diag(m_nu): diag (0.003690, 0.021279,
  -0.024969) eV, spread 0.046248 eV (vs m3-m2 = 0.0416), row-norm^2 ratio
  14.5679, TrT3_normalized -0.105924: the constant F-basis diagonal forced by
  Tr(Phi P)=0 forbids a c=0 PMNS fit. Part B: quartic anisotropy
  h|Tr(Phi^2 P)|^2, 48 starts, all 48 converge at h=0.75/1.5/3.0, constraints
  <= 1.6e-10; h=1.5 best 0.915795, p10 1.354607, median 3.249322, 0 below
  0.15 (h=0.75 best 0.924633; h=3.0 best 0.891790); all bands HIT; the
  equal-row-norm manifold is even farther from the target.
  Seed-1 t=1350 (chunks 4401-4500, CHUNKS 4500, 44.5 min):
  H(1350)=-83.807746503; easing-continues band [-85.0,-82.0) HIT; strong
  easing [-82.0,-79.0) MISS (value below by 1.81); re-accel [-88.0,-85.0)
  MISS (value above by 1.19); all-time minimum extended continuously. Bins
  -0.246278, -0.257629, -0.263808, -0.260415, -0.246662, -0.252729,
  -0.251609, -0.238454, -0.233203; last-3 -0.225459; mean -0.247745 (from
  -0.288005); drop from crest 113.0000 (387.09%), H/peak2 -2.8709; shells
  4400/4450/4500: S1 -47.7256/-50.5825/-53.2750, S2 +2.9153/+2.1469/+1.7486,
  S3 -7.0685/-6.8264/-6.9125, S4 -14.0252/-14.1569/-14.2088, S5
  -0.8011/-0.7992/-0.7975, S6 -1.6663/-1.5756/-1.4791, S30+
  -7.1717/-7.0874/-7.0205, mid -0.8323/-1.3176/-1.8630; changes 4400->4500:
  S1 -5.549, S2 -1.167, S3 +0.156, S4 -0.184, S5 +0.004, S6 +0.187, S30+
  +0.151, mid -1.031 (net -7.432); aux 1350: Z3w 0.997741603 HIT (increment
  +0.000053594), E 837.306 HIT (gamma 7.3777e-7; first-15 7.3288e-7,
  second-15 7.4266e-7; dE -15.810), wall 0.5868 HIT, d0 0.068467 HIT (slope
  3.0e-5/unit).
  Seed-3 t=474 (chunks 1541-1580, 17.8 min): H(474)=-57.921979299; scored
  against the registered bands the near-turn band [-58.0,-56.5) HIT,
  slow-descent [-61.5,-59.5) MISS (value above by 1.58), easing-to-stall
  [-59.5,-58.0) MISS (value above by 0.078). Erratum: the ADR-403 seed-3
  next-step parents were miscomputed (extrapolating from H0 around -59.4);
  the correct parents from H(462)=-57.143605 are last-3 -> -58.66, mean ->
  -58.43, steady -> -58.58, re-accel -> -59.54, easing -> -57.98, turn ->
  -56.90; the actual -57.922 is 0.06 below the easing parent: a stall, not a
  turn. Bins -0.081787, -0.038746, -0.054687; last-3 -0.079190; mean
  -0.064865; drop 108.8787 (213.67%), H/crest2 -1.1367; aux 474: Z3w
  0.995113433 HIT (+0.000096569), E 1669.503 MISS low by 0.50 (gamma
  8.7977e-7; first-6 8.8201e-7, last-6 8.7754e-7; dE -29.954), wall 0.6082
  HIT, d0ex 0.014067 HIT (falling -2.5e-5/unit); backbone vs seed 1 at
  468/474: dZ3 -0.00026/-0.00026, dE -2.51%/-2.61%, dwall +0.0293/+0.0299;
  shells 1540/1560/1580: S1 -26.5133/-26.0355/-25.7089, S2
  +8.2188/+8.4024/+8.7694, S3 -29.4247/-29.4009/-29.5589, S4
  -13.2698/-13.6964/-14.1296, S5 +3.9332/+3.7834/+3.6234, S6
  +1.2488/+1.1124/+1.0321, S30+ -7.3738/-7.6424/-7.8676, mid
  +6.0372/+5.9498/+5.9181; changes 1540->1580: S1 +0.804, S2 +0.551, S3
  -0.134, S4 -0.860, S5 -0.310, S6 -0.217, S30+ -0.494, mid -0.119 (net
  -0.778).
- **Routes wave 36 (ADR-405, 2026-12-26).** Three pre-registered tasks run
  sequentially after the 26 Dec PC-load incident (light deterministic example
  first, 3.6 s; seed-1 alone 21.7 min; seed-3 alone 8.7 min; no parallel
  heavy jobs, nothing left running).
  Free Hermitian spurion test (new example examples/z3_free_spurion.rs;
  results/z3_free_spurion.csv 38 lines; 3 unit tests; 3.6 s). Part A, lepton
  mass-preserving fit with ANY Hermitian Phi on the unit sphere: total
  0.000000000 (PMNS part 0.000000000; max|res| 1.561e-7), y_e = 0.999999 eV
  (start value; y_e is a flat direction, any 0..few eV is exact),
  y_nu = 0.046247 eV, eigenvalues (-0.740073, 0.071342, 0.668731), F-basis
  diagonal (0.079785, 0.460123, -0.539908): the best solution is the exact
  target Ts. 168/200 starts < 1e-3, 187 < 0.05, 192 < 0.15; p10 = median = 0.
  4/5 bands HIT; the y_e value sub-band missed HIGH (flat direction erratum:
  prototype drifted to 0.20-0.23 eV, Rust stayed at the 0.999999 start; both
  exact). Part B, joint CKM+lepton fit (14 residuals): total 0.026730571
  (CKM 0.005552559, lepton 0.021178012), y_u 0.225127, y_d 0.223435,
  y_e 1.000034 eV, y_nu 0.045095 eV, eig (-0.735360, 0.041300, 0.676417);
  residuals CKM (-0.046237, -0.041751, +0.038413, +0.0139998), lepton
  (+0.047171, -0.003399, +0.023900, -0.134375 | 1.73e-7, 4e-9, 0 | 0,
  -2.02e-7, 0 | +0.005565, -0.016813, 0); n = 120, 3 < 0.15, p10 0.165605,
  median 0.173595; 4/5 bands HIT, y_e sub-band missed (same erratum). Part C,
  target Ts invariants: Tr Ts^3 -0.105924, |Tr(Ts P)| 0.874283,
  |Tr(Ts^2 P)| 0.452929, F-basis diagonal (0.079785, 0.460123, -0.539908);
  tangent gradients of Tr Phi^3, |Tr(Phi P)|^2, |Tr(Phi^2 P)|^2 at Ts have
  singular values 0.747617, 0.948174, 1.241787 (rank 3; smallest right vector
  (-0.5590, 0.3718, -0.7411)); 5/5 bands HIT. No combination (a, g, h) makes
  the target a critical point of the three-term potential.
  Seed-1 t=1380 (chunks 4501-4600, CHUNKS 4600, 21.7 min):
  H(1380)=-88.418684595; strong-easing band [-89.5,-86.5) HIT; easing
  [-92.5,-89.5) MISS (value above by 1.08); re-accel [-96.0,-92.5) MISS
  (above by 4.08); all-time minimum extended continuously. Bins -0.205997,
  -0.189310, -0.172750, -0.160865, -0.148744, -0.137783, -0.140030,
  -0.142262, -0.123838; last-3 -0.104922; mean -0.153698 (from -0.247745);
  drop 117.6109 (402.88%), H/peak2 -3.0288; shells 4500/4550/4600: S1
  -53.2750/-55.2837/-56.6903, S2 +1.7486/+1.6829/+1.7511, S3
  -6.9125/-7.0194/-7.4143, S4 -14.2088/-14.1882/-14.0476, S5
  -0.7975/-0.9307/-1.1015, S6 -1.4791/-1.3966/-1.3109, S30+
  -7.0205/-7.0583/-7.0637, mid -1.8630/-2.2700/-2.5415; changes 4500->4600:
  S1 -3.415, S2 +0.002, S3 -0.502, S4 +0.161, S5 -0.304, S6 +0.168, S30+
  -0.043, mid -0.679 (net -4.611); aux 1380: Z3w 0.997781973 MISS low by
  8.0e-6 (+0.000040370), E 822.972399 HIT (gamma 6.9336e-7; first-15
  7.1123e-7, second-15 6.7549e-7; dE -14.333), wall 0.5873 HIT, d0 0.069667
  HIT (4.0e-5/unit).
  Seed-3 t=486 (chunks 1581-1620, 8.7 min): H(486)=-59.395609290;
  slow-descent band [-59.8,-58.3) HIT; easing [-58.3,-57.5) MISS (value
  below by 1.10); re-accel [-61.2,-59.8) MISS (above by 0.40); bins -0.117308,
  -0.152330, -0.140809, last-3 -0.080848, mean -0.122802; drop 110.3523
  (216.56%), H/crest2 -1.1656; aux 486: Z3w 0.995195534 HIT (+0.000082101),
  E 1640.230610 HIT (gamma 8.9081e-7; first-6 8.7964e-7, last-6 9.0198e-7;
  dE -29.272), wall 0.6089 HIT, d0ex 0.013867 HIT (falling -1.7e-5/unit);
  backbone vs seed 1 at 480/486: dZ3 -0.00027/-0.00027, dE -2.69%/-2.78%,
  dwall +0.0305/+0.0308; shells 1580/1600/1620: S1 -25.7089/-25.5729/-25.5265,
  S2 +8.7694/+9.0586/+9.3178, S3 -29.5589/-29.8440/-30.1459, S4
  -14.1296/-14.5014/-14.6799, S5 +3.6234/+3.4551/+3.2931, S6
  +1.0321/+0.9451/+0.8707, S30+ -7.8676/-8.1291/-8.3832, mid
  +5.9181/+5.8769/+5.8584; changes 1580->1620: S1 +0.182, S2 +0.548, S3
  -0.587, S4 -0.550, S5 -0.330, S6 -0.161, S30+ -0.516, mid -0.060 (net
  -1.474).
- **Routes wave 37 (ADR-406, 2026-12-26).** Three pre-registered tasks, run
  strictly sequentially (example 0.1 s; seed-1 alone 21.7 min; seed-3 alone
  8.7 min; nothing left running).
  Degree-4 Z3-invariant trace-ring potential (new example
  examples/z3_invariant_potential.rs + recorded coefficients
  examples/z3_potential_coeffs.txt; results/z3_invariant_potential.csv
  19 lines; 2 unit tests; 0.1 s): in the F-basis the trace-ring invariants
  are generated by L1 = Tr Phi, L2/L3 = Re/Im Tr(Phi P), x1..x3 =
  |(Phi_F)_01|^2, |(Phi_F)_02|^2, |(Phi_F)_12|^2 and the holonomy u+iv =
  (Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02); all are exactly invariant under the
  U(1)^2 torus of F-basis diagonal phase rotations. Target values: L1 = 0,
  L2 = 0.119677706, L3 = 0.866052666, x = (0.007831938, 0.022106809,
  0.215271261), u = 0.003815749, v = -0.004765706. The 78 monomials of
  degree <= 4 give a gradient matrix at Ts of rank 7, kernel dim 71,
  singular values 4.92230772, 2.92446377, 2.10005062, 1.03943158, 0.32723045,
  0.20361600, 0.07640930, 0, 0; torus invariance |dv| = 0, max generator
  difference 2.2e-16. The recorded coefficient vector a (||a|| = 1) gives
  Vtotal = sum a_i M_i - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 with Vpoly(Ts) =
  -0.151926539, Vtotal(Ts) = -0.401926539, ||grad|| = 6.831e-12, Hessian
  eigenvalues (-0.000000000, 0.000000015, 0.097358610, 0.166580638,
  0.281203762, 0.286892816, 0.311540305, 0.511085474, 3.024507964): two
  torus zeros and seven positive (min 0.097359). Flow from Ts + 0.05 d
  (4000 steps) returns to the torus orbit (dv = 0, generator distance
  3.49e-11); quartic growth at R=20: [3.786e4, 4.602e4]. 7/7 bands HIT. The
  potential is non-unique (71-dim critical family) and Ts is only a local
  minimum of this a (prototype: 25/40 random flows reach Ts, 15/40 a deeper
  minimum at V = -0.50119). The 20-term direct-linear dual-certificate no-go
  (lambda_min 0.138) is superseded by the wider polynomial ring.
  Seed-1 t=1410 (chunks 4601-4700, CHUNKS 4700, 21.7 min):
  H(1410)=-90.534095145; strong-easing band [-91.0,-88.0) HIT;
  descent-continues [-93.5,-91.0) MISS (value above the band by 0.47);
  re-accel [-96.0,-93.5) MISS (above by 3.47); turn [-88.0,-85.0) MISS
  (below by 2.53); all-time minimum extended continuously. Bins -0.102821,
  -0.093940, -0.079351, -0.065504, -0.073259, -0.073910, -0.077263,
  -0.060819, -0.042331; last-3 -0.029189; mean -0.070514 (from -0.153698);
  drop 119.7264 (410.13%), H/peak2 -3.1013; shells 4600/4650/4700: S1
  -56.6903/-57.5964/-58.1889, S2 +1.7511/+1.6972/+1.5902, S3
  -7.4143/-7.6458/-7.7950, S4 -14.0476/-13.9540/-13.9549, S5
  -1.1015/-1.2177/-1.2102, S6 -1.3109/-1.2565/-1.2035, S30+
  -7.0637/-6.9831/-6.9395, mid -2.5415/-2.7148/-2.8323; changes 4600->4700:
  S1 -1.499, S2 -0.161, S3 -0.381, S4 +0.093, S5 -0.109, S6 +0.107, S30+
  +0.124, mid -0.291 (net -2.115); aux 1410: Z3w 0.997806798 HIT (increment
  +0.000024825), E 809.785955 HIT (gamma 6.5955e-7; first-15 6.4700e-7,
  second-15 6.7211e-7; dE -13.186), wall 0.5878 HIT, d0 0.070767 HIT (slope
  3.67e-5/unit).
  Seed-3 t=498 (chunks 1621-1660, 8.7 min): H(498)=-60.904660963;
  descent-continues band [-61.2,-59.6) HIT; strong easing [-59.6,-58.8) MISS
  (value below the band by 1.30); re-accel [-62.6,-61.2) MISS (above by
  0.30); bins -0.113342, -0.143213, -0.134060, last-3 -0.117421, mean
  -0.125754; drop 111.8614 (219.52%), H/crest2 -1.1952; aux 498: Z3w
  0.995276477 HIT (+0.000080943), E 1611.068787 HIT (gamma 9.1963e-7;
  first-6 9.1771e-7, last-6 9.2156e-7; dE -29.162), wall 0.6098 HIT, d0ex
  0.013767 HIT (falling -1.7e-5/unit); backbone vs seed 1 at 492/498: dZ3
  -0.00026/-0.00027, dE -2.89%/-2.99%, dwall +0.0312/+0.0318; shells
  1620/1640/1660: S1 -25.5265/-25.6587/-25.9048, S2 +9.3178/+9.4906/+9.6316,
  S3 -30.1459/-30.2945/-30.3732, S4 -14.6799/-14.7506/-14.7927, S5
  +3.2931/+3.1253/+2.9438, S6 +0.8707/+0.7724/+0.6779, S30+
  -8.3832/-8.6843/-8.9904, mid +5.8584/+5.8504/+5.9033; changes 1620->1660:
  S1 -0.378, S2 +0.314, S3 -0.227, S4 -0.113, S5 -0.349, S6 -0.193, S30+
  -0.607, mid +0.045 (net -1.509).
- **Routes wave 38 (ADR-407, 2026-12-26).** Three pre-registered tasks, run
  strictly sequentially (example 0.2 s; seed-1 alone 21.8 min; seed-3 alone
  8.7 min; nothing left running).
  Sparse degree-4 Z3-invariant trace-ring potential (new example
  examples/z3_sparse_potential.rs; results/z3_sparse_potential.csv 21 lines;
  2 unit tests; 0.2 s): gradient matrix of the 78 monomials at Ts has rank 7
  (singular values 4.92230772, 2.92446377, 2.10005062, 1.03943158, 0.32723045,
  0.20361600, 0.07640930, 0, 0); TB orthonormality max deviation 1.1e-14;
  torus tangent norms 0.733084 and 0.789342. Xorshift support search (seed
  0x5EED_2026_1238 + k; 4000 supports per k; 3 ridge-projected samples per
  support): k=8 best lmin 2e-9; k=9 3.7e-6; k=10 0.0; k=11 1.1e-8 (no PD
  support); k=12 best lmin 0.001492965 (FOUND). Support [7, 8, 14, 19, 25,
  37, 51, 62, 69, 72, 74, 77] = L2L3, L3L3, L1L1L3, L2L2L3, L2x1, L1L1L2L3,
  L1L2x1, L2L3x3, x2x2, L1u, L2u, L3v with coefficients 7:-0.0553, 8:0.0019,
  14:0.5146, 19:0.2300, 25:0.0240, 37:-0.6216, 51:-0.5232, 62:0.0010,
  69:0.0230, 72:0.1285, 74:-0.0385, 77:0.0066. Transverse eigenvalues
  0.001493, 0.002800, 0.003970, 0.004658, 0.591803, 2.287602; full 9x9
  Hessian eigenvalues 0, 0, 0.001493, 0.002796, 0.003970, 0.004658, 0.589420,
  2.010924, 2.287602; FD gradient norm 3.377e-10; Vpoly(Ts) = -0.001426485,
  Vtotal(Ts) = -0.251426485; growth at R=20 in [2.217e4, 6.101e4]. All 6
  bands HIT. (The untracked source and CSV vanished mid-wave while the chains
  ran; the repo is shared with another actor that also added
  .github/workflows/ci.yml. Both files were regenerated and the rerun
  reproduced the output.)
  Seed-1 t=1440 (chunks 4701-4800, CHUNKS 4800, 21.8 min):
  H(1440)=-90.819121732; decelerating-descent band [-92.5,-90.5) HIT; all
  other bands MISS; quadratic-refined extrema: local minimum chunk 4722
  t=1416.47 H=-90.61574, local maximum chunk 4750 t=1425.06 H=-90.54789 (the
  descent turned around, rose +0.068 over 8.6 units, then fell again). Bins
  -0.016453, -0.008562, +0.007838, +0.012007, +0.002734, -0.005719, -0.024253,
  -0.025650, -0.022718; last-3 -0.014055; mean -0.009501 (from -0.070514).
  Every sample of the window lies below the t=1410 record; drop 120.0114
  (411.11%), H/peak2 -3.1111; shells 4700/4750/4800: S1
  -58.1889/-58.5616/-59.3227, S2 +1.5902/+1.6938/+1.7472, S3
  -7.7950/-7.8159/-7.6216, S4 -13.9549/-13.8767/-13.8216, S5
  -1.2102/-1.2629/-1.4319, S6 -1.2035/-1.1337/-1.0703, S30+
  -6.9395/-6.8234/-6.6098, mid -2.8323/-2.7675/-2.6884; changes 4700->4800:
  S1 -1.134, S2 +0.157, S3 +0.173, S4 +0.133, S5 -0.222, S6 +0.133, S30+
  +0.330, mid +0.144 (net -0.285); aux 1440: Z3w 0.997841507 HIT (increment
  +0.000034709), E 796.380364 HIT (gamma 6.9291e-7; first-15 6.9173e-7,
  second-15 6.9408e-7; dE -13.406), wall 0.5883 HIT, d0 0.071767 HIT (slope
  3.33e-5/unit).
  Seed-3 t=510 (chunks 1661-1700, 8.7 min): H(510)=-61.228981132;
  strong-easing band [-61.6,-60.5) HIT; steady-descent [-63.2,-61.6) MISS
  (value above the band by 0.37); turning [-60.5,-59.5) MISS (below by 0.73);
  quadratic-refined extrema: local minimum chunk 1681 t=504.27 H=-61.13636,
  local maximum chunk 1687 t=506.20 H=-61.11980. Bins -0.056094, -0.012096,
  -0.002529; last-3 -0.032001; mean -0.027027 (from -0.125754); every sample
  below the t=498 record; drop 112.1857 (220.16%), H/crest2 -1.2016; aux 510:
  Z3w 0.995353922 HIT (+0.000077445), E 1581.869500 HIT (gamma 9.5479e-7;
  first-6 9.4134e-7, last-6 9.6823e-7; dE -29.199), wall 0.6107 HIT, d0ex
  0.013767 MISS high by 6.7e-5 (flat); backbone vs seed 1 at 504/510: dZ3
  -0.00028/-0.00028, dE -3.10%/-3.20%, dwall +0.0324/+0.0328; shells
  1660/1680/1700: S1 -25.9048/-25.8828/-25.7941, S2
  +9.6316/+9.8188/+10.0067, S3 -30.3732/-30.3382/-30.1189, S4
  -14.7927/-14.8563/-14.9254, S5 +2.9438/+2.8722/+2.7904, S6
  +0.6779/+0.5748/+0.4357, S30+ -8.9904/-9.2797/-9.5421, mid
  +5.9033/+5.9552/+5.9187; changes 1660->1700: S1 +0.111, S2 +0.375, S3
  +0.254, S4 -0.133, S5 -0.153, S6 -0.242, S30+ -0.552, mid +0.015 (net
  -0.324).
- **Routes wave 39 (ADR-408, 2026-12-26).** Three pre-registered tasks, run
  strictly sequentially (example 0.3 s; seed-1 alone 21.7 min; seed-3 alone
  8.7 min). Also committed the shared-repo CI workflow .github/workflows/ci.yml
  (d614519e; GitHub Actions run 51988501946 = success).
  Cubic degree-3 potential (new example examples/z3_cubic_potential.rs +
  recorded coefficients examples/z3_cubic_coeffs.txt; results/z3_cubic_potential.csv
  18 lines; 2 unit tests; 0.3 s): degree <= 2 has 12 monomials and gradient
  rank 6 at Ts (singular values 2.455413, 2.300676, 1.644300, 0.656157,
  0.210270, 0.125155, 0, 0, 0; kernel 6): 20000 kernel samples give best
  transverse lmin6 1e-9 (no strict minimum possible). Degree <= 3 has 33
  monomials and rank 7 (singular values 3.710615, 2.674760, 1.917592,
  0.870578, 0.280876, 0.173133, 0.057524, 0, 0; kernel 26). The recorded
  fixture b (||b|| = 1) gives Vtotal = Vpoly - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2
  with FD gradient 1.24e-10 at Ts and full 9x9 Hessian eigenvalues
  (-0.000000, -0.000000, 0.041852, 0.041852, 0.075313, 0.109657, 0.469569,
  0.477931, 2.331284): 2 torus zeros, 7 positive, smallest 0.041852 (largest
  margin yet: sparse 12-term degree-4 0.001493; 78-term degree-4 0.097359).
  Transverse 6: 0.041852, 0.064247, 0.077060, 0.109714, 0.469616, 0.477931;
  radial entry 2.307037; Vpoly(Ts) = -0.089469750, Vtotal(Ts) = -0.339469750;
  growth at R=20 in [3.947e4, 4.023e4]. Random cubic kernel samples (20000):
  lmin6 0.016348731, total lmin7 0.016246450 (adding the radial term Hessian
  2 u u^T). All 6 bands HIT. The Vpoly-only Hessian of the transverse-optimal
  cubic has an eigenvalue -0.08514; the radial term is essential to the
  full-Hessian positivity.
  Seed-1 t=1470 (chunks 4801-4900, CHUNKS 4900, 21.7 min):
  H(1470)=-90.617810236; easing-to-a-stall band [-91.0,-90.0) HIT;
  descent-continues [-92.5,-91.0) MISS (value above the band by 0.38);
  turn up [-90.0,-88.5) MISS (below by 0.62); re-accel [-94.0,-92.5) MISS.
  Quadratic-refined extrema: local minimum chunk 4811 t=1443.29 H=-90.836397
  (new all-time minimum), local maximum chunk 4879 t=1463.73 H=-90.565444
  (rise +0.271), then renewed descent. 72/100 samples of the window lie above
  the t=1440 record; the window minimum -90.836397 is the new all-time
  record. Bins -0.004963, +0.002847, +0.005745, +0.018972, +0.021596,
  +0.023140, +0.015423, +0.002496, -0.004416; last-3 -0.013803; mean +0.006710
  (from -0.009501); drop 119.8101 (410.42%), H/peak2 -3.1042; shells
  4800/4850/4900: S1 -59.3227/-60.2687/-61.1397, S2 +1.7472/+2.0156/+1.9433,
  S3 -7.6216/-7.3708/-7.0132, S4 -13.8216/-13.6266/-13.3300, S5
  -1.4319/-1.5146/-1.5786, S6 -1.0703/-1.0086/-0.9218, S30+
  -6.6098/-6.3205/-6.0380, mid -2.6884/-2.6014/-2.5398; changes 4800->4900:
  S1 -1.817, S2 +0.196, S3 +0.608, S4 +0.492, S5 -0.147, S6 +0.148, S30+
  +0.572, mid +0.149 (net +0.201); aux 1470: Z3w 0.997866826 HIT (increment
  +0.000025319), E 783.526040 HIT (gamma 6.8668e-7; first-15 6.6885e-7,
  second-15 7.0451e-7; dE -12.854), wall 0.5883 HIT, d0 0.072667 MISS low by
  3.3e-5 (slope 3.0e-5/unit).
  Seed-3 t=522 (chunks 1701-1740, 8.7 min): H(522)=-59.720290948; rebound
  band >-59.9 HIT; turning-up [-60.6,-59.9) MISS (above by 0.18);
  slow-descent [-62.2,-61.3) MISS (above by 1.58). Quadratic-refined
  extremum: local minimum chunk 1704 t=511.2 H=-61.243147 (new all-time
  minimum); sharp upturn +1.509 over the window. Bins +0.028112, +0.120613,
  +0.177470; last-3 +0.198121; mean +0.125724 (from -0.027026); drop 217.20%,
  H/crest2 -1.1720; aux 522: Z3w 0.995432025 HIT (+0.000078103), E
  1554.129143 HIT (gamma 9.4031e-7; first-6 9.3900e-7, last-6 9.4163e-7;
  dE -27.740), wall 0.6115 HIT, d0ex 0.013867 HIT (flat); backbone vs seed 1
  at 516/522: dZ3 -0.00027/-0.00026, dE -3.30%/-3.41%, dwall +0.0331/+0.0337;
  shells 1700/1720/1740: S1 -25.7941/-25.7155/-25.6795, S2
  +10.0067/+10.2925/+11.0091, S3 -30.1189/-29.6644/-29.0777, S4
  -14.9254/-14.9344/-14.8907, S5 +2.7904/+2.7469/+2.7857, S6
  +0.4357/+0.3749/+0.3502, S30+ -9.5421/-9.7091/-9.8483, mid
  +5.9187/+5.7767/+5.6310; changes 1700->1740: S1 +0.115, S2 +1.002, S3
  +1.041, S4 +0.035, S5 -0.005, S6 -0.086, S30+ -0.306, mid -0.288 (net
  +1.509).
- **Routes wave 40 (ADR-409, 2026-12-27).** Four pre-registered tasks, run
  strictly sequentially (joint-cubic 0.1 s; cubic-sparse 20.8 s; seed-1 alone
  21.7 min; seed-3 alone 8.7 min).
  Joint-orientation cubic potential (new example examples/z3_joint_cubic.rs +
  fixture examples/z3_joint_cubic_fixture.txt; results/z3_joint_cubic.csv
  19 lines; 2 unit tests; 0.1 s): the joint CKM+lepton optimal orientation u_j
  (joint total 0.026730570 = CKM 0.005552567 + lepton 0.021178004; yukawas
  yu 0.225127593368, yd 0.223435221558, y_e 0.004524 eV flat, y_nu
  0.0450949978594 eV) is a strict local minimum of a degree-3 Z3-invariant
  trace-ring potential (33 monomials, recorded b, ||b|| = 1). G3 at u_j: rank
  7, singular values 3.608646, 2.640233, 1.903191, 0.876849, 0.313783,
  0.126961, 0.059899, 0, 0; torus tangent norms 0.822166 and 0.727567 (dot
  -0.315427); TB6 orthonormality deviation 2.2e-16. Fixture b: FD gradient
  norm 7.850e-11; full 9x9 Hessian eigenvalues 0.000000, 0.000000, 0.027320,
  0.027320, 0.027320, 0.356800, 0.548949, 0.550463, 2.335639 (2 torus zeros,
  7 positive); radial entry 2.276622; Vpoly(u_j) -0.070403775, Vtotal(u_j)
  -0.320403775; random ridge kernel samples (20000) best lmin7 0.009442228;
  growth at R=20 in [3.757e4, 4.117e4]. All six bands HIT. The joint optimum
  is global (1200-start scipy check: p10 0.0267, 455/1200 starts < 0.05).
  Sparse cubic potential (new example examples/z3_cubic_sparse.rs;
  results/z3_cubic_sparse.csv 32 lines; 2 unit tests; 20.8 s): search k=5..12
  all best lmin7 <= 3.07e-7; k=13 best 0.003602587 at support [1, 2, 4, 6, 9,
  11, 13, 15, 21, 27, 29, 31, 32]. Reduction (drop/swap hill-climb with
  eigenvector ascent): drops 1, 4, 15 -> k=10 lmin 0.031110; swaps 6->18,
  11->1, 1->7 -> 0.032798; drop 2 -> k=9 0.000793; swaps 13->14, 18->6,
  14->13, 21->20, 13->3 -> final k=9 support [3, 6, 7, 9, 20, 27, 29, 31, 32]
  (L1L1, L2L2, L2L3, x1, L2L3L3, L2x3, L3x2, u, v), lmin7 0.004756830
  (seed_ctr 4829); coefficients 3:+0.016627, 6:+0.817840, 7:-0.458258,
  9:+0.082009, 20:+0.260990, 27:+0.024930, 29:+0.033547, 31:-0.131509,
  32:+0.164250; FD gradient 5.551e-11; full 9x9 Hessian 2 zeros + 7 positive
  (0.004757, 0.044093, 0.099763, 0.111269, 0.114046, 1.951181, 2.549970);
  Vpoly -0.011713723, Vtotal -0.261713723; growth R=20 in [3.955e4, 4.066e4].
  All four bands HIT; the Python prototype and the Rust FD run agreed on the
  entire sequence. The sparse 9-term cubic belongs to Ts, not u_j.
  Seed-1 t=1500 (chunks 4901-5000, CHUNKS 5000, 21.7 min):
  H(1500)=-91.760977379; descent-continues band [-92.3,-90.8) HIT; all other
  bands MISS (easing-to-stall below by 0.96; turn up below by 1.96;
  re-acceleration above by 0.54). Monotone descent through the window (no
  extremum; bins -0.029692, -0.045941, -0.045264, -0.035706, -0.041900,
  -0.032912, -0.026226, -0.035828, -0.042563; last-3 -0.047361; mean -0.038106
  from +0.006710); crossed the previous all-time record -90.836397 (t=1443.29)
  at chunk 4921 t=1476.3 (H=-90.850972); H(1500)=-91.760977 is the new minimum.
  Drop 120.9532 (414.33%), H/peak2 -3.1433. Shells 4900/4950/5000: S1
  -61.1397/-61.4910/-61.3944, S2 +1.9433/+1.3370/+0.8490, S3
  -7.0132/-6.8139/-6.8715, S4 -13.3300/-13.1561/-12.9547, S5
  -1.5786/-1.7435/-1.9240, S6 -0.9218/-0.8667/-0.8457, S30+
  -6.0380/-5.8367/-5.7634, mid -2.5398/-2.6356/-2.8562; changes 4900->5000:
  S1 -0.255, S2 -1.094, S3 +0.142, S4 +0.375, S5 -0.345, S6 +0.076, S30+
  +0.275, mid -0.316 (net -1.143). S2 is now the largest negative driver.
  Aux 1500: Z3w 0.997903003 HIT (increment +0.000036177), E 769.698459 HIT
  (gamma 7.6428e-7; first-15 7.4784e-7, second-15 7.8072e-7; dE -13.828),
  wall 0.5881 MISS low by 1e-4, d0 0.073467 HIT (slope 2.67e-5/unit).
  Seed-3 t=534 (chunks 1741-1780, 8.7 min): H(534)=-57.865280651;
  rebound-continues band [-58.0,-56.5) HIT; accelerating rebound [-56.5,-55.0)
  MISS (below by 1.37); easing rebound [-59.0,-58.0) MISS (above by 1.13).
  Bins +0.182358, +0.165348, +0.122946; last-3 +0.139850; mean +0.154584;
  monotone rise; drop 108.8220 (213.56%), H/crest2 -1.1356. Aux 534: Z3w
  0.995498266 MISS low by 1.7e-6 (+0.000066241), E 1528.220111 HIT (gamma
  9.0907e-7; first-6 9.1600e-7, last-6 9.0214e-7; dE -25.909), wall 0.6124
  HIT, d0ex 0.013867 HIT (flat); backbone vs seed 1 at 528/534: dZ3
  -0.00027/-0.00027, dE -3.50%/-3.57%, dwall +0.0344/+0.0349; shells
  1740/1760/1780: S1 -25.6795/-25.7199/-25.8140, S2
  +11.0091/+11.7746/+12.4393, S3 -29.0777/-28.4921/-27.9324, S4
  -14.8907/-14.7489/-14.5961, S5 +2.7857/+2.8040/+2.7485, S6
  +0.3502/+0.3183/+0.2475, S30+ -9.8483/-10.0144/-10.1476, mid
  +5.6310/+5.4144/+5.1895; changes 1740->1780: S1 -0.134, S2 +1.430, S3
  +1.145, S4 +0.295, S5 -0.037, S6 -0.103, S30+ -0.299, mid -0.442 (net
  +1.855).
- **Routes wave 41 (ADR-410, 2026-12-27).** Four pre-registered tasks, run
  strictly sequentially (joint-cubic-sparse 33.7 s; cubic-landscape 0.6 s;
  seed-1 alone 22.1 min; seed-3 alone 8.7 min).
  Sparse cubic potential for u_j (new example examples/z3_joint_cubic_sparse.rs;
  results/z3_joint_cubic_sparse.csv 31 lines; 2 unit tests; 33.7 s): search
  k=5..11 all best lmin7 <= 2.2e-8; k=12 best 0.002016032 at support
  [0, 2, 3, 11, 19, 20, 21, 24, 25, 26, 31, 32]. Reduction: drop 0 -> 0.004036,
  swap 2->7 -> 0.004268, drop 20 -> k=10 0.003274, swaps 3->13 0.003291,
  11->27 0.003372, 21->20 0.004121, 25->9 0.004566, 19->6 0.005222, 24->0
  0.005235, 26->10 0.011683, 0->4 0.011736; final support [4, 6, 7, 9, 10, 13,
  20, 27, 31, 32] = L1L2, L2L2, L2L3, x1, x2, L1L1L2, L2L3L3, L2x3, u, v,
  k=10, lmin 0.011736256 (seed_ctr 5191); coefficients 4:+0.001264,
  6:+0.652347, 7:-0.453638, 9:+0.038996, 10:+0.293752, 13:+0.035829,
  20:+0.267411, 27:+0.035043, 31:-0.299437, 32:+0.342288. Verification: FD
  gradient 5.551e-11; full 9x9 Hessian 2 torus zeros + 7 positive (0.011736,
  0.030418, 0.053701, 0.334501, 0.337707, 1.755367, 2.252975); Vpoly
  -0.013064570, Vtotal -0.263064570; growth R=20 in [3.959e4, 4.032e4]. All
  four bands HIT. The numpy prototype found the sibling 10-term support with
  16 instead of 4 (lmin 0.011735780); both have rank 7, kernel dim 3.
  Cubic landscape of the recorded Ts potential (new example
  examples/z3_cubic_landscape.rs; results/z3_cubic_landscape.csv 18 lines;
  1 unit test; 0.6 s): Vtotal(u0) = -0.339469750, FD gradient 1.241e-10. 200
  xorshift flows (seed 0x5EED_2026_1242), 3000 steps, lr 0.05: 192 within 1e-4
  of V0, 199 within 1e-3, 0 deeper; min V = -0.339469750, max -0.337282814;
  163 flows within generator distance 1e-3 and 190 within 1e-2 of Ts; 8
  outliers (starts 51, 56, 93, 101, 134, 142, 158, 161) all still descending
  at the step cap (gap 1.129e-3..6.682e-3); n gap < 1e-6: 3, gap >= 1e-4: 32,
  gap >= 1e-3: 10. All six bands HIT. No deeper minimum of the ADR-406
  quartic type appears in the recorded Ts cubic; numerical evidence that Ts is
  its global minimum.
  Seed-1 t=1530 (chunks 5001-5100, CHUNKS 5100, 22.1 min):
  H(1530)=-94.678549413; re-acceleration band [-95.2,-93.8) HIT; all other
  bands MISS (descent-continues below by 0.88; easing below by 2.38; plunge
  above by 0.52). Monotone accelerating descent (no extremum): bins -0.055525,
  -0.071861, -0.078840, -0.085786, -0.094188, -0.103848, -0.109754, -0.113156,
  -0.127959; last-3 -0.140125; mean -0.097252 (from -0.038106); every sample
  below the t=1500 record; drop 123.8708 (424.33%), H/peak2 -3.2433; shells
  5000/5050/5100: S1 -61.3944/-61.3595/-61.6665, S2 +0.8490/+0.2139/-0.6693,
  S3 -6.8715/-7.0778/-7.4570, S4 -12.9547/-12.8811/-12.8833, S5
  -1.9240/-2.0205/-1.9892, S6 -0.8457/-0.8348/-0.8259, S30+
  -5.7634/-5.8577/-5.9670, mid -2.8562/-3.0875/-3.2203; changes 5000->5100:
  S1 -0.272, S2 -1.518, S3 -0.585, S4 +0.071, S5 -0.065, S6 +0.020, S30+
  -0.204, mid -0.364 (net -2.918); S2 is the largest negative driver, S30+
  is now negative too. Aux 1530: Z3w 0.997923833 HIT (increment +0.000020830),
  E 759.152747 HIT (gamma 6.0160e-7; first-15 6.4386e-7, second-15 5.5934e-7;
  dE -10.546), wall 0.5881 HIT, d0 0.074267 HIT (slope 2.67e-5/unit).
  Seed-3 t=546 (chunks 1781-1820, 8.7 min): H(546)=-54.729648342;
  accelerating-rebound band [-55.5,-54.0) HIT; rebound-continues MISS (value
  above the band by 0.77); easing-rebound MISS (above by 2.07); bins +0.179635,
  +0.237404, +0.286261; last-3 +0.358922; mean +0.261303 (from +0.154584);
  monotone accelerating rebound; drop 105.6864 (207.40%), H/crest2 -1.0740;
  aux 546: Z3w 0.995570705 HIT (+0.000072439), E 1504.307549 HIT (gamma
  8.6681e-7; first-6 8.7023e-7, last-6 8.6338e-7; dE -23.913), wall 0.6129
  HIT, d0ex 0.013967 HIT (rising); backbone vs seed 1 at 540/546: dZ3
  -0.00029/-0.00028, dE -3.60%/-3.68%, dwall +0.0353/+0.0356; shells
  1780/1800/1820: S1 -25.8140/-25.7382/-25.4559, S2
  +12.4393/+13.1546/+14.0299, S3 -27.9324/-27.2595/-26.5215, S4
  -14.5961/-14.4436/-14.2785, S5 +2.7485/+2.6615/+2.6690, S6
  +0.2475/+0.1423/+0.0550, S30+ -10.1476/-10.2119/-10.1924, mid
  +5.1895/+5.0523/+4.9649; changes 1780->1820: S1 +0.358, S2 +1.591, S3
  +1.411, S4 +0.318, S5 -0.080, S6 -0.192, S30+ -0.045, mid -0.225 (net
  +3.137).
- **Routes wave 42 (ADR-411, 2026-12-27).** Four pre-registered tasks, run
  strictly sequentially (joint-landscape 0.5 s; sparse-landscape 0.6 s;
  seed-1 alone 22.2 min; seed-3 alone 8.7 min).
  Landscape of the recorded 33-term joint u_j cubic (new example
  examples/z3_joint_landscape.rs; results/z3_joint_landscape.csv 25 lines;
  1 unit test; 0.5 s): norm_u = 1.000000000000, norm_b = 1.000000000000,
  V0 = -0.320403775, FD gradient 7.850e-11. 200 xorshift flows (seed
  0x5EED_2026_1244, ITERS 3000, lr 0.05): n(|V-V0| < 1e-4) = 32,
  n(|V-V0| < 1e-3) = 32, n_deeper = 168; min V = -1.005591328, max
  -0.320399095; dist < 1e-3 for 23, < 1e-2 for 32; gap < 1e-6 for 168,
  >= 1e-4 for 3, >= 1e-3 for 0; clusters: -1.005591 n=104 (converged),
  -0.988971 n=64 (converged), -0.320404 n=32 (still descending at the cap).
  All six bands HIT. u_j is a local minimum only: 168/200 starts fall into
  two minima about 3.1x deeper; the u_j basin is 32/200 (~16%).
  Landscape of the recorded sparse cubic potentials (new example
  examples/z3_sparse_landscape.rs; results/z3_sparse_landscape.csv 35 lines;
  1 unit test; 0.6 s): coefficients parsed from the recorded CSVs
  (final,coeffs rows, rounded 6 decimals) and renormalised. 9-term Ts
  (raw_norm 0.999999979582, V0 -0.261713676, grad 5.233e-7, seed
  0x5EED_2026_1245): n(|V-V0| < 1e-4) = 99, n_deeper = 101, min V
  -0.472347491, max -0.261651150, dist < 1e-3 for 2, < 1e-2 for 8, gap
  < 1e-6 for 101, >= 1e-4 for 93, >= 1e-3 for 4; clusters -0.472347 n=101
  (converged) and -0.261690 n=99. 10-term u_j (raw_norm 1.000000265296,
  V0 -0.263064576, grad 1.634e-7, seed 0x5EED_2026_1246): n(|V-V0| < 1e-4)
  = 99, < 1e-3 = 102, n_deeper = 98, min V -0.508024601, max -0.262929140,
  dist < 1e-3 for 0, < 1e-2 for 53, gap < 1e-6 for 98, >= 1e-4 for 97,
  >= 1e-3 for 4; clusters -0.508025 n=98 (converged) and -0.263053 n=102.
  All six bands HIT. Both sparse potentials have deeper competing minima
  reached by about half of random starts. Together: only the 33-term Ts
  cubic (ADR-408/410) has its target as the global minimum in the sampled
  flows; parsimony and the joint-orientation potential cost globality.
  Seed-1 t=1560 (chunks 5101-5200, CHUNKS 5200, 22.2 min):
  H(1560)=-98.424321022; re-acceleration-continues band [-100.5,-97.5) HIT;
  all other bands MISS (easing below by 0.92; accelerating above by 2.08).
  Monotone descent (no extremum): bins -0.140787, -0.126709, -0.125859,
  -0.130337, -0.118272, -0.116710, -0.123941, -0.117257, -0.123759; last-3
  -0.123082; mean -0.124859 (from -0.097252); every sample below the t=1530
  record; drop 127.6166 (437.16%), H/peak2 -3.3716; shells 5100/5150/5200:
  S1 -61.6665/-62.4966/-63.5291, S2 -0.6693/-1.3284/-1.5507, S3
  -7.4570/-7.9444/-8.4532, S4 -12.8833/-12.7780/-12.7000, S5
  -1.9892/-1.8893/-1.8265, S6 -0.8259/-0.8745/-0.9531, S30+
  -5.9670/-5.9966/-6.0092, mid -3.2203/-3.3057/-3.4025; changes 5100->5200:
  S1 -1.863, S2 -0.881, S3 -0.996, S4 +0.183, S5 +0.163, S6 -0.127, S30+
  -0.042, mid -0.182 (net -3.746). Aux 1560: Z3w 0.997947000 HIT (increment
  +0.000023167), E 749.661798 HIT (gamma 5.5590e-7; first-15 5.6577e-7,
  second-15 5.4602e-7; dE -9.491), wall 0.5880 HIT, d0 0.075267 HIT (slope
  3.33e-5/unit).
  Seed-3 t=558 (chunks 1821-1860, 8.7 min): H(558)=-49.648327607;
  accelerating-rebound band [-50.0,-48.5) HIT; strong-rebound [-51.8,-50.0)
  MISS (value above by 0.352); very strong rebound >-48.5 MISS (below by
  1.152); bins +0.402547, +0.433529, +0.440510; last-3 +0.421705; mean
  +0.423443 (from +0.261303); monotone accelerating rise; drop 100.6051
  (197.43%), H/crest2 -0.9743; aux 558: Z3w 0.995626697 MISS low by 3.3e-6
  (+0.000055992), E 1481.344943 HIT (gamma 8.5871e-7; first-6 8.5033e-7,
  last-6 8.6709e-7; dE -22.963), wall 0.6135 HIT, d0ex 0.014067 HIT
  (rising); backbone vs seed 1 at 552/558: dZ3 -0.00029/-0.00029, dE -3.76%
  /-3.89%, dwall +0.0359/+0.0363; shells 1820/1840/1860: S1
  -25.4559/-24.8930/-24.1837, S2 +14.0299/+14.9755/+15.9003, S3
  -26.5215/-25.8836/-25.3863, S4 -14.2785/-13.9857/-13.6935, S5
  +2.6690/+2.7192/+2.7523, S6 +0.0550/-0.0039/-0.0223, S30+
  -10.1924/-10.0953/-9.9928, mid +4.9649/+4.9280/+4.9777; changes 1820->1860:
  S1 +1.272, S2 +1.870, S3 +1.135, S4 +0.585, S5 +0.083, S6 -0.077, S30+
  +0.200, mid +0.013 (net +5.081).
- **Routes wave 43 (ADR-412, 2026-12-27).** Three pre-registered tasks, run
  strictly sequentially (joint-global 1.7 s; seed-1 alone 21.7 min; seed-3
  alone 8.9 min). Global-minimum cubic at the joint-optimal orientation u_j
  (new example examples/z3_joint_global.rs with fixture
  examples/z3_joint_global_coeffs.txt; results/z3_joint_global.csv 22 lines;
  1 unit test; 1.7 s): the ADR-411 iterative lift candidate b (||b|| =
  1.000000000000, 33-term support) has Vtotal(u_j) = -0.401352713, FD
  gradient 1.923e-10 and 9x9 Hessian eigenvalues 0, 0, 0.003036, 0.102135,
  0.107346, 0.157558, 1.369645, 2.498020, 4.021139 (0 negative, the 2
  structural U(1)^2 zeros, 7 positive). Lift over the 26-dim cubic critical
  family at u_j: round 0 (2 representatives: V=-1.005591, -0.988971) gave new
  deeper minima (-1.441455, -1.016922); round 1 with 4 representatives gave b
  (margins 1.467597, 0.662426, 1.114904, 0.709318; proxy margin 0.66243,
  eigmin 0.00304). 200 xorshift flows per seed (ITERS 3000, lr 0.05):
  seeds 0x5EED_2026_1244 / 0x1111 / 0x2222: n(|V-V0| < 1e-4) = 147/145/138,
  n(|V-V0| < 1e-3) = 179/174/173, n_deeper = 0/0/0, min V =
  -0.401352713/-0.401352712/-0.401352712, max V = -0.382054107 (all three);
  clusters -0.401293 n=176, -0.400604 n=3, -0.382054 n=21 (s1); -0.401295
  n=173, -0.400582 n=1, -0.382054 n=26 (s2); -0.401289 n=172, -0.400704 n=1,
  -0.400140 n=1, -0.382054 n=26 (s3); gap < 1e-6 for 21/26/26, >= 1e-4 for
  161/158/156. All five bands HIT. Across 600 flows: 430 (71.7%) within 1e-4
  of V(u_j), 73 (12.2%) at the shallow secondary minimum V = -0.382054 (4.8%
  above V(u_j), all converged), 97 (16.2%) still slowly descending in the u_j
  basin at the step cap; nothing deeper. The two flat directions are
  structural; globality is over sampled flows only.
  Seed-1 t=1590 (chunks 5201-5300, CHUNKS 5300, 21.7 min):
  H(1590)=-101.374102138; easing band [-101.5,-99.0) HIT; all other bands
  MISS (re-accel above by 0.126; accelerating above by 2.63; strong easing
  below by 2.37; turn below by 4.87; plunge above by 6.63). Monotone descent
  that slows (no extremum): bins -0.124050, -0.124234, -0.122550, -0.117050,
  -0.114203, -0.096003, -0.078494, -0.081844, -0.067496; last-3 -0.050166;
  mean -0.098326 (from -0.124859); every sample below the t=1560 record
  (max -98.461740); new record; drop 130.5664 (447.26%), H/peak2 -3.4726;
  shells 5200/5250/5300: S1 -63.5291/-65.0476/-66.4161, S2
  -1.5507/-1.5475/-1.5421, S3 -8.4532/-8.7063/-8.6445, S4
  -12.7000/-12.6607/-12.5759, S5 -1.8265/-1.8289/-1.8415, S6
  -0.9531/-1.0002/-0.9788, S30+ -6.0092/-5.9504/-5.7932, mid
  -3.4025/-3.4942/-3.5820; changes 5200->5300: S1 -2.887, S2 +0.009, S3
  -0.191, S4 +0.124, S5 -0.015, S6 -0.026, S30+ +0.216, mid -0.180 (net
  -2.950). Aux 1590: Z3w 0.997970105 HIT (increment +0.000023105), E
  740.227527 HIT (gamma 5.6668e-7; first-15 5.5527e-7, second-15 5.7808e-7;
  dE -9.4343; last-3 gamma 5.8204e-7), wall 0.5879 HIT, d0 0.076167 HIT
  (slope 3.00e-5/unit).
  Seed-3 t=570 (chunks 1861-1900, 8.9 min): H(570)=-44.893364248;
  rebound-continues band [-45.5,-43.8) HIT; all other bands MISS (accelerating
  below by 1.093; very strong below by 2.893; easing above by 0.607; turn
  down above by 2.107; plunge above by 5.107). Monotone rise that decelerates:
  bins +0.420839, +0.391582, +0.372520; last-3 +0.396180; mean +0.396247
  (from +0.423443); drop 95.8501 (188.10%), H/crest2 -0.8810; shells
  1860/1880/1900: S1 -24.1837/-23.4579/-22.8029, S2
  +15.9003/+16.7395/+17.4969, S3 -25.3863/-24.9889/-24.6694, S4
  -13.6935/-13.4953/-13.2866, S5 +2.7523/+2.7738/+2.7861, S6
  -0.0223/+0.0127/+0.0369, S30+ -9.9928/-9.8493/-9.6863, mid
  +4.9777/+5.0677/+5.2318; changes 1860->1900: S1 +1.381, S2 +1.597, S3
  +0.717, S4 +0.407, S5 +0.034, S6 +0.059, S30+ +0.307, mid +0.254 (net
  +4.755). Aux 570: Z3w 0.995688880 HIT (+0.000062183), E 1458.441105 HIT
  (gamma 8.8345e-7; first-6 8.7611e-7, last-6 8.9079e-7; dE -22.9038), wall
  0.6142 HIT, d0ex 0.014167 HIT (rising); backbone vs seed 1 at 564/570: dZ3
  -0.00029/-0.00027, dE -4.05%/-4.25%, dwall +0.0367/+0.0371, dd0
  -0.03410/-0.03430.
- **Routes wave 44 (ADR-413, 2026-12-27).** Four pre-registered tasks, run
  strictly sequentially (global-robust 24.5 s; sparse-lift 18.3 s; seed-1
  alone 52.9 min; seed-3 alone 17 min). Long-budget robustness of the ADR-412
  global cubic (new example examples/z3_global_robust.rs;
  results/z3_global_robust.csv 40 lines; 1 unit test; 24.5 s): the short
  ITERS=3000 baseline reproduces ADR-412 (147/145/138 within 1e-4 of
  V(u_j)=-0.401352713, 0 deeper, stragglers 161/158/156); the 475 stragglers
  continued 27000 more steps all converge within 1e-4 of V(u_j) (gap_max
  2.331e-5 / 5.323e-5 / 4.467e-5; cont all n=475, min -0.401352713, max
  -0.401352180, 0 deeper). Fresh long-budget seeds (ITERS=30000, 200 starts):
  f1 0x3333 167 within 1e-4 (secondary cluster -0.382054 n=33), 0 deeper,
  0 stragglers; f2 0x4444 179 (secondary n=21), 0 deeper, 1 straggler. All
  five long-budget seeds: 873/1000 within 1e-4, 127/1000 at -0.382054, 0
  deeper. Secondary minimum (max-V short seed-1 endpoint): V=-0.382054107,
  gap 1.707e-9, mu=-0.341976, x_spread 8.741e-17, hol_norm 3.970e-31,
  generators l1 -0.087676, l2 0.935348, l3 -0.788214, x1=x2=x3=0, hol=0: a
  Z3-symmetric (circulant) point where the U(1)^2 torus orbit collapses; its
  constrained tangential Hessian T^T (H - mu I) T has 8 positive eigenvalues
  (0.130149, 0.130149, 0.350011, 0.350011, 0.426522, 0.426522, 1.452805,
  2.702429): a strict local minimum on the sphere. All five bands HIT.
  Sparse-support lift at u_j (new example examples/z3_sparse_lift.rs with
  fixtures examples/z3_global_lift_reps.txt and
  examples/z3_sparse_global_coeffs.txt; results/z3_sparse_lift.csv 60 lines;
  1 unit test; 18.3 s): G rank 7, kernel K 33x26 (orth_dev 6.661e-16), the
  ADR-412 margins reproduced (1.467597, 0.662426, 1.114904, 0.709318). The
  recorded 9-term Ts support has critical family dim 2 with best lmin7
  0.000000 and n_pd 0 (no PD critical point at u_j); the recorded 10-term u_j
  support has dim 3: round-0 best margin 0.091705 (lmin7 0.001223, V0
  -0.265798) gives 116/200 deeper flows (min -0.543293), 1 rep added;
  round-1 best PD margin -0.145888, n_ok 0: lift fails. Sparse survey (400
  supports for k=8..12, 150 for k=13..16, 256 directions each): PD supports
  per k = 0, 0, 0, 1, 2, 2, 1, 4, 2 (12 of 2600); best lmin7 0, 0, 0,
  0.000191, 0.005076, 0.001943, 0.000350, 0.013069, 0.016003. Three sparse
  lift candidates verified (3 seeds x 200 flows, ITERS 3000): k14
  [2,3,4,6,8,9,10,11,13,20,21,30,31,32] V0 -0.522246003, Hessian 0/2/7
  (min_pos 0.005175, max 3.017947), margins 1.180671/1.181871/1.302068/
  1.227200, n_lt_1e4 183/181/182, 0 deeper; k15 [1,2,4,8,14,18,19,23,25,26,
  27,29,30,31,32] V0 -0.501897218, min_pos 0.009600, max 2.660171, margins
  0.320426/0.266391/0.338029/0.901031, n_lt_1e4 195/194/193, 0 deeper
  (secondary -0.361684 n=5/6/7); k16 [1,2,4,5,8,14,17,19,21,24,25,26,27,
  29,31,32] V0 -0.677477424, min_pos 0.003896, max 3.645744, margins
  0.385341/0.412670/0.714934/0.935306, n_lt_1e4 164/163/161, 0 deeper. All
  six bands HIT.
  Seed-1 t=1620 (chunks 5301-5400, CHUNKS 5400, 52.9 min):
  H(1620)=-103.864690370; steady-descent band [-105.0,-102.5) HIT; all other
  bands MISS (easing below by 1.365; accelerating above by 1.135; strong
  easing below by 3.865; turn below by 6.365; plunge above by 5.135).
  Monotone descent that eases then re-steepens: bins -0.051529, -0.060999,
  -0.061179, -0.070381, -0.085392, -0.096896, -0.100346, -0.098978, -0.106339;
  last-3 -0.103944; mean -0.083020 (from -0.098326); new all-time minimum;
  drop 133.0569 (455.80%), H/peak2 -3.5580; shells 5300/5350/5400: S1
  -66.4161/-68.0623/-69.8657, S2 -1.5421/-1.3808/-1.2949, S3
  -8.6445/-8.6138/-8.6844, S4 -12.5759/-12.3071/-12.0499, S5
  -1.8415/-1.7668/-1.7593, S6 -0.9788/-0.9507/-0.9277, S30+
  -5.7932/-5.6158/-5.5451, mid -3.5820/-3.6524/-3.7376; changes 5300->5400:
  S1 -3.450, S2 +0.247, S3 -0.040, S4 +0.526, S5 +0.082, S6 +0.051, S30+
  +0.248, mid -0.156 (net -2.4906). Aux 1620: Z3w 0.997990785 HIT
  (+0.000020680), E 730.959894 HIT (gamma 5.7093e-7; first-15 5.8936e-7,
  second-15 5.5250e-7; dE -9.2676), wall 0.5881 HIT, d0 0.076767 HIT (slope
  2.00e-5/unit).
  Seed-3 t=582 (chunks 1901-1940, 17 min): H(582)=-40.714013572;
  rebound-continues band [-41.2,-39.4) HIT; all other bands MISS
  (accelerating below by 1.314; very strong below by 3.114; easing above by
  0.486; turn down above by 2.286; plunge above by 5.086). Monotone
  decelerating rise: bins +0.392348, +0.357559, +0.320848; last-3 +0.312779;
  mean +0.348279 (from +0.396247); drop 91.6707 (179.90%), H/crest2 -0.7990;
  shells 1900/1920/1940: S1 -22.8029/-21.9645/-21.1913, S2
  +17.4969/+17.9683/+18.1783, S3 -24.6694/-24.2543/-23.8883, S4
  -13.2866/-13.0842/-12.9002, S5 +2.7861/+2.8257/+2.8994, S6
  +0.0369/+0.0393/+0.0333, S30+ -9.6863/-9.5591/-9.4714, mid
  +5.2318/+5.4036/+5.6263; changes 1900->1940: S1 +1.612, S2 +0.681, S3
  +0.781, S4 +0.386, S5 +0.113, S6 -0.004, S30+ +0.215, mid +0.394 (net
  +4.179). Aux 582: Z3w 0.995742979 HIT (+0.000054099), E 1435.440704 HIT
  (gamma 9.1555e-7; first-6 8.9672e-7, second-6 9.3437e-7; dE -23.0004), wall
  0.6151 HIT, d0ex 0.014267 HIT (rising); backbone vs seed 1 at 576/582: dZ3
  -0.00028/-0.000257, dE -4.45%/-4.68%, dwall +0.0374/+0.0379, dd0
  -0.03430/-0.03450.
- **Routes wave 45 (ADR-414, 2026-12-27).** Three pre-registered tasks, run
  strictly sequentially (min-support 102.3 s; seed-1 alone 22.3 min; seed-3
  alone 9.1 min). Minimum sparse support at u_j (new example
  examples/z3_min_support.rs with fixture examples/z3_min_support_coeffs.txt;
  results/z3_min_support.csv 101 lines; 1 unit test; 102.3 s): setup rank 7,
  kernel_dim 26, orth_dev 6.661e-16, global margins 1.467597/0.662426/
  1.114904/0.709318. Survey (3000 supports per k, 512 directions each, xorshift
  seed 0x5EED_2026_4508+k): k=8, 9, 10: n_pd_sup 0, n_pd_dirs 0, best_lmin
  0.000000 (dims 1..5, 2..6, 3..7); k=11: n_pd_sup 8, n_pd_dirs 76, best_lmin
  0.022187, best PD margin 0.276430 (dims 4..7); k=12: 9, 113, 0.025487,
  0.819754 (dims 5..9); k=13: 33, 213, 0.020109, 0.915667 (dims 6..9).
  Prototype (numpy/jax, rng seed 31000+k, same survey design): PD supports
  0, 0, 0 for k=8..10; 4 (d=4), 17 (d=5), 20 (d=6) for k=11, 12, 13. Lift
  attempts on all 41 PD supports: k=11 1 GLOBAL (pi=0 round 0), 3
  no_pd_margin; k=12 3 GLOBAL (pi=7 round 1, pi=14 round 0, pi=16 round 0),
  14 no_pd_margin; k=13 2 GLOBAL (pi=3 round 0, pi=12 round 0), 16
  no_pd_margin, 2 rounds_exhausted. Six new candidates verified (3 seeds x 200
  flows, ITERS 3000, 0 deeper / 600 flows each): k11 V0 -0.761643307,
  min_pos 0.000108, max 4.452750, margins 0.550280/0.443431/0.889119/
  0.973405, n_lt_1e4 120/120/118 (competing minimum +0.088138 n=4/3/4);
  k12a V0 -0.492289272, min_pos 0.005361, max 2.607937, margins
  0.501130/0.467609/0.851918/1.265336, n_lt_1e4 192/191/190; k12b V0
  -0.716265292, min_pos 0.000529, max 4.146943, margins 0.615105/1.161762/
  0.816064/0.891394, n_lt_1e4 87/80/75 (competing minimum +0.047343); k12c V0
  -0.606167499, min_pos 0.001857, max 2.963468, margins 0.420885/0.414577/
  0.882896/1.629227, n_lt_1e4 140/134/128; k13a V0 -0.570360981, min_pos
  0.000714, max 2.859299, margins 0.597116/0.333517/1.036471/1.590608,
  n_lt_1e4 130/126/118; k13b V0 -0.504108812, min_pos 0.004051, max 2.663239,
  margins 1.363331/1.401860/1.359383/1.417958, n_lt_1e4 169/172/162. All six
  bands HIT; minimum sparse support over sampled supports = 11.
  Seed-1 t=1650 (chunks 5401-5500, CHUNKS 5500, 22.3 min):
  H(1650)=-105.233896108; easing band [-105.5,-103.0) HIT; all other bands
  MISS (steady above by 0.266; accelerating above by 3.266; strong easing
  below by 2.234; turn below by 5.234; plunge above by 6.766). Bins -0.095228,
  -0.087207, -0.085418, -0.075065, -0.060339, -0.032318, -0.011035, -0.003083,
  -0.000104; last-3 +0.003646; mean -0.045640 (from -0.083020); local minimum
  at chunk 5486, t=1645.8, H=-105.246527587 (quadratic refine t=1645.9315,
  H=-105.246553473), the new all-time record, then a turn up; drop 134.4262
  (460.49%), H/peak2 -3.6049; shells 5400/5450/5500: S1
  -69.8657/-71.5987/-72.6952, S2 -1.2949/-1.1526/-0.8032, S3
  -8.6844/-8.7844/-8.7571, S4 -12.0499/-11.6960/-11.3070, S5
  -1.7593/-1.7865/-1.8023, S6 -0.9277/-0.8495/-0.7721, S30+
  -5.5451/-5.5048/-5.4218, mid -3.7376/-3.7159/-3.6751; changes 5400->5500:
  S1 -2.830, S2 +0.492, S3 -0.073, S4 +0.743, S5 -0.043, S6 +0.156, S30+
  +0.123, mid +0.063 (net -1.3692). Aux 1650: Z3w 0.998005686 HIT
  (+0.000014901), E 721.715348 HIT (gamma 5.8415e-7; first-15 5.6772e-7,
  second-15 6.0057e-7; dE -9.2445), wall 0.5889 MISS high by 0.0003, d0
  0.077267 HIT (slope 1.67e-5/unit); 3/4 aux HIT.
  Seed-3 t=594 (chunks 1941-1980, 9.1 min): H(594)=-36.550096533;
  rebound-continues band [-38.0,-36.2) HIT; all other bands MISS (accelerating
  below by 0.350; very strong below by 2.150; easing above by 1.450; turn down
  above by 3.450; plunge above by 5.950). Bins +0.324611, +0.333560, +0.351676;
  last-3 +0.382855; mean +0.346993 (from +0.348279); rebound re-accelerates;
  drop 87.5068 (171.73%), H/crest2 -0.7173; shells 1940/1960/1980: S1
  -21.1913/-20.2489/-19.0342, S2 +18.1783/+18.3647/+18.6675, S3
  -23.8883/-23.6365/-23.3754, S4 -12.9002/-12.7390/-12.6085, S5
  +2.8994/+3.0442/+3.1495, S6 +0.0333/+0.0343/+0.0063, S30+
  -9.4714/-9.4082/-9.3868, mid +5.6263/+5.8440/+6.0315; changes 1940->1980:
  S1 +2.157, S2 +0.489, S3 +0.513, S4 +0.292, S5 +0.250, S6 -0.027, S30+
  +0.085, mid +0.405 (net +4.1639). Aux 594: Z3w 0.995828453 HIT
  (+0.000085474), E 1411.811191 HIT (gamma 9.7165e-7; first-6 9.7674e-7,
  second-6 9.6656e-7; dE -23.6295), wall 0.6158 HIT, d0ex 0.014367 HIT
  (rising); all four aux HIT; backbone vs seed 1 at 588/594: dZ3
  -0.00024/-0.00022, dE -4.93%/-5.14%, dwall +0.0384/+0.0388, dd0
  -0.03450/-0.03470.
- **Routes wave 46 (ADR-415, 2026-12-27).** Three pre-registered tasks, run
  strictly sequentially (Ts sparse lift 145.7 s; seed-1 alone 56.9 min; seed-3
  alone 11.3 min). Sparse-support lift at the leptonic orientation Ts (new
  example examples/z3_ts_sparse_lift.rs with fixtures
  examples/z3_ts_global_lift_reps.txt, examples/z3_ts_sparse_lift_coeffs.txt;
  results/z3_ts_sparse_lift.csv 81 lines; 1 unit test; 145.7 s): setup norm_u
  1.000000000000, rank 7, kernel_dim 26 (orth_dev 3.331e-16), ||G b_ts||
  3.212e-12, ||G b_ts9|| 5.233e-7, Vtotal(Ts) -0.339469750 (b_ts; lmin7
  0.041852, max 2.331284) and -0.261713676 (b_ts9; rep0_v -0.472347491); 23
  reps (max norm dev 2.220e-16). Survey at Ts (xorshift seed 0x5EED_2026_4608+k;
  3000 supports for k <= 13, 1000 for k >= 14, 512 directions): PD supports 0,
  0, 0 for k = 8, 9, 10; k=11: n_pd_sup 1, n_pd_dirs 3, n_degen_pd 1, min_eff
  10, best_lmin 0.004650, best PD margin -0.090392; k=12: 10, 66, 7, 11,
  0.018624, 0.019348; k=13: 19, 144, 2, 12, 0.027366, 0.017697; k=14: 6, 39, 2,
  13, 0.027241, 0.024736; k=15: 22, 147, 0, 15, 0.032893, 0.021713; k=16: 37,
  235, 4, 15, 0.027802, 0.018460. Degenerate 9-term family from nominal k=10
  support [5, 7, 13, 19, 21, 26, 27, 28, 31, 32] (forced zero at 5): dim 3,
  effective support [7, 13, 19, 21, 26, 27, 28, 31, 32]; n_pd 4122, best_lmin
  0.002390, best PD margin -0.017233, best unrestricted 0.011865. Candidates
  (effective supports 10/11/12/13, 0 deeper / 600 flows each, Hessian 0/2/7):
  ts10 V0 -0.750847514 (min_pos 0.000515, max 4.338232, margins
  0.000843/0.049030/1.004512, n_lt_1e4 65/59/53); ts11 -0.773062396 (0.000678,
  4.434474, 0.001007/0.049612/0.956879, 67/59/59); ts12 -0.775323406 (0.000658,
  4.445472, 0.001005/0.046553/0.954980, 67/54/55); ts13 -0.352494284 (0.023262,
  2.351983, 0.025713/0.083577/1.044205, 195/192/197). All six bands HIT. The
  recorded 9-term ts9 support family at Ts (dim 3, 12421/400000 PD, best lmin7
  0.004959, best PD margin -0.005557) does not lift either.
  Seed-1 t=1680 (chunks 5501-5600, CHUNKS 5600, 56.9 min):
  H(1680)=-104.948797408; flat-stall band [-106.0,-104.5) HIT; all other bands
  MISS (descent resumes above by 1.051; rebound below by 0.449; strong rebound
  below by 3.949; very strong below by 6.949; plunge above by 4.051). Not a new
  record: window minimum -105.232861749 at chunk 5501 (t=1650.3), 0.0137 above
  the all-time record -105.246553473 (chunk 5486); local max at chunk 5518
  t=1655.4 H=-105.216519313 (refine 1655.3334, -105.216516551), local min at
  chunk 5532 t=1659.6 H=-105.223354725 (refine 1659.6103, -105.223354862); bins
  +0.004301, +0.000967, -0.002047, +0.002961, +0.005090, +0.009764, +0.013931,
  +0.016966, +0.023381; last-3 +0.021600; mean +0.009503; drop 134.1411
  (459.51%), H/peak2 -3.5951; shells 5500/5550/5600: S1
  -72.6952/-73.5743/-74.1815, S2 -0.8032/-0.4178/-0.0441, S3
  -8.7571/-8.7460/-8.8182, S4 -11.3070/-10.7954/-10.2394, S5
  -1.8023/-1.7940/-1.7597, S6 -0.7721/-0.7210/-0.7043, S30+
  -5.4218/-5.4220/-5.3988, mid -3.6751/-3.7304/-3.8029; changes 5500->5600:
  S1 -1.486, S2 +0.759, S3 -0.061, S4 +1.068, S5 +0.043, S6 +0.068, S30+ +0.023,
  mid -0.128 (net +0.2851). Aux 1680: Z3w 0.998030590 HIT (+0.000024904), E
  711.622730 HIT (gamma 6.5502e-7; first-15 6.2720e-7, second-15 6.8284e-7; dE
  -10.0926; last-3 7.0391e-7; the parenthetical 5.4-6.4e-7 guide was exceeded),
  wall 0.5895 HIT, d0 0.077867 HIT; all four aux HIT.
  Seed-3 t=606 (chunks 1981-2020, 11.3 min): H(606)=-31.890131155;
  rebound-continues band [-33.6,-31.8) HIT (by 0.090); all other bands MISS
  (accelerating below by 0.090; very strong below by 1.890; easing above by
  1.710; stalling above by 3.610; plunge above by 5.610); bins +0.393313,
  +0.353637, +0.378636; last-3 +0.428772; mean +0.388330 (from +0.346993); drop
  82.8469 (162.58%), H/crest2 -0.6258; shells 1980/2000/2020: S1
  -19.0342/-17.7542/-16.5062, S2 +18.6675/+19.0145/+19.5607, S3
  -23.3754/-22.9572/-22.4974, S4 -12.6085/-12.5649/-12.5787, S5
  +3.1495/+3.2410/+3.3765, S6 +0.0063/-0.0321/-0.0669, S30+
  -9.3868/-9.3445/-9.2963, mid +6.0315/+6.1040/+6.1181; changes 1980->2020:
  S1 +2.528, S2 +0.893, S3 +0.878, S4 +0.030, S5 +0.227, S6 -0.073, S30+ +0.090,
  mid +0.087 (net +4.6600). Aux 606: Z3w 0.995910665 HIT (+0.000082212), E
  1390.227311 HIT (gamma 9.1640e-7; dE -21.5839), wall 0.6166 HIT, d0ex 0.014467
  HIT; all four aux HIT; backbone vs seed 1 at 600/606: dZ3 -0.00021/-0.00020,
  dE -5.30%/-5.46%, dwall +0.0392/+0.0395, dd0 -0.03470/-0.03480.
- **Routes wave 47 (ADR-416, 2026-12-28).** Three pre-registered tasks, run
  strictly sequentially (u_j survey 117.3 s; seed-1 alone 23.4 min; seed-3
  alone 8.9 min). u_j survey with effective-support bookkeeping and the first
  10-term PD support at u_j (new example examples/z3_uj_survey_eff.rs with
  fixtures examples/z3_uj_k10_coeffs.txt, examples/z3_uj_k10_reps6.txt;
  results/z3_uj_survey_eff.csv 41 lines; 1 unit test; 117.3 s). Setup rank 7,
  kernel_dim 26, orth_dev 6.661e-16, global margins 1.467597/0.662426/
  1.114904/0.709318, 6 reps (max norm dev 2.220e-16). Survey at u_j (xorshift
  seed 0x5EED_2026_4708+k; 3000 supports for k <= 13, 1000 for k >= 14, 512
  directions): k=8 dims 1..5, n_pd_sup 0, best_lmin 0.000000; k=9 dims 2..6,
  0, 0.000000; k=10 dims 3..7, 0, best_lmin 0.000014; k=11 dims 4..7,
  n_pd_sup 3, n_pd_dirs 23, n_degen_pd 0, min_eff 11, best_lmin 0.010113,
  best PD margin 0.038592; k=12 dims 5..9, 10, 111, 0, 12, 0.021802, 0.525691;
  k=13 dims 6..9, 23, 168, 0, 13, 0.023490, 0.884195; k=14 dims 7..9, 17, 84, 0,
  14, 0.013056, 0.443016; k=15 dims 8..10, 27, 129, 0, 15, 0.018434, 0.495714;
  k=16 dims 9..12, 39, 164, 0, 16, 0.020100, 1.088931. No degenerate PD support
  at u_j in 18000 sampled supports. Fresh numpy survey (rng 41010, 3000
  supports at k=10): one PD support UJ10 = [7, 9, 14, 16, 19, 20, 29, 30, 31,
  32], non-degenerate, family dim 3, best lmin7 0.002504 (6800 earlier k=10
  supports had none). UJ10 Rust scan4 (seed 0x5EED_2026_4710, 200000 dirs): dim
  3, eff 10, n_pd 4414, n_ok 46, best_lmin 0.002757, best PD margin 0.001485,
  best unrestricted 0.099512, nnz_pd 10. Candidate uj10: terms 10, ||G b||
  2.613e-12, V(u_j) = -0.265432113, Hessian 0/2/7 (min_pos 0.000393, max
  2.581433), margins vs 4 reps min 0.001604 / mean 0.071829 / max 0.152593,
  vs 6 reps min -0.988641; flows: n_deeper 114/121/120 of 200 (n_lt_1e4
  22/16/15), min V -1.254073529, clusters -1.254074 n=87/92/84, -0.567791
  n=27/29/36, rest near u_j. Scan6 (seed 0x5EED_2026_4711): n_pd 4425, n_ok 0,
  best_lmin 0.002757, best PD margin -0.740409, best unrestricted -0.002053.
  All six bands HIT. So the u_j minimum sparse lift stays 11 terms.
  Seed-1 t=1710 (chunks 5601-5700, CHUNKS 5700, 23.4 min):
  H(1710)=-106.917396006; descent-resumes band [-108.0,-106.0) HIT; all other
  bands MISS (stall below by 0.917; rebound continues below by 2.417;
  accelerating rebound below by 3.917; strong rebound below by 6.417; very
  strong below by 9.917; plunge above by 1.083). Local max at chunk 5606
  t=1681.8 H=-104.931195413 (refine 1681.6939, -104.931132879), then a
  sustained descent: bins -0.000281, -0.033325, -0.065151, -0.084246,
  -0.083343, -0.089018, -0.081950, -0.078418, -0.079723; last-3 -0.070384;
  mean -0.065620 (from +0.009503); new all-time record by 1.671 over
  -105.246553473; drop 136.1097 (466.25%), H/peak2 -3.6625; shells
  5600/5650/5700: S1 -74.1815/-75.4701/-76.9191, S2 -0.0441/+0.5502/+0.9771, S3
  -8.8182/-8.9933/-9.0863, S4 -10.2394/-9.9560/-9.8606, S5
  -1.7597/-1.8418/-1.9939, S6 -0.7043/-0.7427/-0.7654, S30+
  -5.3988/-5.3847/-5.3770, mid -3.8029/-3.8784/-3.8921; changes 5600->5700:
  S1 -2.738, S2 +1.021, S3 -0.268, S4 +0.379, S5 -0.234, S6 -0.061, S30+
  +0.022, mid -0.089 (net -1.9686). Aux 1710: Z3w 0.998049764 HIT
  (+0.000019174), E 701.418114 HIT (gamma 6.8148e-7; first-15 7.2231e-7,
  second-15 6.4066e-7; dE -10.2046; last-3 6.4075e-7), wall 0.5902 HIT, d0
  0.078267 HIT; all four aux HIT.
  Seed-3 t=618 (chunks 2021-2060, 8.9 min): H(618)=-25.393584190;
  accelerating-rebound band [-26.0,-24.0) HIT; all other bands MISS (rebound
  continues below by 0.606; strong rebound above by 1.394; very strong above
  by 3.894; easing above by 4.406; stalling above by 7.106; plunge above by
  7.106). Bins +0.454101, +0.530458, +0.598823; last-3 +0.598927; mean
  +0.541379 (from +0.388330); drop 76.3503 (149.83%), H/crest2 -0.4983; shells
  2020/2040/2060: S1 -16.5062/-15.2720/-13.8456, S2 +19.5607/+20.3275/+21.2812,
  S3 -22.4974/-21.9131/-21.1331, S4 -12.5787/-12.4878/-12.2804, S5
  +3.3765/+3.5874/+3.8116, S6 -0.0669/-0.0804/-0.0614, S30+
  -9.2963/-9.2856/-9.2841, mid +6.1181/+6.1484/+6.1182; changes 2020->2060:
  S1 +2.661, S2 +1.720, S3 +1.364, S4 +0.298, S5 +0.435, S6 +0.006, S30+ +0.012,
  mid +0.000 (net +6.4965). Aux 618: Z3w 0.995970257 HIT (+0.000059592), E
  1370.488909 HIT (gamma 8.6332e-7; first-6 8.8165e-7, second-6 8.4498e-7; dE
  -19.7384), wall 0.6174 HIT, d0ex 0.014567 HIT; all four aux HIT; backbone vs
  seed 1 at 612/618: dZ3 -0.00019/-0.00019, dE -5.59%/-5.69%, dwall
  +0.0400/+0.0403, dd0 -0.03480/-0.03490.
- **Routes wave 48 (ADR-417, 2026-12-28).** Three pre-registered tasks, run
  strictly sequentially (drop-reduce 44.1 s; seed-1 alone 21.7 min; seed-3
  alone 8.7 min). One-term (drop-one-term) support reductions of the 13
  recorded sparse lifts (new example examples/z3_drop_reduce.rs with fixture
  examples/z3_drop_candidates.txt; results/z3_drop_reduce.csv 419 lines; 1 unit
  test; 44.1 s). Setup: u_j and Ts kernels rank 7, kernel_dim 26 (orth_dev
  6.661e-16 / 3.331e-16), reps 4 / 23; 13 lifts loaded (||G b|| 2.2e-11..
  3.3e-11 at u_j, 3.1e-12..1.5e-11 at Ts). Drop scan (xorshift seed
  0x5EED_2026_4800 + 1000 li + di, 8192 directions per drop support; 164 drop
  supports): summary n_drops / n_pd_drops / n_ok_drops / best PD margin: u_j
  k11 11/0/0/none; k12a 12/4/4/0.597994; k12b 12/3/3/0.596044; k12c
  12/2/2/0.417567; k13a 13/5/5/0.334974; k13b 13/6/6/1.292317; k14
  14/8/8/1.105260; k15 15/11/8/0.420315; k16 16/10/9/0.549939; Ts ts10
  10/0/0/none; ts11 11/3/3/0.024999; ts12 12/5/4/0.008267; ts13 13/3/3/0.024957.
  All 21 drop supports of u_j k11 and Ts ts10: dim 3, n_pd 0, best_lmin
  0.000000 (unrestricted margins up to +0.4447 / +0.0254). Prototype (100000
  directions per drop; 200000-direction lift rounds): 41 of 164 drops lift
  globally: u_j k12a d18; k12b d18; k12c d25, d28; k13a d4, d9, d22, d25; k13b
  d1, d2, d7, d12; k14 d2, d3, d8, d11, d13, d21, d30; k15 d4, d18, d23, d26,
  d27, d30; k16 d4, d5, d17, d21, d24, d26, d27, d29; Ts ts11 d9, d28; ts12 d1,
  d13, d20; ts13 d12, d17, d23 (33 + 8); two ts13 drops share an 11-term
  effective support [1,2,3,9,12,19,21,29,30,31,32]; effective sizes u_j 11 (4),
  12 (8), 13 (7), 14 (6), 15 (8); Ts 10 (2), 11 (5), 12 (1). Non-lifting drops:
  103 no PD direction, 5 PD without positive margin, 12 out of candidates after
  1-2 rounds, 3 exhausted 4 rounds. 41 candidates verified: ||G b|| 1.446e-12..
  3.255e-11 (u_j) and 1.761e-12..9.46e-12 (Ts), Hessian 0/2/7, lmin7 0.000179..
  0.021004, max 2.158367..4.825669, margins 0.004023..3.365831, s1 flows
  n_deeper 0 for all 41 (n_lt_1e4 40..200). Six minimum-size reductions (3
  seeds x 200 flows, 0 deeper each): k12a_d18 V0 -0.409564966 (lmin7 0.000368,
  max 2.370781, margins 0.626769/0.768768/0.946964, n_lt_1e4 161/152/153);
  k12b_d18 -0.715669838 (0.001620, 4.143897, 0.616990/0.882881/1.203011,
  96/74/86, competing minimum +0.047133, 6/3/5 flows); k12c_d25 -0.598096855
  (0.001392, 2.944189, 0.418927/0.824460/1.576426, 88/66/83); k12c_d28
  -0.604419701 (0.000503, 2.959606, 0.419352/0.827707/1.605542, 91/83/80);
  ts11_d9 -0.328143309 (0.001867, 2.262508, 0.024684/0.049458/0.384177,
  200/200/200); ts11_d28 -0.300203158 (0.003422, 2.161939, 0.025377/0.050204/
  0.428866, 200/200/200). All six bands HIT. Minimum sparse support stays 11
  (u_j) and 10 (Ts).
  Seed-1 t=1740 (chunks 5701-5800, CHUNKS 5800, 21.7 min):
  H(1740)=-107.051495540; easing band [-108.5,-106.5) HIT; all other bands
  MISS (accelerating above by 3.949; steady above by 1.449; strong easing below
  by 0.552; turn below by 3.052; plunge above by 7.949). Local minimum at chunk
  5755, t=1726.5, H=-107.460777766 (refine 1726.6160, -107.460823771), the new
  all-time record by 0.543, then a turn up: bins -0.056957, -0.048109,
  -0.035549, -0.019081, -0.013279, +0.001598, +0.020511, +0.028969, +0.040627;
  last-3 +0.047390; mean -0.004470; every sample below the old record
  -106.917396006 (max -106.936235852); drop 136.2438 (466.71%), H/peak2 -3.6671;
  shells 5700/5750/5800: S1 -76.9191/-78.2441/-78.8915, S2
  +0.9771/+1.5748/+2.3884, S3 -9.0863/-9.1439/-9.2340, S4
  -9.8606/-9.6141/-9.2525, S5 -1.9939/-2.1707/-2.2998, S6
  -0.7654/-0.7226/-0.6890, S30+ -5.3770/-5.3087/-5.3335, mid
  -3.8921/-3.8231/-3.7397; changes 5700->5800: S1 -1.972, S2 +1.411, S3 -0.148,
  S4 +0.608, S5 -0.306, S6 +0.076, S30+ +0.044, mid +0.152 (net -0.1341). Aux
  1740: Z3w 0.998080993 HIT (+0.000031229), E 691.125398 HIT (gamma 7.0777e-7;
  first-15 6.9065e-7, second-15 7.2489e-7; dE -10.2927; last-3 6.9337e-7), wall
  0.5912 HIT, d0 0.078767 HIT; all four aux HIT.
  Seed-3 t=630 (chunks 2061-2100, 8.7 min): H(630)=-18.743361899;
  rebound-continues band [-20.4,-18.4) HIT (at its upper edge); all other bands
  MISS (accelerating below by 0.343; strong below by 2.243; very strong below
  by 4.743; easing above by 1.657; stalling above by 3.857; plunge above by
  6.757). Bins +0.571667, +0.537878, +0.545028; last-3 +0.559293; mean +0.554185
  (from +0.541379); drop 69.7001 (136.78%), H/crest2 -0.3678; shells
  2060/2080/2100: S1 -13.8456/-12.2864/-10.7749, S2
  +21.2812/+22.1653/+23.0286, S3 -21.1331/-20.3999/-19.5865, S4
  -12.2804/-12.1234/-11.9927, S5 +3.8116/+3.9322/+4.0383, S6
  -0.0614/-0.0314/+0.0072, S30+ -9.2841/-9.3272/-9.3552, mid
  +6.1182/+6.0217/+5.8919; changes 2060->2100: S1 +3.071, S2 +1.747, S3 +1.547,
  S4 +0.288, S5 +0.227, S6 +0.069, S30+ -0.071, mid -0.226 (net +6.6502). Aux
  630: Z3w 0.996032962 HIT (+0.000062705), E 1351.648785 HIT (gamma 8.4755e-7;
  first-6 8.3483e-7, second-6 8.6026e-7; dE -18.8401), wall 0.6183 HIT, d0ex
  0.014667 HIT; all four aux HIT; backbone vs seed 1 at 624/630: dZ3
  -0.00018/-0.000167, dE -5.77%/-5.86%, dwall +0.0406/+0.0411, dd0
  -0.03480/-0.03480.
- **Routes wave 49 (ADR-418, 2026-12-28).** Three pre-registered tasks, run
  strictly sequentially (drop2 110.2 s; seed-1 alone 38.7 min; seed-3 alone
  9.1 min). Second-generation drop scan (new example examples/z3_drop2.rs with
  fixture examples/z3_drop2_candidates.txt; results/z3_drop2.csv 899 lines; 1
  unit test; 110.2 s). Setup: u_j and Ts kernels rank 7, kernel_dim 26
  (orth_dev 6.661e-16 / 3.331e-16), reps 4 / 23; 41 first-generation
  reductions loaded, 6 minimum-size (u_j 11 terms: k12a_d18, k12b_d18,
  k12c_d25, k12c_d28; Ts 10 terms: ts11_d9, ts11_d28). Min6 drop scan (8192
  directions per drop support, xorshift seed 0x5EED_2026_4900 + 100 ci + di;
  64 drops: 44 u_j, 20 Ts): all 44 u_j drops dim 3, n_pd 0, best_lmin 0.000000
  (unrestricted margins 0.166..0.767): the four 11-term u_j reductions are
  one-term irreducible. 18 Ts drops n_pd 0; two Ts drops have PD directions,
  both drop 2: ts11_d9 drop 2 (9-term support [3,6,7,21,28,29,30,31,32]): dim
  3, n_pd 78, best_lmin 0.001729, best PD margin 0.003654, n_ok 78, best
  unrestricted 0.020857; ts11_d28 drop 2 ([3,6,7,9,21,29,30,31,32]): dim 3,
  n_pd 146, best_lmin 0.002760, best PD margin 0.005329, n_ok 146, best
  unrestricted 0.020167. Prototype (100000 directions per drop support, rng
  seed 130000 + 100 ci + di; 522 drop supports: u_j 435, Ts 87): 140 GLOBAL,
  323 no PD, 20 PD without positive margin, 34 no PD+margin, 5 exhausted 4
  rounds (u_j k15_d4 drops 18, 27, 29; Ts ts12_d1 drop 3, ts12_d20 drop 3);
  the two 9-term PD drops at Ts (953/100000, margin 0.003689; 1542/100000,
  margin 0.005504) fail to lift at round 1. 140 second-generation reductions
  by effective size: u_j 11 (16), 12 (28), 13 (29), 14 (59); Ts 10 (8).
  Verification: ||G b|| 1.348e-12..3.373e-11, Hessian 0/2/7, lmin7
  0.000101..0.016613, max 1.844847..5.193211, margins 0.003056..2.367751, s1
  flows 0 deeper for all 140 (n_lt_1e4 12..200, n_lt_1e3 >= 116); 24
  minimum-size candidates 3 seeds x 200 flows, 0 deeper each (weakest
  k13b_d12_d2 V0 -0.252645939, n_lt_1e4 12/10/6; k13b_d2_d12 V0 -0.252251737,
  21/16/15; Ts ts13_d12_d17 V0 -0.312981055, 200/200/200; deepest u_j 11-term
  k13a_d4_d9 V0 -0.590552753). All six bands HIT. Minimum sparse support stays
  11 (u_j) / 10 (Ts); four 9-term PD families known at Ts, none liftable.
  Seed-1 t=1770 (chunks 5801-5900, CHUNKS 5900, 38.7 min):
  H(1770)=-104.072507082; accelerating-rebound band [-104.5,-101.5) HIT; all
  other bands MISS (descent resumes above by 3.43; stall above by 1.93;
  rebound continues above by 0.43; strong rebound below by 2.57; very strong
  below by 6.57; plunge above by 5.43). Bins +0.053712, +0.065582, +0.076154,
  +0.088868, +0.105885, +0.111601, +0.120672, +0.120200, +0.126708; last-3
  +0.132174; mean +0.099300 (from -0.004470); no extrema; no new record
  (window min -107.036513932 at chunk 5801, 0.424 above -107.460823771); drop
  133.2648 (456.51%), H/peak2 -3.5651; shells 5800/5850/5900: S1
  -78.8915/-78.9586/-78.5555, S2 +2.3884/+3.8278/+5.7591, S3
  -9.2340/-9.7237/-10.6888, S4 -9.2525/-8.8838/-8.6410, S5
  -2.2998/-2.2957/-2.2012, S6 -0.6890/-0.7108/-0.7227, S30+
  -5.3335/-5.4750/-5.5010, mid -3.7397/-3.6785/-3.5214; changes 5800->5900:
  S1 +0.336, S2 +3.371, S3 -1.455, S4 +0.612, S5 +0.099, S6 -0.034, S30+
  -0.168, mid +0.218 (net +2.9790). Aux 1770: Z3w 0.998109810 HIT
  (+0.000028817), E 681.689242 HIT (gamma 6.6762e-7; first-15 6.4299e-7,
  second-15 6.9225e-7; dE -9.4362; last-3 7.3039e-7), wall 0.5920 HIT, d0
  0.079167 HIT; all four aux HIT.
  Seed-3 t=642 (chunks 2101-2140, 9.1 min): H(642)=-12.870696740;
  rebound-continues band [-12.9,-11.1) HIT (by 0.029 above the easing edge);
  all other bands MISS (accelerating below by 1.77; strong below by 3.87;
  very strong below by 6.87; easing above by 0.029; stalling above by 2.23;
  plunge above by 5.23). Bins +0.544148, +0.493313, +0.469783; last-3
  +0.440361; mean +0.489389 (from +0.554185); drop 63.8274 (125.26%), H/crest2
  -0.2526; shells 2100/2120/2140: S1 -10.7749/-9.3633/-8.1038, S2
  +23.0286/+23.7543/+24.2899, S3 -19.5865/-18.6704/-17.7599, S4
  -11.9927/-11.8036/-11.5663, S5 +4.0383/+4.1358/+4.1434, S6
  +0.0072/+0.0678/+0.1758, S30+ -9.3552/-9.4527/-9.5649, mid
  +5.8919/+5.7259/+5.5151; changes 2100->2140: S1 +2.671, S2 +1.261, S3
  +1.827, S4 +0.426, S5 +0.105, S6 +0.169, S30+ -0.210, mid -0.377 (net
  +5.8727). Aux 642: Z3w 0.996084820 HIT (+0.000051858), E 1334.222262 HIT
  (gamma 8.0526e-7; first-6 8.2301e-7, second-6 7.8752e-7; dE -17.4265), wall
  0.6195 HIT, d0ex 0.014667 HIT (flat); all four aux HIT; backbone vs seed 1
  at 636/642: dZ3 -0.00015/-0.00015, dE -5.92%/-5.96%, dwall +0.0418/+0.0424,
  dd0 -0.03490/-0.03490.
- **Routes wave 50 (ADR-419, 2026-12-28).** Three pre-registered tasks, run
  strictly sequentially (drop3 79.0 s; seed-1 alone 41.8 min; seed-3 alone
  18.5 min). Third-generation drop scan (new example examples/z3_drop3.rs;
  results/z3_drop3.csv 295 lines; 1 unit test; 79.0 s). Setup: u_j and Ts
  kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16 / 3.331e-16), reps 4 / 23;
  140 second-generation reductions loaded, 24 minimum-size selected (16 u_j
  11-term, 8 Ts 10-term; 8 distinct u_j supports, 3 distinct Ts supports).
  Drop scan (8192 directions per drop support, xorshift seed 0x5EED_2026_4A00 +
  100 ii + di; 256 drops = 176 u_j + 80 Ts): totals n=256, n_pd_drops=10,
  n_ok_drops=10, n_pd_supports=5. The 10 PD drops are all at u_j, all drop 2
  of the ten k13a_* reductions (dim 3; n_pd 33..679; best_lmin 0.000426..
  0.002970; best PD margins 0.075008..0.147827; n_ok 32..678), giving five
  distinct 10-term supports [3,7,8,19,22,25,26,27,31,32], [3,7,8,9,19,22,26,
  27,31,32], [3,4,7,8,19,25,26,27,31,32], [3,4,7,8,19,22,26,27,31,32],
  [3,4,7,8,9,19,26,27,31,32]. The other 246 drops (166 u_j, 80 Ts) are dim 3,
  n_pd 0, best_lmin 0.000000: all 66 drops of the six k13b_* u_j reductions
  and all 80 drops of the eight Ts reductions. Prototype (100000 directions
  per drop support, rng seed 230000 + 100 ci + di; lift rounds of 200000
  directions): 0 GLOBAL lifts of 256; the same 10 PD drops (n_pd 473..7953,
  best PD margins 0.074938..0.147832) all fail at round 1. All six bands HIT.
  Minimum sparse support stays 11 (u_j) / 10 (Ts); six 10-term PD supports known
  at u_j (UJ10 + these five), all positive-margin and none liftable; four
  9-term PD families known at Ts, none liftable.
  Seed-1 t=1800 (chunks 5901-6000, CHUNKS 6000, 41.8 min):
  H(1800)=-101.709762071; rebound-continues band [-103.5,-101.0) HIT; all
  other bands MISS (accelerating below by 0.710; strong below by 3.210; very
  strong below by 6.710; easing above by 1.790; turn down above by 4.290;
  plunge above by 7.290). Bins +0.134415, +0.137498, +0.121997, +0.100172,
  +0.081614, +0.063903, +0.054668, +0.040206, +0.020468; last-3 +0.021466;
  mean +0.078758 (from +0.099300); no extrema; no new record (window min
  -104.033793764 at chunk 5901, 3.427 above -107.460823771); drop 130.9020
  (448.41%), H/peak2 -3.4841; shells 5900/5950/6000: S1
  -78.5555/-78.0314/-77.7685, S2 +5.7591/+7.4024/+7.9350, S3
  -10.6888/-11.6332/-12.1571, S4 -8.6410/-8.4195/-8.2107, S5
  -2.2012/-2.1347/-2.0801, S6 -0.7227/-0.6855/-0.6537, S30+
  -5.5010/-5.4227/-5.3236, mid -3.5214/-3.4041/-3.4510; changes 5900->6000:
  S1 +0.787, S2 +2.176, S3 -1.468, S4 +0.430, S5 +0.121, S6 +0.069, S30+
  +0.177, mid +0.070 (net +2.3627). Aux 1800: Z3w 0.998126109 HIT
  (+0.000016299), E 673.228 HIT (gamma 6.1456e-7; first-15 6.9252e-7,
  second-15 5.3660e-7; dE -8.4612; last-3 5.3556e-7), wall 0.5928 HIT, d0
  0.079567 HIT; all four aux HIT.
  Seed-3 t=654 (chunks 2141-2180, 18.5 min): H(654)=-7.465960128;
  rebound-continues band [-8.9,-7.1) HIT; all other bands MISS (accelerating
  below by 0.366; strong below by 2.166; very strong below by 4.966; easing
  above by 1.434; stalling above by 3.234; plunge above by 6.234). Bins
  +0.449840, +0.474994, +0.452184; last-3 +0.424226; mean +0.450395 (from
  +0.489389); drop 58.4227 (114.65%), H/crest2 -0.1465; shells 2140/2160/2180:
  S1 -8.1038/-6.8988/-5.6667, S2 +24.2899/+24.8332/+25.3035, S3
  -17.7599/-16.7324/-15.7419, S4 -11.5663/-11.3368/-11.1353, S5
  +4.1434/+4.0847/+3.9687, S6 +0.1758/+0.2495/+0.3043, S30+
  -9.5649/-9.6008/-9.5875, mid +5.5151/+5.2943/+5.0889; changes 2140->2180:
  S1 +2.437, S2 +1.014, S3 +2.018, S4 +0.431, S5 -0.175, S6 +0.129, S30+ -0.023,
  mid -0.426 (net +5.4047). Aux 654: Z3w 0.996141819 HIT (+0.000056999), E
  1317.639003 MISS low by 0.361 (gamma 7.8608e-7; first-6 7.7654e-7, second-6
  7.9561e-7; dE -16.5833), wall 0.6205 HIT, d0ex 0.014767 HIT; three of four
  aux HIT; backbone vs seed 1 at 648/654: dZ3 -0.000145/-0.000138, dE
  -5.99%/-6.02%, dwall +0.0428/+0.0434, dd0 -0.03480/-0.03480.
- **Routes wave 51 (ADR-420, 2026-12-29).** Three pre-registered tasks, run
  strictly sequentially (frontier-flow record run 68.2 s, trial 96.5 s,
  identical stdout; seed-1 alone 22.9 min; seed-3 alone 9.1 min). Candidate-choice
  flow scan of the positive-definite frontier (new example
  examples/z3_frontier_flow.rs; new fixtures examples/z3_frontier_families.txt
  and examples/z3_frontier_coeffs.txt; results/z3_frontier_flow.csv 275 lines;
  1 unit test; 68.2 s). Setup: u_j and Ts kernels rank 7, kernel_dim 26
  (orth_dev 6.661e-16 / 3.331e-16), reps 4 / 23; 12 families (6 u_j 10-term
  frontier uj10, uj10a..e; 4 Ts 9-term frontier ts9, eff9, ts9a, ts9b; controls
  ctl_k11 k=11 and ctl_ts10 k=10), frontier dims 3, controls dim 4. Candidate
  selection (prototype, 200000 Gaussian directions per family, seed 300000 +
  family index; PD lambda_min7 > 1e-4, margin > 0 against the representatives;
  12 candidates per family: 6 top by margin + 6 quantiles): 120 candidates in
  10 families (ts9 and eff9 have n_ok = 0, best PD margins -0.005650 and
  -0.017881). Flow test (seed 0x5EED_2026_1244, N=200, ITERS=3000, lr=0.05):
  n_deeper ranges uj10 115..132, uj10a 132..155, uj10b 132..188, uj10c
  130..181, uj10d 154..181, uj10e 144..177, ts9a 114..180, ts9b 115..162,
  ctl_k11 0..29, ctl_ts10 0..0; frontier min_v -1.254..-0.276. Summaries:
  frontier n_cands=96, n_clean=0, min_deeper=114, max_deeper=188; control
  n_cands=24, n_clean=23, min_deeper=0, max_deeper=29; zero_candidates
  families=ts9/eff9, n=2; totals n=120, families=12,
  families_with_candidates=10, n_clean=23. Prototype matches the Rust run
  exactly (0 mismatches on 8 fields per candidate). All 5/5 bands HIT. No
  candidate-choice lift at the frontier: the failure is a property of the
  family, not of the sampled candidate; minimum sparse support stays 11 (u_j)
  / 10 (Ts).
  Seed-1 t=1830 (chunks 6001-6100, CHUNKS 6100, 22.9 min alone):
  H(1830)=-100.299702081; rebound-continues band [-100.8,-99.0) HIT; all
  other bands MISS (accelerating below by 1.300; strong below by 3.800; very
  strong below by 7.300; stall above by 0.500; turn down above by 1.700;
  plunge above by 4.200). Bins +0.029061, +0.032792, +0.035961, +0.047258,
  +0.049959, +0.049279, +0.053147, +0.057227, +0.059630; last-3 +0.059057;
  mean +0.047002 (from +0.078758); no extrema; no new record (window min
  -101.701954164 at chunk 6001, 4.241 above the all-time record
  -107.460823771 at chunk 5755); drop 129.491966 (443.58%), H/peak2 -3.4358;
  shells 6000/6050/6100: S1 -77.7685/-77.3827/-76.6284, S2
  +7.9350/+8.2847/+8.4603, S3 -12.1571/-12.5076/-12.6975, S4
  -8.2107/-7.9847/-7.8487, S5 -2.0801/-2.1048/-2.1545, S6
  -0.6537/-0.6135/-0.5618, S30+ -5.3236/-5.2724/-5.2335, mid
  -3.4510/-3.5501/-3.6355; changes 6000->6100: S1 +1.140, S2 +0.525, S3
  -0.540, S4 +0.362, S5 -0.074, S6 +0.092, S30+ +0.090, mid -0.185 (net
  +1.4101). Aux 1830: Z3w 0.998140267 HIT (+0.000014158), E 666.046 HIT
  (gamma 5.3390e-7; first-15 5.3227e-7, second-15 5.3553e-7; dE -7.1820;
  last-3 5.2789e-7), wall 0.5938 HIT, d0 0.080067 HIT; all four aux HIT.
  Seed-3 t=666 (chunks 2181-2220, 9.1 min alone): H(666)=-3.157943909;
  rebound-continues band [-3.7,-1.9) HIT; all other bands MISS (accelerating
  below by 1.258; strong below by 3.158; very strong below by 6.158; easing
  above by 0.542; stalling above by 2.342; plunge above by 5.342). Bins
  +0.401457, +0.369105, +0.346704; last-3 +0.311083; mean +0.359001 (from
  +0.450395); drop 54.114678 (106.20%), H/crest2 -0.0620; shells
  2180/2200/2220: S1 -5.6667/-4.6394/-3.8351, S2 +25.3035/+25.6974/+26.0630,
  S3 -15.7419/-14.7385/-13.7672, S4 -11.1353/-10.9021/-10.7673, S5
  +3.9687/+3.8097/+3.6592, S6 +0.3043/+0.3287/+0.3591, S30+
  -9.5875/-9.5825/-9.5333, mid +5.0889/+4.8900/+4.6637; changes 2180->2220:
  S1 +1.832, S2 +0.759, S3 +1.975, S4 +0.368, S5 -0.310, S6 +0.055, S30+
  +0.054, mid -0.425 (net +4.3080). Aux 666: Z3w 0.996186561 HIT (+0.000044742),
  E 1301.851 HIT (gamma 7.6701e-7; first-6 7.8227e-7, second-6 7.5175e-7;
  dE -15.7884), wall 0.6215 HIT, d0ex 0.014967 HIT; all four aux HIT;
  backbone vs seed 1 at 660/666: dZ3 -0.000132/-0.000143, dE -6.02%/-5.98%,
  dwall +0.0440/+0.0448, dd0 -0.034700/-0.034600.
- **Routes wave 52 (ADR-421, 2026-12-30).** Three pre-registered tasks, run
  strictly sequentially (frontier-opt record run 25.8 s, trial 26.0 s,
  identical stdout; seed-1 alone in two passes: chunks 6101-6143 before a
  harness restart then 6144-6200 in 12.9 min; seed-3 alone 8.7 min).
  Constrained margin optimisation over the positive-definite cone with
  accumulated representatives (new example examples/z3_frontier_opt.rs;
  results/z3_frontier_opt.csv 115 lines; 1 unit test; 25.8 s). Setup: u_j and
  Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16 / 3.331e-16), reps 4 /
  23; u_j cubic v_fix -0.320403775, v_global -0.401352713, lmin7 0.003036,
  ||G b_global|| 7.105e-12; 12 families (6 u_j 10-term frontier uj10,
  uj10a..e; 4 Ts 9-term frontier ts9, eff9, ts9a, ts9b; controls ctl_k11 k=11
  and ctl_ts10 k=10), frontier dims 3, controls dim 4. Optimiser: b = B z on
  the unit sphere of the critical space, margin against the accumulated
  representatives, PD lambda_min7 >= 1e-4, 100000 Fibonacci directions (d=3)
  or 36x56x56 Hopf grid (d=4), pattern-search refinement from up to 8 diverse
  PD scan points (180 circle / 160 S^2 directions, h0 0.05 halving 24 times,
  max 80 accepted moves per scale). Round 0: controls lift (ctl_k11 margin
  0.444564, ctl_ts10 0.025409, both n_deeper 0); 8 frontier families with a
  positive-margin PD direction fail round 0 with 113..180 deeper endpoints of
  200 (min V -1.254..-0.295; margins 0.001648..0.147837; n_pd 475..7912; reps
  added 2 for each u_j family, 20 for ts9a, 14 for ts9b); ts9 and eff9 are
  no_positive_margin at round 0 (margins -0.004113 and -0.013125). Round 1:
  all 8 continuing families turn no_positive_margin (margins -0.737741,
  -0.064564, -0.059684, -0.063540, -0.540304, -0.447134, -0.002693,
  -0.001650). Summaries: frontier n_families=10, n_lifts=0,
  n_no_positive_margin=10; control n_families=2, n_lifts=2; totals
  families=12, lifts=2, frontier_lifts=0, control_lifts=2,
  no_positive_margin=10, rounds=20. Prototype matches within 1e-6 on all 20
  round records (0 mismatches). All 9/9 bands HIT. No lift at the
  positive-definite frontier under constrained optimisation either; minimum
  sparse support stays 11 (u_j) / 10 (Ts).
  Seed-1 t=1860 (chunks 6101-6200, CHUNKS 6200): H(1860)=-98.782936241;
  rebound-continues band [-99.5,-98.0) HIT; all other bands MISS
  (accelerating below by 0.783; strong below by 2.783; very strong below by
  6.783; stall above by 0.717; turn down above by 2.217; plunge above by
  4.217). Bins +0.058632, +0.059562, +0.059006, +0.060463, +0.062103,
  +0.061389, +0.054927, +0.043179, +0.025919; last-3 +0.016578; mean +0.050559
  (from +0.047002); no extrema; no new record (window min -100.28230801 at
  chunk 6101, 7.179 above the all-time record -107.460823771 at chunk 5755);
  drop 127.975200 (438.39%), H/peak2 -3.3839; shells 6100/6150/6200: S1
  -76.6284/-75.7056/-74.8744, S2 +8.4603/+8.6567/+8.8622, S3
  -12.6975/-12.9473/-13.4096, S4 -7.8487/-7.8061/-7.8201, S5
  -2.1545/-2.1805/-2.1705, S30+ -5.2335/-5.2329/-5.1911, mid
  -3.6355/-3.6670/-3.6798; changes 6100->6200: S1 +1.754, S2 +0.402, S3
  -0.712, S4 +0.029, S5 -0.016, S6 +0.062, S30+ +0.042, mid -0.044 (net
  +1.5168). Aux 1860: Z3w 0.998154588 HIT (+0.000014321), E 658.617 HIT
  (gamma 5.6448e-7; first-15 5.4967e-7, second-15 5.7930e-7; dE -7.4286;
  last-3 5.9025e-7), wall 0.5949 HIT, d0 0.080667 HIT; all four aux HIT.
  Seed-3 t=678 (chunks 2221-2260, 8.7 min alone): H(678)=+0.161620747;
  rebound-continues band [-1.5,+0.2) HIT; all other bands MISS (accelerating
  below by 0.038; strong below by 2.038; very strong below by 4.338; easing
  above by 1.662; stalling above by 3.662; plunge above by 6.162). Bins
  +0.275741, +0.263718, +0.275946; last-3 +0.291373; mean +0.276630 (from
  +0.359001); no extrema; one zero crossing at t=677.4464 (chunks 2258-2259);
  drop 50.795113 (99.68%), H/crest2 +0.0032; shells 2220/2240/2260: S1
  -3.8351/-3.3536/-2.9932, S2 +26.0630/+26.4993/+27.1320, S3
  -13.7672/-12.8725/-12.0387, S4 -10.7673/-10.6317/-10.4666, S5
  +3.6592/+3.4410/+3.2045, S6 +0.3591/+0.3914/+0.4354, S30+
  -9.5333/-9.4534/-9.3773, mid +4.6637/+4.4455/+4.2656; changes 2220->2260:
  S1 +0.842, S2 +1.069, S3 +1.728, S4 +0.301, S5 -0.455, S6 +0.076, S30+
  +0.156, mid -0.398 (net +3.3196). Aux 678: Z3w 0.996206601 HIT
  (+0.000020040), E 1287.632 HIT (gamma 7.0687e-7; first-6 7.1303e-7,
  second-6 7.0070e-7; dE -14.2191), wall 0.6222 HIT, d0ex 0.015167 HIT; all
  four aux HIT; backbone vs seed 1 at 672/678: dZ3 -0.00016/-0.00017, dE
  -5.92%/-5.85%, dwall +0.0452/+0.0456, dd0 -0.034500/-0.034300.
- **Routes wave 53 (ADR-422, 2026-12-31).** Three pre-registered tasks, run
  strictly sequentially (certificate record run 16.9 s, trial 17.2 s,
  identical stdout; seed-1 alone in five 20-chunk passes, 4.3-4.4 min each,
  21.9 min total; seed-3 alone 8.8 min). Interval branch-and-bound certificate
  at the frontier families (new example examples/z3_frontier_cert.rs;
  results/z3_frontier_cert.csv 87 lines; 1 unit test; 16.9 s). Setup: u_j and
  Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16 / 3.331e-16), reps 4 /
  23; u_j cubic v_fix -0.320403775, v_global -0.401352713, lmin7 0.003036,
  ||G b_global|| 7.105e-12; 12 families as in ADR-421. Round-0 optimiser +
  flow test reproduced wave 52 (margins 0.001648464, 0.147837197,
  0.146963357, 0.146957578, 0.077685768, 0.089167165, -0.004113265,
  -0.013124743, 0.003712545, 0.005533620, 0.444564116, 0.025408864; flows
  n_deeper 113, 135, 131, 129, 163, 161, 180, 162; reps added 2 each u_j
  family, 20 ts9a, 14 ts9b; finals 6/6/6/6/6/6/23/23/43/37). Quotient
  K(z) = W^T H(z) W (7x7; W = orthonormal complement of the 2-dim common
  kernel of H0 and Hk; sv_gap 7.441e7..3.219e8; kern_res 3.789e-10..7.244e-10;
  w_orth <= 3.331e-15; safety 1.0e-7; threshold 9.99e-5). Interval
  branch-and-bound over the 6 cube-map faces of S^2 (padding 1e-12; margin
  upper bound U = min(U1, U2); lambda_min(K) bound ev0(K(zc)) + sum_k rad_k
  |v^T Kk v| + 1e-12; centre counterexample checked with exact 9x9
  ev[2](H(zc)) >= 1e-4): all 10 frontier families certified (uj10 22 boxes,
  uj10a 78, uj10b 186, uj10c 158, uj10d 130, uj10e 150, ts9 138, eff9 290,
  ts9a 98, ts9b 98; leaf 0, depths 4..13; total 1348 boxes), 0 counterexample;
  controls ctl_k11 and ctl_ts10 control_positive (margin 0.444564 / 0.025409,
  boxes 0); summaries frontier n_families=10, n_certified=10,
  n_counterexample=0, n_unresolved=0, total_boxes=1348; control n_families=2,
  n_witness=2; totals families=12, frontier_certified=10,
  frontier_counterexample=0, frontier_unresolved=0, control_witness=2,
  round0_frontier_witnesses=8, boxes=1348. Prototype (numpy proto_cert7.py)
  matches box/prune/depth counts exactly on all 10 families; bounds validated
  2000 boxes x 4 points (max violations 0.0); all 10/10 bands HIT. No
  positive-margin PD direction exists at any of the 10 frontier families
  against their final accumulated representatives; minimum sparse support
  stays 11 (u_j) / 10 (Ts).
  Seed-1 t=1890 (chunks 6201-6300, CHUNKS 6300): H(1890)=-98.240633112;
  stall/oscillation band [-99.5,-98.0) HIT; all other bands MISS. The rebound
  decelerated to a near-stall (minimum bin +0.004161 in 1866.3-1869.3) then
  re-accelerated (peak +0.031226 in 1881.3-1884.3); bins +0.011760, +0.006983,
  +0.004161, +0.011245, +0.015740, +0.018478, +0.027692, +0.031226, +0.027152;
  last-3 +0.027753; mean +0.018077 (from +0.050559); no extrema; no new record
  (window min -98.77925355 at chunk 6201, 8.682 above the all-time record
  -107.460823771 at chunk 5755); drop 127.432897 (436.53%), H/peak2 -3.3653;
  shells 6200/6250/6300: S1 -74.8744/-74.6693/-74.5865, S2
  +8.8622/+9.0088/+9.1643, S3 -13.4096/-13.8301/-14.1442, S4
  -7.8201/-7.6990/-7.4503, S5 -2.1705/-2.1736/-2.1499, S6
  -0.4997/-0.4733/-0.4473, S30+ -5.1911/-5.1357/-5.0359, mid
  -3.6798/-3.6626/-3.5908; changes 6200->6300: S1 +0.288, S2 +0.302, S3 -0.735,
  S4 +0.370, S5 +0.021, S6 +0.052, S30+ +0.155, mid +0.089 (net +0.5423).
  Aux 1890: Z3w 0.998174172 HIT (+0.000019584), E 650.322 HIT (gamma 6.4554e-7
  window; first-15 6.0559e-7, second-15 6.8549e-7; dE -8.2948; last-3
  6.8078e-7; parenthetical gamma band ~4.5-5.5e-7 MISS), wall 0.5959 HIT, d0
  0.081267 HIT; all four aux HIT.
  Seed-3 t=690 (chunks 2261-2300, 8.8 min alone): H(690)=+3.920548950;
  re-acceleration band [+3.2,+4.5) HIT; all other bands MISS. Bins +0.295882,
  +0.315215, +0.324464; last-3 +0.320839; mean +0.313244 (from +0.276630); no
  extrema; no zero crossings; drop 47.036185 (92.31%), H/crest2 +0.0769; shells
  2260/2280/2300: S1 -2.9932/-2.6690/-2.3457, S2 +27.1320/+27.9077/+28.7762,
  S3 -12.0387/-11.2973/-10.6732, S4 -10.4666/-10.2682/-10.0645, S5
  +3.2045/+2.9897/+2.8337, S6 +0.4354/+0.4793/+0.5017, S30+
  -9.3773/-9.2863/-9.1572, mid +4.2656/+4.1304/+4.0497; changes 2260->2300: S1
  +0.647, S2 +1.644, S3 +1.366, S4 +0.402, S5 -0.371, S6 +0.066, S30+ +0.220,
  mid -0.216 (net +3.7589). Aux 690: Z3w 0.996252580 HIT (+0.000045979), E
  1273.493 HIT (gamma 7.2083e-7; dE -14.1390), wall 0.6230 HIT, d0ex 0.015267
  HIT; all four aux HIT and gamma band 6.5-7.5e-7 HIT; backbone vs seed 1 at
  684/690: dZ3 -0.00018/-0.00019, dE -5.80%/-5.76%, dwall +0.0460/+0.0461,
  dd0 -0.034300/-0.034100.
- **Routes wave 54 (ADR-423, 2026-12-31).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 4.7/4.3/4.3/4.3/4.3
  min, 21.9 min total; seed-3 alone 8.7 min, strictly after fluid-t1920). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=1920 (chunks 6301-6400, CHUNKS 6400): H(1920)=-97.577498184;
  rebound-continues band [-98.0,-96.0) HIT; all other bands MISS. The rebound
  decelerated to a trough bin +0.013523 (1908.3-1911.3) then revived to
  +0.023732 (1914.3-1917.3); bins +0.028401, +0.030069, +0.024272, +0.018845,
  +0.017828, +0.017379, +0.013523, +0.015510, +0.023732; last-3 +0.031532;
  mean +0.022104 (from +0.018077); no extrema; no zero crossings; no new
  record (window min -98.232256868 at chunk 6301 is 9.229 above
  -107.460823771; H(1920) sits 9.883 above it); drop 126.769762 (434.26%),
  H/peak2 -3.3426. Shells 6300/6350/6400: S1 -74.5865/-74.4781/-74.5569, S2
  +9.1643/+9.1226/+9.1475, S3 -14.1442/-14.3165/-14.3932, S4
  -7.4503/-7.2253/-7.0214, S5 -2.1499/-2.0964/-1.9661, S6
  -0.4473/-0.4521/-0.4436, S30+ -5.0359/-4.9851/-5.0183, mid
  -3.5908/-3.4484/-3.3256; changes 6300->6400: S1 +0.030, S2 -0.017, S3 -0.249,
  S4 +0.429, S5 +0.184, S6 +0.004, S30+ +0.018, mid +0.265 (net +0.6631). Aux
  1920: Z3w 0.998185147 HIT (+0.000010975), E 642.644 HIT (gamma 6.1238e-7
  window; first-15 6.4691e-7, second-15 5.7786e-7; last-3 5.6759e-7; dE
  -7.6779), wall 0.5971 HIT, d0 0.081867 HIT; all four aux HIT and gamma band
  5.5-7.0e-7 HIT.
  Seed-3 t=702 (chunks 2301-2340, 8.7 min alone): H(702)=+7.321830019;
  re-acceleration band [+7.0,+8.5) HIT; all other bands MISS. Bins +0.303107,
  +0.280295, +0.279162; last-3 +0.266642; mean +0.283440 (from +0.313244); no
  extrema; no zero crossings; drop 43.634904 (85.63%), H/crest2 +0.1437; shells
  2300/2320/2340: S1 -2.3457/-2.0476/-1.8268, S2 +28.7762/+29.5503/+30.3014,
  S3 -10.6732/-10.1530/-9.6571, S4 -10.0645/-9.8763/-9.6565, S5
  +2.8337/+2.6766/+2.4862, S6 +0.5017/+0.5325/+0.5684, S30+
  -9.1572/-9.0041/-8.8689, mid +4.0497/+4.0017/+3.9752; changes 2300->2340: S1
  +0.519, S2 +1.525, S3 +1.016, S4 +0.408, S5 -0.347, S6 +0.067, S30+ +0.288,
  mid -0.074 (net +3.4013). Aux 702: Z3w 0.996285315 HIT (+0.000032735), E
  1260.534 HIT (gamma 6.7269e-7; dE -12.9582), wall 0.6241 HIT, d0ex 0.015267
  MISS; gamma band 7.0-7.6e-7 MISS; backbone vs seed 1 at 696/702: dZ3
  -0.00019/-0.00019, dE -5.74%/-5.71%, dwall +0.0467/+0.0474, dd0
  -0.034000/-0.034000.
- **Routes wave 55 (ADR-424, 2026-12-31).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 4.5/4.7/4.4/4.3/4.3
  min, 22.2 min total; seed-3 alone 8.7 min, strictly after fluid-t1950). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=1950 (chunks 6401-6500, CHUNKS 6500): H(1950)=-96.169041026;
  rebound-continues band [-98.0,-96.0) HIT; all other bands MISS. The rebound
  accelerated bin by bin from +0.020121 (1923.3-1926.3) to +0.073542
  (1944.3-1947.3); bins +0.029265, +0.020121, +0.022816, +0.030678, +0.048504,
  +0.053275, +0.054740, +0.064184, +0.073542; last-3 +0.076522; mean +0.046949
  (from +0.022104); no extrema; no zero crossings; no new record (window min
  -97.567221392 at chunk 6401 is 9.894 above -107.460823771; H(1950) sits 11.292
  above it); drop 125.361305 (429.43%), H/peak2 -3.2943. Shells
  6400/6450/6500: S1 -74.5569/-74.3949/-73.8067, S2 +9.1475/+9.0897/+9.0698,
  S3 -14.3932/-14.4741/-14.5223, S4 -7.0214/-6.7886/-6.5012, S5
  -1.9661/-1.8134/-1.6527, S6 -0.4436/-0.4265/-0.4215, S30+
  -5.0183/-5.0813/-5.1628, mid -3.3256/-3.2397/-3.1717; changes 6400->6500: S1
  +0.750, S2 -0.078, S3 -0.129, S4 +0.520, S5 +0.313, S6 +0.022, S30+ -0.144,
  mid +0.154 (net +1.4085). Aux 1950: Z3w 0.998190142 HIT (+0.000004995), E
  635.662 HIT (gamma 5.6974e-7 window; first-15 5.5979e-7, second-15 5.7969e-7;
  last-3 5.9247e-7; dE -6.9820), wall 0.5982 HIT, d0 0.082267 HIT; all four aux
  HIT and gamma band 5.2-6.8e-7 HIT.
  Seed-3 t=714 (chunks 2341-2380, 8.7 min alone): H(714)=+10.224574523;
  re-acceleration band [+10.2,+11.8) HIT by 0.025; all other bands MISS. Bins
  +0.270528, +0.253621, +0.226774; last-3 +0.211406; mean +0.241895 (from
  +0.283440); no extrema; no zero crossings; drop 40.732159 (79.93%), H/crest2
  +0.2007; shells 2340/2360/2380: S1 -1.8268/-1.7147/-1.7342, S2
  +30.3014/+31.2077/+32.2120, S3 -9.6571/-9.3001/-9.0662, S4
  -9.6565/-9.4174/-9.2247, S5 +2.4862/+2.3051/+2.1459, S6 +0.5684/+0.6125/+0.6663,
  S30+ -8.8689/-8.7409/-8.6727, mid +3.9752/+3.9524/+3.8982; changes 2340->2380:
  S1 +0.093, S2 +1.911, S3 +0.591, S4 +0.432, S5 -0.340, S6 +0.098, S30+ +0.196,
  mid -0.077 (net +2.9027). Aux 714: Z3w 0.996318603 HIT (+0.000033288), E
  1248.284 HIT (gamma 6.4878e-7; dE -12.2507; last-3 6.5128e-7), wall 0.6250
  HIT, d0ex 0.015367 HIT; gamma band 6.2-7.4e-7 HIT; backbone vs seed 1 at
  708/714: dZ3 -0.00020/-0.00019, dE -5.66%/-5.62%, dwall +0.0475/+0.0481, dd0
  -0.033800/-0.033700.
- **Routes wave 56 (ADR-425, 2026-12-31).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 4.4/4.5/4.4/4.4/4.9
  min, 22.6 min total; seed-3 alone 9.1 min, strictly after fluid-t1980). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=1980 (chunks 6501-6600, CHUNKS 6600): H(1980)=-93.223861428;
  accelerating-rebound band [-93.5,-91.0) HIT; all other bands MISS. The
  rebound accelerated from +0.080116 to +0.111347 then eased slightly; bins
  +0.080116, +0.081094, +0.084891, +0.092641, +0.104139, +0.111347, +0.111291,
  +0.106958, +0.106892; last-3 +0.105274; mean +0.098173 (from +0.046949); no
  extrema; no zero crossings; no new record (window min -96.145800729 at chunk
  6501 is 11.315 above -107.460823771; H(1980) sits 14.237 above it); drop
  122.416125 (419.34%), H/peak2 -3.1934. Shells 6500/6550/6600: S1
  -73.8067/-73.0780/-72.4810, S2 +9.0698/+9.1544/+9.3634, S3
  -14.5223/-14.3605/-13.9694, S4 -6.5012/-6.2580/-6.0218, S5
  -1.6527/-1.5464/-1.4189, S6 -0.4215/-0.4466/-0.4696, S30+
  -5.1628/-5.2003/-5.2175, mid -3.1717/-3.1145/-3.0089; changes 6500->6600: S1
  +1.326, S2 +0.294, S3 +0.553, S4 +0.479, S5 +0.234, S6 -0.048, S30+ -0.055,
  mid +0.163 (net +2.9452). Aux 1980: Z3w 0.998214923 HIT (+0.000024781), E
  628.025 HIT (gamma 6.3769e-7 window; first-15 6.3194e-7, second-15 6.4345e-7;
  last-3 6.4996e-7; dE -7.6372), wall 0.5995 HIT, d0 0.082667 HIT; all four aux
  HIT and gamma band 5.4-6.8e-7 HIT.
  Seed-3 t=726 (chunks 2381-2420, 9.1 min alone): H(726)=+12.656753504;
  re-acceleration band [+11.5,+13.0) HIT; all other bands MISS. Bins +0.197150,
  +0.220275, +0.214414; last-3 +0.178983; mean +0.202682 (from +0.241895); no
  extrema; no zero crossings; drop 38.299980 (75.16%), H/crest2 +0.2484; shells
  2380/2400/2420: S1 -1.7342/-1.6563/-1.5006, S2 +32.2120/+33.1732/+34.0702, S3
  -9.0662/-8.8157/-8.6550, S4 -9.2247/-9.1538/-9.0928, S5
  +2.1459/+1.9910/+1.8405, S6 +0.6663/+0.7187/+0.7318, S30+
  -8.6727/-8.6042/-8.4739, mid +3.8982/+3.8138/+3.7364; changes 2380->2420: S1
  +0.234, S2 +1.858, S3 +0.411, S4 +0.132, S5 -0.305, S6 +0.066, S30+ +0.199,
  mid -0.162 (net +2.4322). Aux 726: Z3w 0.996369958 HIT (+0.000051397), E
  1235.396 HIT (gamma 6.9642e-7; dE -12.8876; last-3 6.9465e-7), wall 0.6260
  HIT, d0ex 0.015367 HIT; gamma band 6.1-7.3e-7 HIT; backbone vs seed 1 at
  720/726: dZ3 -0.00019/-0.00017, dE -5.59%/-5.59%, dwall +0.0484/+0.0488, dd0
  -0.033700/-0.033700.
- **Routes wave 57 (ADR-426, 2026-12-31).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 4.8/4.8/4.4/4.6/4.4
  min, 23.0 min total; seed-3 alone 9.5 min, strictly after fluid-t2010). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=2010 (chunks 6601-6700, CHUNKS 6700): H(2010)=-90.421644196;
  accelerating-rebound band [-91.0,-89.0) HIT; all other bands MISS. The
  rebound's slope eased slightly on average (mean +0.0934 vs +0.0982; last-3
  +0.0918) while the level kept rising; bins +0.099312, +0.089867, +0.081916,
  +0.084269, +0.091574, +0.101864, +0.101180, +0.095757, +0.095730; last-3
  +0.091755; no extrema; no zero crossings; no new record (window min
  -93.192948982 at chunk 6601 is 14.268 above -107.460823771; H(2010) sits
  17.039 above it); drop 119.613908 (409.75%), H/peak2 -3.0975. Shells
  6600/6650/6700: S1 -72.4810/-72.1719/-71.7832, S2 +9.3634/+9.5533/+9.8341, S3
  -13.9694/-13.6325/-13.2849, S4 -6.0218/-5.7059/-5.3889, S5
  -1.4189/-1.3343/-1.2949, S6 -0.4696/-0.4703/-0.4774, S30+
  -5.2175/-5.2011/-5.1450, mid -3.0089/-2.9189/-2.8813; changes 6600->6700: S1
  +0.698, S2 +0.471, S3 +0.684, S4 +0.633, S5 +0.124, S6 -0.008, S30+ +0.073,
  mid +0.128 (net +2.8022). Aux 2010: Z3w 0.998236677 HIT (+0.000021754), E
  620.352 HIT (gamma 6.5651e-7 window; first-15 6.6217e-7, second-15 6.5086e-7;
  last-3 6.0304e-7; dE -7.6733), wall 0.6005 HIT, d0 0.083067 HIT; all four aux
  HIT and gamma band 5.9-7.3e-7 HIT.
  Seed-3 t=738 (chunks 2421-2460, 9.5 min alone): H(738)=+14.451404320;
  easing-rebound band [+13.8,+14.5) HIT (0.049 below the [+14.5,+15.5)
  rebound-continues band); all other bands MISS. Bins +0.186122, +0.160891,
  +0.127458; last-3 +0.118838; mean +0.149554 (from +0.202682); no extrema; no
  zero crossings; drop 36.505330 (71.64%), H/crest2 +0.2836; shells
  2420/2440/2460: S1 -1.5006/-1.3273/-1.2090, S2 +34.0702/+34.9505/+35.5911, S3
  -8.6550/-8.5474/-8.4062, S4 -9.0928/-9.0109/-8.9268, S5
  +1.8405/+1.6785/+1.4976, S6 +0.7318/+0.7141/+0.7057, S30+
  -8.4739/-8.3796/-8.3059, mid +3.7364/+3.6305/+3.5048; changes 2420->2460: S1
  +0.292, S2 +1.521, S3 +0.249, S4 +0.166, S5 -0.343, S6 -0.026, S30+ +0.168,
  mid -0.232 (net +1.7947). Aux 738: Z3w 0.996397241 borderline (2.759e-6 below
  the 0.99640 lower edge; 0.99640 in the 5-decimal metric; +0.000027283), E
  1223.986670 HIT (gamma 6.2875e-7; first-6 6.5233e-7, second-6 6.0516e-7; dE
  -11.4088; last-3 6.0516e-7), wall 0.6270 HIT, d0ex 0.015367 HIT; gamma band
  6.5-7.8e-7 MISS (6.29e-7); backbone vs seed 1 at 732/738: dZ3
  -0.00018/-0.00019, dE -5.53%/-5.45%, dwall +0.0492/+0.0495, dd0
  -0.033700/-0.033700.
- **Routes wave 58 (ADR-427, 2027-01-01).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 5.2/5.6/5.8/5.4/5.5
  min, 27.5 min total; seed-3 alone 10.8 min, strictly after fluid-t2040). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=2040 (chunks 6701-6800, CHUNKS 6800): H(2040)=-87.529173712;
  continuing-rebound band [-89.0,-87.0) HIT; all other bands MISS. The rebound
  accelerated across the window (mean +0.0964 vs +0.0934; last-3 +0.1186 vs
  +0.0918); bins +0.087077, +0.085099, +0.088653, +0.094245, +0.094629,
  +0.096064, +0.096398, +0.097482, +0.108424; last-3 +0.118570; no extrema; no
  zero crossings; no new record (window min -90.395070577 at chunk 6701 is 17.066
  above -107.460823771; H(2040) sits 19.932 above it); drop 116.721438 (399.84%),
  H/peak2 -2.9984. Shells 6700/6750/6800: S1 -71.7832/-71.4916/-71.1694, S2
  +9.8341/+10.0351/+10.3185, S3 -13.2849/-12.9035/-12.4565, S4
  -5.3889/-5.0914/-4.8585, S5 -1.2949/-1.2476/-1.1902, S6
  -0.4774/-0.4928/-0.4852, S30+ -5.1450/-5.0188/-4.8464, mid
  -2.8813/-2.8639/-2.8415; changes 6700->6800: S1 +0.614, S2 +0.484, S3 +0.828,
  S4 +0.530, S5 +0.105, S6 -0.008, S30+ +0.299, mid +0.040 (net +2.8925). Aux
  2040: Z3w 0.998246175 HIT (+0.000009498), E 613.507506 HIT (gamma 5.9944e-7
  window; first-15 5.7145e-7, second-15 6.2744e-7; last-3 6.4042e-7; dE -6.8443),
  wall 0.6013 HIT, d0 0.083767 HIT; all four aux HIT and gamma band 5.7-7.2e-7
  HIT.
  Seed-3 t=750 (chunks 2461-2500, 10.8 min alone): H(750)=+15.691226272;
  rebound-continues band [+15.0,+16.0) HIT; all other bands MISS. Bins +0.101610,
  +0.089852, +0.097641; last-3 +0.124020; mean +0.103318 (from +0.149554); no
  extrema; no zero crossings; drop 35.265508 (69.21%), H/crest2 +0.3079; shells
  2460/2480/2500: S1 -1.2090/-1.1628/-0.8641, S2 +35.5911/+36.0779/+36.5196, S3
  -8.4062/-8.2533/-8.1639, S4 -8.9268/-8.8353/-8.7878, S5
  +1.4976/+1.3134/+1.1501, S6 +0.7057/+0.7259/+0.7703, S30+
  -8.3059/-8.2291/-8.1872, mid +3.5048/+3.3934/+3.2542; changes 2460->2500: S1
  +0.345, S2 +0.928, S3 +0.242, S4 +0.139, S5 -0.348, S6 +0.065, S30+ +0.119,
  mid -0.251 (net +1.2398). Aux 750: Z3w 0.996420658 HIT (+0.000023417), E
  1213.152103 HIT (gamma 6.0805e-7; first-6 5.9776e-7, second-6 6.1835e-7; dE
  -10.8347; last-3 6.1835e-7), wall 0.6278 HIT, d0ex 0.015267 HIT; gamma band
  6.0-7.5e-7 HIT; backbone vs seed 1 at 744/750: dZ3 -0.00019/-0.00020, dE
  -5.37%/-5.30%, dwall +0.0496/+0.0498, dd0 -0.033900/-0.033900.
- **Routes wave 59 (ADR-428, 2027-01-01).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 5.6/5.8/4.5/5.1/5.2
  min, 26.2 min total; seed-3 alone 9.7 min, strictly after fluid-t2070). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=2070 (chunks 6801-6900, CHUNKS 6900): H(2070)=-83.982693085;
  accelerating-rebound band [-84.0,-83.0) HIT, landing 0.017 above the
  rebound-continues edge; all other bands MISS. The rebound accelerated on
  average (mean +0.1182 vs +0.0964; last-3 +0.1089 vs +0.1186) while its 3-unit
  slope eased from peak +0.126698 to +0.106416; bins +0.126195, +0.126698,
  +0.123042, +0.116631, +0.117191, +0.116461, +0.120639, +0.118042, +0.106416;
  last-3 +0.108906; no extrema; no zero crossings; no new record (window min
  -87.491979646 at chunk 6801 is 19.969 above -107.460823771; H(2070) sits
  23.478 above it); drop 113.174957 (387.69%), H/peak2 -2.8769. Shells
  6800/6850/6900: S1 -71.1694/-70.7890/-70.7178, S2 +10.3185/+10.7288/+11.1303,
  S3 -12.4565/-11.8863/-11.2002, S4 -4.8585/-4.6163/-4.2645, S5
  -1.1902/-1.1503/-1.0750, S6 -0.4852/-0.4724/-0.4790, S30+
  -4.8464/-4.7029/-4.6005, mid -2.8415/-2.8096/-2.7760; changes 6800->6900: S1
  +0.452, S2 +0.812, S3 +1.256, S4 +0.594, S5 +0.115, S6 +0.006, S30+ +0.246,
  mid +0.066 (net +3.5465). Aux 2070: Z3w 0.998258785 HIT (+0.000012610), E
  606.170 HIT (gamma 6.5768e-7 window; first-15 6.3002e-7, second-15 6.8534e-7;
  last-3 7.0669e-7; dE -7.3375), wall 0.6020 HIT, d0 0.084367 HIT; all four aux
  HIT and gamma band 5.5-7.2e-7 HIT.
  Seed-3 t=762 (chunks 2501-2540, 9.7 min alone): H(762)=+17.592737150;
  re-acceleration band [+17.3,+18.3) HIT; all other bands MISS. Bins +0.142845,
  +0.161081, +0.176175; last-3 +0.157233; mean +0.158459 (from +0.103318); no
  extrema; no zero crossings; drop 33.363997 (65.48%), H/crest2 +0.3452; shells
  2500/2520/2540: S1 -0.8641/-0.3560/+0.0485, S2 +36.5196/+37.0132/+37.7346, S3
  -8.1639/-8.0581/-7.9756, S4 -8.7878/-8.8132/-8.8512, S5
  +1.1501/+1.0344/+0.9560, S6 +0.7703/+0.8172/+0.8687, S30+
  -8.1872/-8.1417/-8.1298, mid +3.2542/+3.0956/+2.9416; changes 2500->2540: S1
  +0.913, S2 +1.215, S3 +0.188, S4 -0.063, S5 -0.194, S6 +0.098, S30+ +0.057,
  mid -0.313 (net +1.9015). Aux 762: Z3w 0.996447759 HIT (+0.000027101), E
  1201.870 HIT (gamma 6.4482e-7; first-6 6.3529e-7, second-6 6.5434e-7; dE
  -11.2821; last-3 6.5434e-7), wall 0.6286 HIT, d0ex 0.015167 borderline (3.33e-5
  below the 0.0152 lower edge; 0.0152 in the 4-decimal metric); gamma band
  6.0-7.5e-7 HIT; backbone vs seed 1 at 756/762: dZ3 -0.00021/-0.00022, dE
  -5.21%/-5.12%, dwall +0.0501/+0.0503, dd0 -0.034100/-0.034200.
- **Routes wave 60 (ADR-429, 2027-01-01).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 5.9/7.1/5.9/5.8/5.4
  min, 30.1 min total; seed-3 alone 11.2 min, strictly after fluid-t2100). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=2100 (chunks 6901-7000, CHUNKS 7000): H(2100)=-79.380372397;
  strong-rebound band >-80.0 HIT; all other bands MISS. The rebound accelerated
  bin by bin through the window from +0.118570 to +0.189603 (mean +0.1534 vs
  +0.1182; last-3 +0.1946 vs +0.1089); bins +0.118570, +0.122502, +0.125762,
  +0.135902, +0.148802, +0.158370, +0.168257, +0.179580, +0.189603; last-3
  +0.194600; no extrema; no zero crossings; no new record (window min
  -83.948482808 at chunk 6901 is 23.512 above -107.460823771; H(2100) sits
  28.080 above it); drop 108.572636 (371.92%), H/peak2 -2.7192. Shells
  6900/6950/7000: S1 -70.7178/-70.4180/-69.7262, S2 +11.1303/+11.5077/+12.0851,
  S3 -11.2002/-10.5202/-9.7448, S4 -4.2645/-3.9005/-3.4825, S5
  -1.0750/-1.0259/-0.9717, S6 -0.4790/-0.4826/-0.4906, S30+
  -4.6005/-4.4760/-4.4042, mid -2.7760/-2.7244/-2.6455; changes 6900->7000: S1
  +0.992, S2 +0.955, S3 +1.455, S4 +0.782, S5 +0.103, S6 -0.012, S30+ +0.196,
  mid +0.130 (net +4.6023). Aux 2100: Z3w 0.998273387 HIT (+0.000014602), E
  598.426 HIT (gamma 7.1156e-7 window; first-15 7.0180e-7, second-15 7.2133e-7;
  last-3 7.5479e-7; dE -7.7435), wall 0.6026 HIT, d0 0.084867 HIT; all four aux
  HIT and gamma band 5.8-7.5e-7 HIT.
  Seed-3 t=774 (chunks 2541-2580, 11.2 min alone): H(774)=+19.924220149;
  re-acceleration band [+19.8,+20.8) HIT, 0.124 above the accelerating-rebound
  boundary; all other bands MISS. Bins +0.144379, +0.158978, +0.217032; last-3
  +0.266511; mean +0.194290 (from +0.158459); no extrema; no zero crossings;
  drop 31.032514 (60.90%), H/crest2 +0.3910; shells 2540/2560/2580: S1
  +0.0485/+0.4699/+1.1069, S2 +37.7346/+38.3916/+39.1020, S3
  -7.9756/-7.9487/-7.8101, S4 -8.8512/-8.8990/-8.9439, S5 +0.9560/+0.8982/+0.8702,
  S6 +0.8687/+0.8775/+0.9100, S30+ -8.1298/-8.1270/-8.0826, mid
  +2.9416/+2.8281/+2.7717; changes 2540->2580: S1 +1.058, S2 +1.367, S3 +0.166,
  S4 -0.093, S5 -0.086, S6 +0.041, S30+ +0.047, mid -0.170 (net +2.3315). Aux
  774: Z3w 0.996480554 HIT (+0.000027010), E 1190.535 HIT (gamma 6.6013e-7;
  first-6 6.5798e-7, second-6 6.6228e-7; dE -11.3347; last-3 6.6228e-7), wall
  0.6294 HIT, d0ex 0.015067 HIT; gamma band 6.0-7.6e-7 HIT; backbone vs seed 1
  at 768/774: dZ3 -0.00023/-0.00024, dE -5.02%/-4.94%, dwall +0.0505/+0.0509,
  dd0 -0.034300/-0.034400.
- **Routes wave 61 (ADR-430, 2027-01-01).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 6.0/5.5/5.5/5.5/5.6
  min, 28.1 min total; seed-3 alone 10.9 min, strictly after fluid-t2130). No
  new deterministic Route-2 task this wave: ADR-422 closed the frontier lift
  question computationally and the remaining routes need theory construction.
  Seed-1 t=2130 (chunks 7001-7100, CHUNKS 7100): H(2130)=-74.707661204;
  accelerating-rebound band [-76.0,-74.0) HIT, 0.708 below the strong-rebound
  boundary; all other bands MISS. The rebound's slope peaked early at +0.198382
  and eased monotonically to +0.112221 (mean +0.1558 vs +0.1534; last-3 +0.1093
  vs +0.1946); bins +0.198382, +0.198030, +0.193071, +0.182688, +0.163063,
  +0.145524, +0.128032, +0.118608, +0.112221; last-3 +0.109275; no extrema; no
  zero crossings; no new record (window min -79.321220733 at chunk 7001 is 28.140
  above -107.460823771; H(2130) sits 32.753 above it); drop 103.899925 (355.92%),
  H/peak2 -2.5592. Shells 7000/7050/7100: S1 -69.7262/-68.7965/-68.2058, S2
  +12.0851/+12.4710/+12.5218, S3 -9.7448/-8.9387/-8.5059, S4
  -3.4825/-3.0457/-2.6084, S5 -0.9717/-0.9196/-0.8188, S6
  -0.4906/-0.5173/-0.5252, S30+ -4.4042/-4.3038/-4.1947, mid
  -2.6455/-2.5113/-2.3706; changes 7000->7100: S1 +1.520, S2 +0.437, S3 +1.239,
  S4 +0.874, S5 +0.153, S6 -0.035, S30+ +0.209, mid +0.275 (net +4.6727). Aux
  2130: Z3w 0.998284872 HIT (+0.000011485), E 591.003 HIT (gamma 6.9962e-7
  window; first-15 7.8167e-7, second-15 6.1757e-7; last-3 5.6154e-7; dE -7.4231),
  wall 0.6034 HIT, d0 0.085367 HIT; all four aux HIT and gamma band 6.0-7.8e-7
  HIT.
  Seed-3 t=786 (chunks 2581-2620, 10.9 min alone): H(786)=+24.308302685;
  strong-rebound band >+23.5 HIT, 0.808 above the re-acceleration boundary; all
  other bands MISS. Bins +0.317969, +0.352606, +0.385720; last-3 +0.415513; mean
  +0.365340 (from +0.194290); no extrema; no zero crossings; drop 26.648431
  (52.30%), H/crest2 +0.4770; shells 2580/2600/2620: S1 +1.1069/+1.9431/+3.1018,
  S2 +39.1020/+39.9276/+40.7634, S3 -7.8101/-7.5665/-7.2786, S4
  -8.9439/-9.0059/-9.0457, S5 +0.8702/+0.9078/+0.9518, S6
  +0.9100/+0.9231/+0.9293, S30+ -8.0826/-7.9688/-7.8359, mid
  +2.7717/+2.7546/+2.7222; changes 2580->2620: S1 +1.995, S2 +1.661, S3 +0.532,
  S4 -0.102, S5 +0.082, S6 +0.019, S30+ +0.247, mid -0.050 (net +4.3841). Aux
  786: Z3w 0.996509417 HIT (+0.000028863), E 1180.056 HIT (gamma 6.2157e-7;
  first-6 6.2933e-7, second-6 6.1382e-7; dE -10.4790; last-3 6.1382e-7), wall
  0.6301 HIT, d0ex 0.014967 HIT; gamma band 6.0-7.8e-7 HIT; backbone vs seed 1
  at 780/786: dZ3 -0.00023/-0.00024, dE -4.85%/-4.76%, dwall +0.0512/+0.0511,
  dd0 -0.034500/-0.034500.
- **Routes wave 62 (ADR-431, 2027-01-01).** Two pre-registered chain tasks, run
  strictly sequentially (seed-1 alone in five 20-chunk passes, 6.0/10.4/12.5/9.2/9.7
  min, 47.8 min total, 15 slow chunks under host load but every pass under the
  900 s gate and no retry; seed-3 alone 11.4 min with one managed retry on chunk
  2624, strictly after fluid-t2160). No new deterministic Route-2 task this wave:
  ADR-422 closed the frontier lift question computationally and the remaining
  routes need theory construction.
  Seed-1 t=2160 (chunks 7101-7200, CHUNKS 7200): H(2160)=-71.696496208;
  rebound-continues band [-73.5,-71.5) HIT, 0.196 below the accelerating-rebound
  band; all other bands MISS. The rebound's slope slowed to a near-constant
  +0.10 (mean +0.1004 vs +0.1558; last-3 +0.0986 vs +0.1093); bins +0.105847,
  +0.102321, +0.102075, +0.102562, +0.100147, +0.098035, +0.098374, +0.097046,
  +0.097774; last-3 +0.098636; no extrema; no zero crossings; no new record
  (window min -74.675399939 at chunk 7101 is 32.785 above -107.460823771;
  H(2160) sits 35.764 above it); drop 100.888760 (345.60%), H/peak2 -2.4560.
  Shells 7100/7150/7200: S1 -68.2058/-67.5131/-66.6217, S2
  +12.5218/+12.4428/+12.2059, S3 -8.5059/-8.2733/-8.0544, S4
  -2.6084/-2.2355/-1.9088, S5 -0.8188/-0.7340/-0.6621, S6
  -0.5252/-0.5324/-0.5507, S30+ -4.1947/-4.0472/-3.9144, mid
  -2.3706/-2.2732/-2.1904; changes 7100->7200: S1 +1.584, S2 -0.316, S3 +0.452,
  S4 +0.700, S5 +0.157, S6 -0.025, S30+ +0.280, mid +0.180 (net +3.0112). Aux
  2160: Z3w 0.998289574 HIT (+0.000004702), E 585.149 HIT (gamma 5.6423e-7
  window; first-15 5.5520e-7, second-15 5.7326e-7; last-3 5.9226e-7; dE -5.8537),
  wall 0.6039 HIT, d0 0.085767 HIT; all four aux HIT and gamma band 5.5-7.5e-7
  HIT.
  Seed-3 t=798 (chunks 2621-2660, 11.4 min alone): H(798)=+29.619635092;
  strong-rebound band >+26.5 HIT, 3.120 above the re-acceleration band; all
  other bands MISS. Bins +0.426772, +0.444323, +0.457199; last-3 +0.445434; mean
  +0.442611 (from +0.365340); no extrema; no zero crossings; drop 21.337099
  (41.87%), H/crest2 +0.5813; shells 2620/2640/2660: S1 +3.1018/+4.3609/+5.4897,
  S2 +40.7634/+41.7538/+43.0644, S3 -7.2786/-7.0516/-6.8576, S4
  -9.0457/-9.0262/-9.0280, S5 +0.9518/+0.9761/+0.9713, S6
  +0.9293/+0.9350/+0.9508, S30+ -7.8359/-7.7291/-7.6094, mid
  +2.7222/+2.6906/+2.6385; changes 2620->2660: S1 +2.388, S2 +2.301, S3 +0.421,
  S4 +0.018, S5 +0.019, S6 +0.021, S30+ +0.226, mid -0.084 (net +5.3113). Aux
  798: Z3w 0.996556616 HIT (+0.000047199), E 1169.230 HIT (gamma 6.5385e-7;
  first-6 6.4626e-7, second-6 6.6144e-7; dE -10.8260; last-3 6.6146e-7), wall
  0.6308 HIT, d0ex 0.014867 HIT; gamma band 5.5-7.5e-7 HIT; backbone vs seed 1
  at 792/798: dZ3 -0.00024/-0.00022, dE -4.70%/-4.65%, dwall +0.0511/+0.0513,
  dd0 -0.034700/-0.034800; chunk 2624 failed on first attempt (exit -1073740791)
  and succeeded on immediate retry, trajectory continuous across it.
- **Provenance correction (ADR-343).** The published series is periodic only to
  `t=26.1`; the historical chain resumed at chunk 88 in a mode that froze a
  seed-specific boundary shell, which suppressed `Z3w` by ~0.01 and inflated the
  late energy by ~20% (7643 vs 9157 at t=72). Every `t>=26.4` number in
  ADR-339/340/341 is superseded by `results/z3_quench_periodic.csv`; the
  "asymptote not converged" reading is retracted.
- The smooth analytic seed reaches `Z3w=0.9956` at t=10.8 with its wall pinned
  at `0.032`.
- The quench texture is **frozen**: wall `0.63-0.65`, components 3-4 (one per
  vacuum), label correlation 2-3 cells versus 8-10 for the analytic domains;
  `xi=0.63` never grows.
- Seed- and N-independent (N=64/112 at matched early t; wall `0.648-0.654`).
- Energy: the random texture sits **60-73x** above the smooth state
  (E2-dominated), relaxing a factor 2 over t=20; no coarsening. The 60-73x is
  the endpoint ratio of a **continuous family** (DH-2, ADR-333): seeding the
  smooth state with `eps x` isotropic noise moves the wall from `0.032` up to
  the quench `0.65` with no finite critical eps, and any `eps >= 1e-4` seeds a
  zero-energy label haze (same `Z3w` trajectory to 5 digits, wall `0.20` at
  t=3) that anneals exponentially (`A=0.049`, `tau=11.1`; wall `0.24` at
  t=0.9 -> `0.088` at t=18, approaching the analytic `0.032`), so the smooth
  basin does attract, only slowly.
- No chiral twist (complex Z3 real, `|Im| <= 1.4e-3`).

## What the ratio-sector tests say

- **H2**: a single perturbation does not fit (best `eps=+0.0486`, RMS 0.109 vs
  the universal 0.1115); the mixing is sector-specific.
- **H4**: the ES-19 `lambda ~ N^-2.76` is a `tau` artifact; in `tau` the rate
  **rises** ~N^2.3; only `A=1.30-1.35` survives.
- **H1**: the Z3 phase is a relabelling (`Q` Z3-invariant to 1e-15); a linear
  SM-charge fit organizes the four shapes into the doublets `(nu,e)` and
  `(d,u)` but only as a 4-parameter parametrization; the `2/15`-`1/64`
  closeness is post-hoc. The doublet structure itself is **multiplicative**
  (splitting/center `0.0695` vs `0.0724`, 4.1% apart) and the centers are
  linear in `Y` at slope `0.353470` (0.023% below `1/(2 sqrt 2)`; the
  convention-free invariant is `alpha(Y_q-Y_l) = 0.235647` vs
  `1/(3 sqrt 2) = 0.235702`). The free fit is `kappa=0.071267`,
  `r0=0.803018`, in-sample RMS `0.00107`, leave-one-out RMS `0.0045`, so
  only the center law predicts: fixing `r0` and `kappa` from the lepton
  doublet gives the quark center to 0.02% and its splitting to 4.0%.
  `kappa/alpha = 0.2016` is 0.8% from 1/5 but **not derived**; the heaviness
  sign is `tau = sign(Y T3)`; and circulants share the Fourier basis, so the
  model predicts CKM = PMNS = identity, which is falsified (DH-3, ADR-335
  corrected by ADR-337).
- The confinement `Q` is `0.50-0.58`, never `2/3`; the multisector shape spread
  is `0.615-0.912`.

## Hypothesis register

DH-1 confirmed out of sample (ADR-331/332); DH-2 answered - no basin
boundary, the smooth state is marginal but attracting with an exponential
haze anneal (ADR-333/334); DH-3 qualified positive - the doublet splitting is
multiplicative, the center law predicts the quark center to 0.02%, kappa is
a free parameter, the heaviness sign follows sign(Y T3), and the model
predicts identity mixing, which is falsified (ADR-335, corrected by ADR-337);
DH-4 now computable - the texture-to-ratio coupling has a measured transfer
function (delta r = -0.497 per unit g_wall for the Z3w operator;
sign flips with the wall measure), so a two-texture shape measurement at
1e-3 reaches g_wall ~ 2-5e-3; no existing data bounds it (ADR-336/338). Every pre-registered hypothesis is now dispositioned.

## The honest conclusion

The corpus supports a **scale/ratio split**, not a single-field unification
(H5). The two sectors are separate: the texture is a hidden-sector scale
(60-73x), and the ratio sector is algebraic. A unified theory needs the
missing structure (spin, gauge charge, generations) or a coupling term the
current Lagrangian lacks. **Claim 15 remains UNVERIFIED.**

## What would change the verdict

1. A coupling term that maps the Z3 texture to the ratio sector - now
   computable: the spectator-root test gives its transfer function in 5 min
   (ADR-338), so the open question is only g_wall's value.
2. A non-Z3 discrete quantum number that predicts the four `r_s` from the SM
   charges (H1 strong form) - now needed only for `kappa`, since the tau sign
   follows `sign(Y T3)`.
3. A dynamics that moves `r` to `1/sqrt2` for the leptons only.
4. A non-circulant deformation that produces CKM/PMNS mixing, which the
   current model predicts to be zero.

## Data

`results/z3_quench_gauss.csv`, `results/z3_analytic_ext.csv`,
`results/texture_energy.csv`, `results/z3_n112_gauss.csv`,
`results/h1_z3_phase.csv`, `results/h1_charge_fit.csv`,
`results/h1_charge_fractions.csv`, `results/h2_perturbed_circulant.csv`,
`results/h4_tau_audit.csv`, `results/multisector_shape_fit.csv`,
`results/confinement_scan.csv`, `results/dh3_doublet_relation.csv`, `results/z3_basin_eps.csv`.
- **Routes wave 63 (ADR-432, 2027-01-01).** Two pre-registered chain tasks, run strictly
sequentially (seed-1 alone across five 20-chunk passes, 10.6/12.3/2.8-resume/7.0/6.0 min, two
managed 0xC0000409 fail-fast reruns (7251, 7254) and one app-server restart orphaning pass 4
after chunk 7261, resumed at 7262; 100/100 chunks, every segment under the 900 s gate; seed-3
alone 10.7 min with no failures, strictly after fluid-t2190). fluid-t2190 (n64q_clean chunks
7201-7300, CHUNKS 7300): H(2190)=-68.252960640; accelerating-rebound band [-69.0,-68.2) HIT;
all other bands MISS (turn down/descent above by 11.747, stall above by 7.747, rebound stalls
above by 5.247, decelerating above by 3.247, easing rebound above by 1.747, rebound continues
above by 0.747, strong below by 0.047, very strong below by 2.253, plunge above by 16.747);
bins +0.101438 to a peak +0.126953 (2178.3-2181.3) then +0.119203, +0.113351; last-3 +0.109185;
mean +0.114785 (from +0.100372); no extrema; no zero crossings; no new record (window min
-71.666672336 at chunk 7201 is 35.794 above -107.460823771; H(2190) sits 39.208 above it); drop
97.445225 (333.80%), H/peak2 -2.3380; shells 7200/7250/7300: S1 -66.6217/-65.5417/-64.3289, S2
+12.2059/+12.0117/+11.9386, S3 -8.0544/-7.8239/-7.6812, S4 -1.9088/-1.6661/-1.5438, S5
-0.6621/-0.5846/-0.4700, S6 -0.5507/-0.5733/-0.5745, S30+ -3.9144/-3.7547/-3.6146, mid
-2.1904/-2.0930/-1.9787; changes 7200->7300: S1 +2.293, S2 -0.267, S3 +0.373, S4 +0.365, S5
+0.192, S6 -0.024, S30+ +0.300, mid +0.212 (net +3.4435); aux 2190: Z3w 0.998312900 HIT
(+0.000023326), E 578.881 HIT (gamma 6.1680e-7 window; first-15 6.5304e-7, second-15 5.8056e-7;
last-3 5.2275e-7; dE -6.2679), wall 0.6043 HIT, d0 0.086267 HIT; 4/4 aux HIT and gamma band
5.3-7.3e-7 HIT. fluid-s3ext57 (n64q_s3 chunks 2661-2700, CHUNKS 7300): H(810)=+34.928796885;
re-acceleration band [+34.8,+35.8) HIT; all other bands MISS (turn down/fade above by 10.929,
fading rebound above by 7.929, decelerating above by 5.429, easing rebound above by 3.429,
rebound continues above by 1.429, accelerating rebound above by 0.129, strong below by 0.871,
plunge above by 35.929); bins +0.439722, +0.430397, +0.449332; last-3 +0.451332; mean +0.442430
(flat vs +0.442611); no extrema; no zero crossings; drop 16.027937 (31.45%), H/crest2 +0.6855;
shells 2660/2680/2700: S1 +5.4897/+6.4315/+7.3828, S2 +43.0644/+44.4601/+45.9532, S3
-6.8576/-6.6845/-6.5540, S4 -9.0280/-9.0116/-9.0170, S5 +0.9713/+1.0145/+1.0710, S6
+0.9508/+0.9436/+0.9296, S30+ -7.6094/-7.4512/-7.2667, mid +2.6385/+2.5285/+2.4297; changes
2660->2700: S1 +1.893, S2 +2.889, S3 +0.304, S4 +0.011, S5 +0.100, S6 -0.021, S30+ +0.343, mid
-0.209 (net +5.3092); aux 810: Z3w 0.996612477 HIT (+0.000055861), E 1158.316 HIT (gamma
6.7156e-7 window; first-6 6.7075e-7, second-6 6.7236e-7; last-3 6.7236e-7; dE -10.9142), wall
0.6316 HIT, d0ex 0.014767 HIT; 4/4 aux HIT and gamma band 5.5-7.5e-7 HIT; backbone vs seed 1 at
804/810: dZ3 -0.00022/-0.00021, dE -4.61%/-4.56%, dwall +0.0518/+0.0521, dd0
-0.034900/-0.035000.
- **Routes: rigorous re-enclosure of the frontier certificate (ADR-433, 2027-01-01, task
uni-front-rigorous).** The ADR-422 interval branch-and-bound certificate was re-proved with all
three fudge parameters removed: new examples/z3_frontier_rigorous.rs computes every bound in
directed outward interval arithmetic (padding-free face enclosures; Rayleigh-quotient PD prune
on the fixed centre eigenvector, no eigensolver-accuracy assumption; rigorous safety 8 max_j
rho_j + 4 gdef (||H||+||K||) asserted < 1e-5, with rho_j by interval evaluation of the signed
product - the componentwise |H| |v| shortcut destroys the kernel cancellation and was caught by
the safety assertion at 54.4 on the first run). All 10 frontier families certify (980 boxes,
max_depth <= 13, 0 leaves; per-family safety 2.0e-9..4.1e-9, two orders under the replaced 1e-7
fudge), 0 candidate_witness, 0 unresolved; controls reproduce their ADR-422 witnesses exactly
(0.444564116 / 0.025408864); three independent runs byte-identical. Kill test passed on all
three arms: minimum sparse support stays 11 (u_j) / 10 (Ts); remaining routes are the analytic
selection criterion for b and the full-orbit proof. Data: results/z3_frontier_rigorous.csv.
- **Routes wave 64 (ADR-434, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 alone across five 20-chunk passes, 8.9/8.0/11.3/10.4/7.3 min,
100/100 chunks, zero failures, nine slow chunks 41-57 s under host load, every pass under the
900 s gate; seed-3 alone 10.3 min with no failures, strictly after fluid-t2220). fluid-t2220
(n64q_clean chunks 7301-7400, CHUNKS 7400): H(2220)=-65.733172179; decelerating-rebound band
[-66.0,-65.5) HIT; all other bands MISS (turn down above by 2.767, stall above by 1.267,
rebound stalls above by 0.733, easing below by 0.233, rebound continues below by 0.733,
accelerating below by 1.333, strong below by 1.733, very strong below by 3.233, plunge above by
6.267); the rebound decelerated for the first time since t=2130: bins +0.105085 down to
+0.075178, last-3 +0.075791, mean +0.083993 (from +0.114785); no extrema; no zero crossings; no
new record (window min -68.220753471 at chunk 7301 is 39.240 above -107.460823771; H(2220) sits
41.728 above it); drop 94.925436 (325.17%), H/peak2 -2.2517; shells 7300/7350/7400: S1
-64.3289/-63.4528/-62.7750, S2 +11.9386/+11.8840/+11.8229, S3 -7.6812/-7.5641/-7.4018, S4
-1.5438/-1.4214/-1.3047, S5 -0.4700/-0.3600/-0.2919, S6 -0.5745/-0.5569/-0.5487, S30+
-3.6146/-3.5031/-3.4001, mid -1.9787/-1.9061/-1.8339; changes 7300->7400: S1 +1.554 (rate
halved to +0.0452..+0.0584), S3 +0.279 (accelerating in the second half), S4 +0.239, S30+
+0.215, S5 +0.178, mid +0.145, S6 +0.026 (flipped positive), S2 -0.116 the only decline (net
+2.5198); aux 2220: Z3w 0.998314053 HIT (flat, +0.000001153), E 574.237 HIT (gamma 4.656e-7
window, halves 5.020e-7/4.292e-7, last-3 4.132e-7, dE -4.6436), wall 0.6049 HIT, d0 0.086767
HIT; 4/4 aux HIT and gamma band 5.5-7.5e-7 MISS (window below the lower edge - the quench keeps
cooling; recorded honestly). fluid-s3ext58 (n64q_s3 chunks 2701-2740, CHUNKS 7400):
H(822)=+39.904776835; rebound-continues band [+39.5,+40.3) HIT; all other bands MISS (fade
above by 3.905, fading above by 2.405, decelerating above by 0.405, accelerating below by
0.395, re-acceleration below by 1.195, strong below by 1.595, plunge above by 40.905);
decelerated for a second window: bins +0.427697, +0.433519, +0.404263; last-3 +0.389034, mean
+0.414665 (from +0.442430); no extrema; no zero crossings; drop 11.051957 (21.69%), H/crest2
+0.7831; shells 2700/2720/2740: S1 +7.3828/+8.4029/+9.2981, S2 +45.9532/+47.2276/+48.3289, S3
-6.5540/-6.4606/-6.3216, S4 -9.0170/-9.0233/-8.9534, S5 +1.0710/+1.1342/+1.2060, S6
+0.9296/+0.9258/+0.9476, S30+ -7.2667/-7.0640/-6.8949, mid +2.4297/+2.3725/+2.2940; changes
2700->2740: S2 +2.376 (rate eased to +0.1836), S1 +1.915, S30+ +0.372, S3 +0.232, S5 +0.135, S4
+0.064 (flipped positive), S6 +0.018, mid -0.136 (net +4.9760); aux 822: Z3w 0.996644052 HIT, E
1148.217 HIT (gamma 6.328e-7 window; dE -10.0994), wall 0.6323 HIT, d0ex 0.014567 HIT; 4/4 aux
HIT and gamma band 5.8-7.6e-7 HIT. Backbone vs seed 1 at 816/822: dZ3 -0.00020/-0.00022, dE
-4.49%/-4.40%, dwall +0.0522/+0.0526, dd0 -0.035300/-0.035400. Route 2 unchanged (ADR-433
rigorous certificate stands); wave 65 pre-registered in ADR-434. Data:
results/z3_hopf_ext2220.csv, results/z3_seed3_hopf_rebound59.csv.
- **Routes wave 65 (ADR-435, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 across five 20-chunk passes 7.3/8.8/7.5/5.8/5.6 min, 100/100
chunks, zero failures; seed-3 one 40-chunk pass 11.7 min, zero failures, strictly after).
fluid-t2250 (n64q_clean, chunks 7401-7500, CHUNKS 7500): H(2250) = -63.739299871;
easing-rebound band [-64.0,-63.4) HIT; all other bands MISS (turn/descent above by 2.261, stall
above by 1.461, decelerating above by 0.261, continues below by 0.339, accelerating below by
0.939, strong below 1.739, plunge above by 3.961). The rebound eased further: mean +0.066462
from +0.083993, last-3 +0.064552; bins +0.073209 down to +0.061067 then flattening and ticking
up to +0.065862 in the final third; no extrema; no zero crossings; no new record (window min
-65.710552 at 7401 is 41.750 above -107.460824; H sits 43.722 above it); drop 92.931564 (318.34
percent), H/peak2 -2.1834. Against the registered parents: 0.280 below last-3 (-63.46), 0.526
below mean (-63.21), 0.261 below steady (-63.48), 1.306 below re-acceleration (-62.43), 0.794
above easing (-64.53), 2.893 above turn-down (-66.63). Shells 7400/7450/7500: S1
-62.7750/-62.0974/-61.4474; S2 +11.8229/+11.7508/+11.5306; S3 -7.4018/-7.2291/-7.0196; S4
-1.3047/-1.1862/-1.0162; S5 -0.2919/-0.2653/-0.2501; S6 -0.5487/-0.5452/-0.5272; S30+
-3.4001/-3.3618/-3.3269; mid7-29 -1.8339/-1.7620/-1.6824; totals -65.7332/-64.6962/-63.7393.
Rates 7400-7450 | 7450-7500: S1 +0.0452 | +0.0433; S2 -0.0048 | -0.0147; S3 +0.0115 | +0.0140;
S4 +0.0079 | +0.0113; S5 +0.0018 | +0.0010; S6 +0.0002 | +0.0012; S30+ +0.0026 | +0.0023; mid
+0.0048 | +0.0053; total +0.0691 | +0.0638. Changes 7400->7500: S1 +1.328 (largest, rate steady
~+0.044), S3 +0.382 (accelerating: +0.0115 -> +0.0140), S4 +0.288, mid +0.151, S30+ +0.073, S5
+0.042, S6 +0.021, S2 -0.292 (drain accelerating: -0.0048 -> -0.0147); net +1.9939. Aux: Z3w
0.99831 HIT (flat); E 569.885 HIT (dE -4.352; gamma 4.432e-7, halves 4.202e-7/4.664e-7); wall
0.6053 HIT; d0 0.087167 HIT; 4/4 aux HIT and the lowered gamma band 3.4-5.2e-7 HIT.
fluid-s3ext59 (n64q_s3, chunks 2741-2780, one 40-chunk pass 11.7 min, zero failures, strictly
after): H(834) = +43.812972967; fading-rebound band [+43.0,+44.2) HIT; all other bands MISS
(turn/fade above by 0.813; decelerating/continues/re-acceleration/strong below by
0.387/0.787/1.313/1.963; plunge above by 44.813). Third consecutive decelerating window: bins
+0.362289, +0.343704, +0.302876; last-3 +0.285617, mean +0.325683 (from +0.414665); no extrema;
no zero crossings; drop 7.143761 (14.02 percent); H/crest2 +0.8598 (86.0 percent recovered).
Against the registered parents: 0.760 below last-3 (+44.57), 1.068 below mean (+44.88), 0.943
below steady (+44.76), 1.732 below re-acceleration (+45.54), 0.308 above easing (+43.50), 4.508
above turn-down (+39.30). Shells 2740/2760/2780: S1 +9.2981/+9.9981/+10.4960; S2
+48.3289/+49.3094/+50.0336; S3 -6.3216/-6.1830/-6.0839; S4 -8.9534/-8.8484/-8.7175; S5
+1.2060/+1.2868/+1.3601; S6 +0.9476/+0.9904/+1.0543; S30+ -6.8949/-6.7220/-6.5358; mid7-29
+2.2940/+2.2060/+2.2064; totals +39.9048/+42.0373/+43.8130. Rates 2740-2760 | 2760-2780: S1
+0.1167 | +0.0830; S2 +0.1634 | +0.1207; S3 +0.0231 | +0.0165; S4 +0.0175 | +0.0218; S5 +0.0135
| +0.0122; S6 +0.0071 | +0.0106; S30+ +0.0288 | +0.0310; mid -0.0147 | +0.0001; total +0.3554 |
+0.2959. Changes 2740->2780: S2 +1.705 (largest; rate eased to +0.1207), S1 +1.198 (eased to
+0.0830), S30+ +0.359, S3 +0.238, S4 +0.236, S5 +0.154, S6 +0.107; mid -0.088; net +3.9082.
Aux: Z3w 0.99668 HIT; E 1138.503 HIT (dE -9.714; gamma 6.192e-7); wall 0.6328 HIT; d0ex
0.014467 HIT; 4/4 aux and gamma band 5.6-7.2e-7 HIT. Backbone vs seed 1 at 828/834: dZ3
-0.00022/-0.00021, dE -4.31/-4.21 percent, dwall +0.0528/+0.0528, dd0 -0.035500/-0.035600.
Route 2 unchanged (ADR-433). Wave 66 pre-registered in ADR-435 (all parents recomputed by
script). Data: results/z3_hopf_ext2250.csv, results/z3_seed3_hopf_rebound60.csv.
- **Routes wave 66 (ADR-436, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 4.8/5.5/7.2/6.6/6.3 min, 30.4 min total,
100/100 chunks, zero failures, three slow-chunk notes under host load; seed-3 one 40-chunk pass
14.1 min, zero failures, one slow-chunk note, strictly after). fluid-t2280 (n64q_clean chunks
7501-7600, CHUNKS 7600): H(2280)=-61.974331612; easing band [-62.6,-61.95) HIT; all other bands
MISS (< -65.5 plunge MISS above by 3.526; [-65.5,-63.4) turn down/descent MISS above by 1.426;
[-63.4,-62.6) decelerating MISS above by 0.626; [-62.6,-61.95) easing HIT; [-61.95,-61.55]
hold/continues MISS below by 0.024; [-61.55,-60.5) re-acceleration MISS below by 0.424; > -60.5
strong MISS below by 1.474); the easing held for a second consecutive window (mean +0.058832
from +0.066462; last-3 +0.052989 from +0.064552; bins +0.063194, +0.062591, +0.062748,
+0.064198, +0.063011, +0.057794, +0.054335, +0.052907, +0.053499 - floor near +0.053 in the
final third); no extrema; no zero crossings; no new record (window min -63.720073794 at 7501,
43.741 above -107.460823771; H sits 45.486 above it); drop 91.166596 (312.30 percent), H/peak2
-2.1230; shells 7500/7550/7600: S1 -61.4474/-60.9576/-60.6125; S2 +11.5306/+11.3638/+11.1418;
S3 -7.0196/-6.7543/-6.4812; S4 -1.0162/-0.8293/-0.6131; S5 -0.2501/-0.2233/-0.2253; S6
-0.5272/-0.5051/-0.4660; ge30 -3.3269/-3.2906/-3.2232; mid -1.6824/-1.5949/-1.4950; total
-63.7393/-62.7911/-61.9743; changes 7500->7600: S1 +0.835, S2 -0.389, S3 +0.538, S4 +0.403, S5
+0.025, S6 +0.061, ge30 +0.104, mid +0.187; net +1.7650. Aux 2280: Z3w 0.998321 HIT (flat), E
565.304 HIT (dE -4.580; gamma window 4.742e-7, halves 4.806e-7/4.673e-7), wall 0.6058 HIT, d0
0.087567 HIT; 4/4 aux HIT and the gamma band 3.6-5.4e-7 HIT. fluid-s3ext60 (n64q_s3 chunks
2781-2820): H(846)=47.448677384; decelerating-hold band [+47.0,+47.6) HIT; all other bands MISS
(< -1.0 plunge MISS above by 48.449; [-1.0,+45.9) turn/stronger fade MISS above by 1.549;
[+45.9,+47.0) fading MISS above by 0.449; [+47.0,+47.6) decelerating hold HIT; [+47.6,+48.3]
continues at mean rate MISS below by 0.151; [+48.3,+49.3] re-acceleration MISS below by 0.851;
> +49.3 strong MISS below by 1.851); the rebound turned back up bin by bin (mean +0.302975 from
+0.325683; last-3 +0.312917 from +0.285617) after three fading windows, within 0.001 of the
steady parent; drop 3.508057 (6.88 percent of crest 2), H/crest2 +0.9312 (93.1 percent
recovered); shells 2780/2800/2820: S1 +10.4959/+10.9360/+11.4149; S2
+50.0336/+50.7330/+51.5656; S3 -6.0839/-5.9714/-5.8329; S4 -8.7175/-8.6409/-8.5559; S5
+1.3601/+1.4382/+1.5001; S6 +1.0543/+1.0984/+1.1307; ge30 -6.5358/-6.3255/-6.1348; mid
+2.2064/+2.2789/+2.3611; total +43.8130/+45.5466/+47.4487; changes 2780->2820: S1 +0.919, S2
+1.532, S3 +0.251, S4 +0.162, S5 +0.140, S6 +0.076, ge30 +0.401, mid +0.155; net +3.6357. Aux
846: Z3w 0.996704 HIT, E 1128.876 HIT (dE -9.627; gamma window 6.276e-7), wall 0.6335 HIT, d0ex
0.014267 HIT; 4/4 aux and the gamma band 5.4-7.0e-7 HIT. Backbone vs seed 1 at 840/846: dZ3
-0.00021/-0.00022, dE -4.13/-4.08 percent, dwall 0.0531/0.0532, dd0 -0.035800/-0.036000. Route
2 unchanged (ADR-433 certificate stands). Wave 67 pre-registered in ADR-436. Data:
results/z3_hopf_ext2280.csv, results/z3_seed3_hopf_rebound61.csv.
- **Routes wave 67 (ADR-437, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 5.7/5.1/5.2/5.0/5.3 min, 26.3 min total,
100/100 chunks, zero failures, no slow-chunk notes; seed-3 one 40-chunk pass 10.7 min, zero
failures, no slow-chunk notes, strictly after). fluid-t2310 (n64q_clean chunks 7601-7700,
CHUNKS 7700): H(2310)=-60.990053765; easing band [-61.3,-60.6) HIT; all other bands MISS (<
-63.5 plunge MISS above by 2.510; [-63.5,-62.4) turn down/descent MISS above by 1.410;
[-62.4,-61.3) decelerating MISS above by 0.310; [-61.3,-60.6) easing HIT; [-60.6,-60.3] hold
MISS below by 0.390; [-60.3,-60.1) continues MISS below by 0.690; [-60.1,-59.2) re-acceleration
MISS below by 0.890; > -59.2 strong MISS below by 1.790); the rebound decelerated past the
easing parent (mean +0.032809 from +0.058832; last-3 +0.034903; bins +0.049876, +0.041136,
+0.031919, +0.027169, +0.025536, +0.024630, +0.026962, +0.030877, +0.033259 - V-shaped, trough
+0.024630 then three rising bins); below every positive parent for the first time (last-3
parent -60.38, actual below by 0.605; mean parent -60.21, actual below by 0.781; steady parent
-60.37, actual below by 0.621; re-acceleration parent -59.27, actual below by 1.716; easing
parent -60.77, actual below by 0.216; turn down parent -62.87, actual above by 1.884); no
extrema; no zero crossings; no new record (window min -61.958764081 at 7601, 45.502 above
-107.460823771; H sits 46.471 above it); drop 90.182318 (308.93 percent), H/peak2 -2.0893;
shells 7600/7650/7700: S1 -60.6125/-60.4639/-60.2586; S2 +11.1418/+10.7498/+10.2696; S3
-6.4812/-6.1885/-5.9062; S4 -0.6131/-0.3861/-0.1563; S5 -0.2253/-0.2307/-0.2444; S6
-0.4660/-0.4148/-0.3830; ge30 -3.2232/-3.1414/-3.0651; mid -1.4950/-1.3636/-1.2461; total
-61.9743/-61.4394/-60.9901; changes 7600->7700: S1 +0.354, S2 -0.872, S3 +0.575, S4 +0.457, S5
-0.019, S6 +0.083, ge30 +0.158, mid +0.249; net +0.9843. Aux 2310: Z3w 0.998326 HIT (flat), E
560.742 HIT (dE -4.562; gamma window 4.820e-7, halves 4.791e-7/4.804e-7), wall 0.6060 HIT at
the lower band edge, d0 0.087967 HIT; 4/4 aux HIT and the gamma band 3.7-5.5e-7 HIT.
fluid-s3ext61 (n64q_s3 chunks 2821-2860): H(858)=50.295326237; decelerating-hold band
[+49.9,+51.15) HIT; all other bands MISS (< -1.0 plunge MISS above by 51.295; [-1.0,+48.5)
turn/stronger fade MISS above by 1.795; [+48.5,+49.9) fading MISS above by 0.395;
[+49.9,+51.15) decelerating hold HIT; [+51.15,+51.45] continues MISS below by 0.855;
[+51.45,+52.6] re-acceleration MISS below by 1.155; > +52.6 strong MISS below by 2.305); the
wave-66 re-acceleration did not extend (mean +0.237221 from +0.302975; last-3 +0.204546; bins
+0.280465, +0.238325, +0.215654); below every hold parent (last-3 parent 51.20, actual below by
0.908; mean parent 51.08, actual below by 0.789; steady parent 51.31, actual below by 1.014;
re-acceleration parent 52.49, actual below by 2.193; easing parent 49.85, actual above by
0.447; turn down parent 46.85, actual above by 3.447); drop 0.661408 (1.30 percent of crest 2),
H/crest2 +0.9870 (98.7 percent recovered - closest approach yet); shells 2820/2840/2860: S1
+11.4149/+11.6970/+11.8627; S2 +51.5656/+52.3166/+52.8994; S3 -5.8329/-5.7454/-5.6292; S4
-8.5559/-8.4374/-8.3220; S5 +1.5001/+1.5646/+1.6097; S6 +1.1307/+1.1632/+1.1841; ge30
-6.1348/-5.9497/-5.7798; mid +2.3611/+2.4192/+2.4704; total +47.4487/+49.0281/+50.2953; changes
2820->2860: S1 +0.448, S2 +1.334, S3 +0.204, S4 +0.234, S5 +0.110, S6 +0.053, ge30 +0.355, mid
+0.109; net +2.8466. Aux 858: Z3w 0.996740 HIT, E 1119.348 HIT (dE -9.528; gamma window
6.221e-7), wall 0.6342 HIT, d0ex 0.013967 HIT; 4/4 aux and the gamma band 5.6-7.2e-7 HIT.
Backbone vs seed 1 at 852/858: dZ3 -0.00021/-0.0002, dE -4.06/-4.03 percent, dwall
0.0532/0.0533, dd0 -0.036300/-0.036600. Route 2 unchanged (ADR-433 certificate stands). Wave 68
pre-registered in ADR-437. Data: results/z3_hopf_ext2310.csv,
results/z3_seed3_hopf_rebound62.csv.
- **Routes wave 68 (ADR-438, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 7.0/7.9/5.6/5.3/5.4 min, 31.2 min total,
100/100 chunks, zero failures, two slow-chunk notes under host load; seed-3 one 40-chunk pass
12.7 min, zero failures, one slow-chunk note, strictly after). fluid-t2340 (n64q_clean chunks
7701-7800, CHUNKS 7800): H(2340)=-59.296024915; re-acceleration band [-59.7,-58.2) HIT; all
other bands MISS (< -62.5 plunge MISS above by 3.204; [-62.5,-61.0) turn down/descent MISS
above by 1.704; [-61.0,-60.05) decelerating MISS above by 0.754; [-60.05,-59.9] hold MISS above
by 0.604; [-59.9,-59.7) easing MISS above by 0.404; [-59.7,-58.2) re-acceleration HIT; > -58.2
strong MISS below by 1.096); the wave-67 V resolved upward - monotonic acceleration across all
nine bins (+0.040219, +0.044747, +0.050335, +0.054039, +0.055235, +0.057367, +0.062219,
+0.065391, +0.067009), mean +0.056468 from +0.032809, last-3 +0.071279 from +0.034903; above
every hold parent and the easing parent (last-3 parent -59.94, actual above by 0.647; mean
parent -60.01, actual above by 0.710; steady parent -59.99, actual above by 0.696;
re-acceleration parent -58.29, actual below by 1.006; easing parent -59.79, actual above by
0.494; turn down parent -61.89, actual above by 2.594); no extrema; no zero crossings; no new
record (window min -60.978825801 at 7701, 46.482 above -107.460823771; H sits 48.165 above it);
drop 88.488289 (303.12 percent), H/peak2 -2.0312; shells 7700/7750/7800: S1
-60.2586/-59.9683/-59.5688; S2 +10.2696/+9.9509/+9.7711; S3 -5.9062/-5.5658/-5.2557; S4
-0.1563/+0.0551/+0.2658; S5 -0.2444/-0.2449/-0.2315; S6 -0.3830/-0.3670/-0.3604; ge30
-3.0651/-2.9947/-2.8937; mid -1.2461/-1.1272/-1.0228; total -60.9901/-60.2618/-59.2960; changes
7700->7800: S1 +0.690, S2 -0.499, S3 +0.650, S4 +0.422, S5 +0.013, S6 +0.023, ge30 +0.171, mid
+0.223; net +1.6940. Aux 2340: Z3w 0.998331 HIT (flat), E 556.321 HIT (dE -4.421; gamma window
4.722e-7, halves 4.865e-7/4.583e-7), wall 0.6064 HIT, d0 0.088367 HIT; 4/4 aux HIT and the
gamma band 3.8-5.6e-7 HIT. fluid-s3ext62 (n64q_s3 chunks 2861-2900): H(870)=51.667946277;
fading band [+51.5,+52.65) HIT; all other bands MISS (< -1.0 plunge MISS above by 52.668;
[-1.0,+51.5) turn/stronger fade MISS above by 0.168; [+51.5,+52.65) fading HIT; [+52.65,+53.0)
decelerating hold MISS below by 0.982; [+53.0,+53.4] continues MISS below by 1.332;
[+53.4,+55.5] re-acceleration MISS below by 1.732; > +55.5 strong MISS below by 3.832); crest 2
EXCEEDED for the first time (H/crest2 +1.0140); the rebound faded hard (mean +0.114385 from
+0.237221; last-3 +0.026293 near-stall; bins +0.193268, +0.142593, +0.079629); below every
positive parent (last-3 parent 52.75, actual below by 1.082; mean parent 53.14, actual below by
1.474; steady parent 52.88, actual below by 1.215; re-acceleration parent 55.34, actual below
by 3.667; easing parent 52.70, actual below by 1.027; turn down parent 49.70, actual above by
1.973); drop -0.711212 (-1.30 percent of crest 2); shells 2860/2880/2900: S1
+11.8627/+11.9405/+11.7630; S2 +52.8994/+53.4596/+53.8240; S3 -5.6292/-5.5661/-5.6392; S4
-8.3220/-8.2356/-8.1620; S5 +1.6097/+1.6244/+1.5827; S6 +1.1841/+1.1710/+1.1080; ge30
-5.7798/-5.6018/-5.4105; mid +2.4704/+2.5388/+2.6019; total +50.2953/+51.3309/+51.6679; changes
2860->2900: S1 -0.100, S2 +0.925, S3 -0.010, S4 +0.160, S5 -0.027, S6 -0.076, ge30 +0.369, mid
+0.131; net +1.3726 (first negative S1 change this phase, S3 rolling over). Aux 870: Z3w
0.996764 HIT, E 1110.418 HIT (dE -8.931; gamma window 5.964e-7), wall 0.6347 HIT, d0ex 0.013767
HIT; 4/4 aux and the gamma band 5.7-7.3e-7 HIT. Backbone vs seed 1 at 864/870: dZ3
-0.00019/-0.00021, dE -3.99/-3.94 percent, dwall 0.0533/0.0536, dd0 -0.036800/-0.037100. Route
2 unchanged (ADR-433 certificate stands). Wave 69 pre-registered in ADR-438. Data:
results/z3_hopf_ext2340.csv, results/z3_seed3_hopf_rebound63.csv.
- **Routes wave 69 (ADR-439, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 5.2/5.9/5.4/5.9/7.3 min, 29.7 min total,
100/100 chunks, zero failures, no slow-chunk notes; seed-3 one 40-chunk pass 10.2 min, zero
failures, no slow-chunk notes, strictly after). fluid-t2370 (n64q_clean chunks 7801-7900,
CHUNKS 7900): H(2370)=-56.872522437; re-acceleration band [-57.1,-56.5) HIT; all other bands
MISS (< -61.5 plunge MISS above by 4.627; [-61.5,-59.8) turn down/descent MISS above by 2.927;
[-59.8,-58.4) decelerating MISS above by 1.527; [-58.4,-57.7) easing MISS above by 0.827;
[-57.7,-57.35) hold MISS above by 0.477; [-57.35,-57.1] continues MISS above by 0.227;
[-57.1,-56.5) re-acceleration HIT; > -56.5 strong MISS below by 0.373); the re-acceleration
extended (mean +0.080783 from +0.056468; last-3 +0.045239; bins +0.077348, +0.086697,
+0.095423, +0.093014, +0.093522, +0.092378, +0.088109, +0.077636, +0.056023 - arch, peak
+0.095423 then six decelerating bins); above every hold parent and the easing parent (last-3
parent -57.16, actual above by 0.285; mean parent -57.60, actual above by 0.729; steady parent
-57.29, actual above by 0.413; re-acceleration parent -56.60, actual below by 0.276; easing
parent -58.10, actual above by 1.224; turn down parent -60.20, actual above by 3.324); no
extrema; no zero crossings; no new record (window min -59.273896131 at 7801, 48.187 above
-107.460823771; H sits 50.588 above it); drop 86.064786 (294.82 percent), H/peak2 -1.9482;
shells 7800/7850/7900: S1 -59.5688/-58.8439/-58.0286; S2 +9.7711/+9.6577/+9.4212; S3
-5.2557/-5.0195/-4.8576; S4 +0.2658/+0.4679/+0.6589; S5 -0.2315/-0.2377/-0.2913; S6
-0.3604/-0.3610/-0.3689; ge30 -2.8937/-2.7057/-2.5499; mid -1.0228/-0.9217/-0.8564; total
-59.2960/-57.9638/-56.8725; changes 7800->7900: S1 +1.540, S2 -0.350, S3 +0.398, S4 +0.393, S5
-0.060, S6 -0.009, ge30 +0.344, mid +0.166; net +2.4235. Aux 2370: Z3w 0.998342 HIT (flat), E
551.728 HIT (dE -4.592; gamma window 4.995e-7, halves 4.931e-7/5.044e-7), wall 0.6067 HIT, d0
0.088767 HIT; 4/4 aux HIT and the gamma band 3.9-5.7e-7 HIT. fluid-s3ext63 (n64q_s3 chunks
2901-2940): H(882)=52.082925232; fade-at-last-3-rate band [+51.4,+52.2) HIT; all other bands
MISS (< -1.0 plunge MISS above by 53.083; [-1.0,+51.4) turn/stronger fade MISS above by 0.683;
[+51.4,+52.2) fade at last-3 rate HIT; [+52.2,+52.8) hold at steady rate MISS below by 0.117;
[+52.8,+53.2] continue at mean rate MISS below by 0.717; [+53.2,+54.6) easing recovery MISS
below by 1.117; [+54.6,+56.9] re-acceleration MISS below by 2.517; > +56.9 strong MISS below by
4.817); near-stall on the mean (mean +0.034582 from +0.114385; last-3 +0.057375
re-accelerating; bins +0.014397, +0.029733, +0.041852); one local minimum at t=870.9 (chunk
2903, H=51.665852, vertex t~870.83); crest-2 margin -1.1262 (H/crest2 1.0221); parents
comparison (last-3 parent 54.12, actual below by 2.040; mean parent 54.51, actual below by
2.432; steady parent 54.26, actual below by 2.173; re-acceleration parent 56.71, actual below
by 4.625; easing parent 54.07, actual below by 1.985; turn down parent 51.07, actual above by
1.015); shells 2900/2920/2940: S1 +11.7630/+11.5889/+11.5547; S2 +53.8240/+54.0846/+54.2197; S3
-5.6392/-5.7945/-5.8465; S4 -8.1620/-8.1192/-8.0624; S5 +1.5827/+1.5264/+1.4731; S6
+1.1080/+1.0675/+1.0590; ge30 -5.4105/-5.1968/-4.9480; mid +2.6019/+2.6348/+2.6334; total
+51.6679/+51.7916/+52.0829; changes 2900->2940: S1 -0.208, S2 +0.396, S3 -0.207, S4 +0.100, S5
-0.110, S6 -0.049, ge30 +0.462, mid +0.032; net +0.4150 (ge30 now largest driver, S1 negative
but easing, S3 drains). Aux 882: Z3w 0.996785 HIT, E 1101.253 HIT (dE -9.164; gamma window
6.365e-7), wall 0.6352 HIT, d0ex 0.013567 HIT; 4/4 aux and the gamma band 5.8-7.4e-7 HIT.
Backbone vs seed 1 at 876/882: dZ3 -0.00021/-0.00021, dE -3.90/-3.88 percent, dwall
0.0538/0.0538, dd0 -0.037400/-0.037600. Route 2 unchanged (ADR-433 certificate stands). Wave 70
pre-registered in ADR-439. Data: results/z3_hopf_ext2370.csv,
results/z3_seed3_hopf_rebound64.csv.
- **Routes wave 70 (ADR-440, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 5.4/5.3/4.6/4.4/4.4 min, 24.1 min total,
100/100 chunks, zero failures, no slow-chunk notes; seed-3 one 40-chunk pass 8.9 min, zero
failures, no slow-chunk notes, strictly after). fluid-t2400 (n64q_clean chunks 7901-8000,
CHUNKS 8000): H(2400)=-55.776636783; easing band [-55.8,-55.55) HIT; all other bands MISS (<
-58.5 plunge MISS above by 2.723; [-58.5,-57.0) turn down/descent MISS above by 1.223;
[-57.0,-55.8) decelerating MISS above by 0.023; [-55.8,-55.55) easing HIT; [-55.55,-54.9] hold
MISS below by 0.227; [-54.9,-54.35] mean-rate continues MISS below by 0.877; [-54.35,-54.1)
re-acceleration MISS below by 1.427; > -54.1 strong MISS below by 1.677); the wave-69 arch fell
off (mean +0.036530 from +0.080783; last-3 +0.040683; bins +0.040706, +0.040027, +0.039683,
+0.036725, +0.031527, +0.031102, +0.031430, +0.033284, +0.040153 - U-shaped, floor near +0.031
then re-rising); below every positive parent (last-3 parent -55.52, actual below by 0.261; mean
parent -54.45, actual below by 1.328; steady parent -55.19, actual below by 0.585;
re-acceleration parent -54.17, actual below by 1.604; easing parent -55.67, actual below by
0.104; turn down parent -57.77, actual above by 1.996); no extrema; no zero crossings; no new
record (window min -56.85996995 at 7901, 50.601 above -107.460823771; H sits 51.684 above it);
drop 84.968901 (291.07 percent), H/peak2 -1.9107; shells 7900/7950/8000: S1
-58.0286/-57.2953/-56.5536; S2 +9.4212/+8.9243/+8.4187; S3 -4.8576/-4.7786/-4.7300; S4
+0.6589/+0.7963/+0.8998; S5 -0.2913/-0.3679/-0.3929; S6 -0.3689/-0.3704/-0.3622; ge30
-2.5499/-2.4332/-2.3408; mid -0.8564/-0.7786/-0.7158; total -56.8725/-56.3033/-55.7766; changes
7900->8000: S1 +1.475, S2 -1.003, S3 +0.128, S4 +0.241, S5 -0.102, S6 +0.007, ge30 +0.209, mid
+0.141; net +1.0959. Aux 2400: Z3w 0.998345 HIT (flat), E 547.300 HIT (dE -4.428; gamma window
4.912e-7, halves 4.741e-7/5.036e-7), wall 0.6073 HIT, d0 0.089267 HIT; 4/4 aux HIT and the
gamma band 4.0-5.8e-7 HIT. fluid-s3ext64 (n64q_s3 chunks 2941-2980): H(894)=53.855179867;
easing-recovery band [+53.2,+54.9) HIT; all other bands MISS (< -1.0 plunge MISS above by
54.855; [-1.0,+51.9) turn/stronger fade MISS above by 1.955; [+51.9,+52.55) hold/slow recovery
MISS above by 1.305; [+52.55,+52.7] steady rate MISS above by 1.155; [+52.7,+53.2) last-3 rate
MISS above by 0.655; [+53.2,+54.9) easing recovery HIT; [+54.9,+57.4] re-acceleration MISS
below by 1.045; > +57.4 strong MISS below by 3.545); the bin re-acceleration extended for a
second window (mean +0.147688 from +0.034582; last-3 +0.187559; bins +0.103707, +0.140863,
+0.168648); crest-2 margin -2.8984 (H/crest2 1.0569); parents comparison (last-3 parent 52.77,
actual above by 1.084; mean parent 52.50, actual above by 1.357; steady parent 52.59, actual
above by 1.270; re-acceleration parent 57.12, actual below by 3.268; easing parent 54.48,
actual below by 0.628; turn down parent 51.48, actual above by 2.372); shells 2940/2960/2980:
S1 +11.5547/+11.4717/+11.3441; S2 +54.2197/+54.5808/+55.1491; S3 -5.8465/-5.6960/-5.3812; S4
-8.0624/-7.9524/-7.8116; S5 +1.4731/+1.4489/+1.4473; S6 +1.0590/+1.0589/+1.0557; ge30
-4.9480/-4.7325/-4.5438; mid +2.6334/+2.6111/+2.5955; total +52.0829/+52.7906/+53.8552; changes
2940->2980: S1 -0.211, S2 +0.929, S3 +0.465, S4 +0.251, S5 -0.026, S6 -0.003, ge30 +0.404, mid
-0.038; net +1.7723. Aux 894: Z3w 0.996829 HIT, E 1090.998 HIT (dE -10.255; gamma window
7.534e-7 in 5.9-7.5e-7, second half 7.534e-7 just over the upper edge), wall 0.6354 borderline
MISS by 1e-4, d0ex 0.013267 borderline MISS by 3.3e-5; core aux HIT with two honest borderline
notes. Backbone vs seed 1 at 888/894: dZ3 -0.00021/-0.00017, dE -3.90/-3.98 percent, dwall
0.0536/0.0534, dd0 -0.038000/-0.038300. Route 2 unchanged (ADR-433 certificate stands). Wave 71
pre-registered in ADR-440. Data: results/z3_hopf_ext2400.csv,
results/z3_seed3_hopf_rebound65.csv.
- **Routes wave 71 (ADR-441, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 4.7/4.6/4.5/5.0/5.1 min, 23.9 min total,
100/100 chunks, zero failures, no slow-chunk notes; seed-3 one 40-chunk pass 9.3 min, zero
failures, no slow-chunk notes, strictly after). fluid-t2430 (n64q_clean chunks 8001-8100,
CHUNKS 8100): H(2430)=-54.744798494; hold/continues band [-54.75,-54.52] HIT; all other bands
MISS (< -57.3 plunge MISS above by 2.555; [-57.3,-56.0) turn down/descent MISS above by 1.255;
[-56.0,-54.75) decelerating MISS above by 0.005; [-54.75,-54.52] hold/continues HIT;
[-54.52,-53.05) re-acceleration MISS below by 0.225; > -53.05 strong MISS below by 1.695); the
wave-70 U-floor re-rise extended and the V deepened (mean +0.034395 from +0.036530; last-3
+0.050506; bins +0.037054, +0.033149, +0.030186, +0.028170, +0.026941, +0.028280, +0.032106,
+0.035079, +0.043398 - trough +0.0269 at bins 4-5, four re-rising bins to +0.043398); below
every positive parent (last-3 parent -54.56, actual below by 0.189; mean parent -54.68, actual
below by 0.064; steady parent -54.57, actual below by 0.173; re-acceleration parent -53.08,
actual below by 1.668; easing parent -54.58, actual below by 0.168; turn down parent -56.68,
actual above by 1.932); no extrema; no zero crossings; no new record (window min -55.764908975
at 8001, 51.696 above -107.460823771; H sits 52.716 above it); drop 83.937062 (287.53 percent),
H/peak2 -1.8753; shells 8000/8050/8100: S1 -56.5536/-55.7989/-54.9478; S2
+8.4187/+7.8548/+7.3044; S3 -4.7300/-4.6622/-4.5220; S4 +0.8998/+0.9718/+1.0942; S5
-0.3929/-0.4047/-0.4576; S6 -0.3622/-0.3611/-0.3742; ge30 -2.3408/-2.2508/-2.1957; mid
-0.7158/-0.6550/-0.6460; total -55.7766/-55.3063/-54.7448; changes 8000->8100: S1 +1.606, S2
-1.114, S3 +0.208, S4 +0.194, S5 -0.065, S6 -0.012, ge30 +0.145, mid +0.070; net +1.0318. Aux
2430: Z3w 0.998360 HIT (flat), E 542.594 HIT (dE -4.706; gamma window 5.272e-7, halves
5.446e-7/5.119e-7), wall 0.6078 HIT, d0 0.089967 HIT; 4/4 aux HIT and the gamma band 4.1-5.9e-7
HIT. fluid-s3ext65 (n64q_s3 chunks 2981-3020): H(906)=55.80878154; steady-rate band
[+55.7,+55.95] HIT; all other bands MISS (< -1.0 plunge MISS above by 56.809; [-1.0,+54.3)
turn/stronger fade MISS above by 1.509; [+54.3,+55.7) hold/mean MISS above by 0.109;
[+55.7,+55.95] steady rate HIT; [+55.95,+56.9) last-3/easing MISS below by 0.141; [+56.9,+59.0]
re-acceleration MISS below by 1.091; > +59.0 strong MISS below by 3.191); the mean rate
accelerated for a third consecutive window (mean +0.162800 from +0.147688; last-3 +0.119253;
bins +0.185127, +0.188103, +0.152602); crest-2 margin -4.8520 (H/crest2 1.0952); parents
comparison (last-3 parent 56.11, actual below by 0.297; mean parent 55.63, actual above by
0.181; steady parent 55.88, actual below by 0.070; re-acceleration parent 58.90, actual below
by 3.086; easing parent 56.26, actual below by 0.446; turn down parent 53.26, actual above by
2.554); shells 2980/3000/3020: S1 +11.3441/+11.1957/+10.9686; S2 +55.1491/+55.6390/+55.9119; S3
-5.3812/-4.9786/-4.5820; S4 -7.8116/-7.6465/-7.4730; S5 +1.4473/+1.4291/+1.4186; S6
+1.0557/+1.0611/+1.0502; ge30 -4.5438/-4.3207/-4.0672; mid +2.5955/+2.5984/+2.5817; total
+53.8552/+54.9775/+55.8088; changes 2980->3020: S1 -0.375, S2 +0.763, S3 +0.799, S4 +0.339, S5
-0.029, S6 -0.006, ge30 +0.477, mid -0.014; net +1.9536. Aux 906: Z3w 0.996858 HIT, E 1080.792
HIT (dE -10.206; gamma window 7.114e-7 in 6.0-7.6e-7), wall 0.6358 HIT (back inside), d0ex
0.013067 borderline MISS by 3.3e-5 (second consecutive wave, noted honestly); core aux HIT.
Backbone vs seed 1 at 900/906: dZ3 -0.00016/-0.00016, dE -4.04/-4.09 percent, dwall
0.0534/0.0535, dd0 -0.038600/-0.038900. uni-b-criterion registered (plan
paper/uni-b-criterion-plan.md). Wave 72 pre-registered in ADR-441. Data:
results/z3_hopf_ext2430.csv, results/z3_seed3_hopf_rebound66.csv.
- **Routes wave 72 (ADR-442, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 10.2/5.2/4.8/6.1/5.4 min, 31.7 min total,
100/100 chunks, zero failures, three slow chunks under host load in pass 1 recorded honestly;
seed-3 one 40-chunk pass 9.2 min, zero failures, no slow chunks, strictly after). fluid-t2460
(n64q_clean chunks 8101-8200, CHUNKS 8200): H(2460)=-52.763792363; re-acceleration band
[-53.05,-52.00) HIT; all other bands MISS (< -56.4 plunge MISS above by 3.636; [-56.4,-54.6)
turn down/descent MISS above by 1.836; [-54.6,-53.78) decelerating MISS above by 1.016;
[-53.78,-53.50) easing/mean MISS above by 0.736; [-53.50,-53.30] hold MISS above by 0.536;
[-53.30,-53.05) continues MISS above by 0.286; [-53.05,-52.00) re-acceleration HIT; > -52.00
strong MISS below by 0.764); the V resolved upward - mean +0.066034 from +0.034395 (nearly
doubled), last-3 +0.068948, bins +0.055502, +0.061836, +0.066374, +0.067991, +0.067642,
+0.067497, +0.067331, +0.068590, +0.070334; above every positive parent except re-acceleration
(last-3 parent -53.23, actual above by 0.466; mean parent -53.71, actual above by 0.949; steady
parent -53.44, actual above by 0.679; re-acceleration parent -52.04, actual below by 0.719;
easing parent -53.54, actual above by 0.781; turn down parent -55.64, actual above by 2.881);
no extrema; no zero crossings; no new record (window min -54.729102463 at 8101, 52.732 above
-107.460823771; H sits 54.697 above it); drop 81.956056 (280.75 percent), H/peak2 -1.8075;
shells 8100/8150/8200: S1 -54.9478/-54.0079/-53.1047; S2 +7.3044/+7.0056/+6.9340; S3
-4.5220/-4.2742/-4.0590; S4 +1.0942/+1.2331/+1.3292; S5 -0.4576/-0.5448/-0.6476; S6
-0.3742/-0.3807/-0.4002; ge30 -2.1957/-2.1523/-2.1234; mid -0.6460/-0.6700/-0.6921; total
-54.7448/-53.7913/-52.7638; changes 8100->8200: S1 +1.843, S2 -0.370, S3 +0.463, S4 +0.235, S5
-0.190, S6 -0.026, ge30 +0.072, mid -0.046; net +1.9810. Aux 2460: Z3w 0.998365 HIT (flat), E
538.022 HIT (dE -4.572; gamma window 5.226e-7, halves 5.154e-7/5.288e-7), wall 0.6083 HIT, d0
0.090767 HIT; 4/4 aux HIT and the gamma band 4.2-6.0e-7 HIT. fluid-s3ext66 (n64q_s3 chunks
3021-3060): H(918)=57.992976022; mean-rate band [+57.7,+58.0] HIT by 0.007; all other bands
MISS (< -1.0 plunge MISS above by 58.993; [-1.0,+55.9) turn/stronger fade MISS above by 2.093;
[+55.9,+57.4) last-3 rate MISS above by 0.593; [+57.4,+57.7] steady rate MISS above by 0.293;
[+57.7,+58.0] mean rate HIT; [+58.0,+58.9) easing recovery MISS below by 0.007; [+58.9,+61.0]
re-acceleration MISS below by 0.907; > +61.0 strong MISS below by 3.007); a fourth accelerating
mean window (mean +0.182016 from +0.162800; last-3 +0.220994; bins +0.144939, +0.170625,
+0.200395); crest-2 margin -7.0362 (H/crest2 1.1381); parents comparison (last-3 parent 57.24,
actual above by 0.753; mean parent 57.76, actual above by 0.231; steady parent 57.64, actual
above by 0.353; re-acceleration parent 60.85, actual below by 2.856; easing parent 58.21,
actual below by 0.216; turn down parent 55.21, actual above by 2.784); shells 3020/3040/3060:
S1 +10.9686/+10.7794/+10.8627; S2 +55.9119/+56.1488/+56.4742; S3 -4.5820/-4.1210/-3.6563; S4
-7.4730/-7.2897/-7.1013; S5 +1.4186/+1.4415/+1.4870; S6 +1.0502/+1.0115/+0.9522; ge30
-4.0672/-3.8104/-3.5625; mid +2.5817/+2.5778/+2.5370; total +55.8088/+56.7380/+57.9930; changes
3020->3060: S1 -0.106, S2 +0.562, S3 +0.926, S4 +0.372, S5 +0.068, S6 -0.098, ge30 +0.505, mid
-0.045; net +2.1842. Aux 918: Z3w 0.996895 HIT, E 1071.094 HIT (dE -9.698; gamma window
6.902e-7 in 6.1-7.7e-7), wall 0.6363 HIT, d0ex 0.012967 HIT in the re-centered band; ALL aux
HIT. Backbone vs seed 1 at 912/918: dZ3 -0.00014/-0.00013, dE -4.12/-4.12 percent, dwall
0.0536/0.0535, dd0 -0.039200/-0.039400. uni-b-criterion M1 landed (z3_b_cone: rank-7 kernel,
Hessian affinity, margins reproduced). Wave 73 pre-registered in ADR-442. Data:
results/z3_hopf_ext2460.csv, results/z3_seed3_hopf_rebound67.csv, results/z3_b_cone.csv.
- **Routes wave 73 (ADR-443, 2027-01-02).** Two pre-registered chain tasks, run strictly
sequentially and alone (seed-1 five 20-chunk passes 5.0/4.9/5.4/5.2/5.0 min, 25.5 min total,
100/100 chunks, zero failures, no slow-chunk notes; seed-3 one 40-chunk pass 10.3 min, zero
failures, no slow-chunk notes, strictly after). fluid-t2490 (n64q_clean chunks 8201-8300,
CHUNKS 8300): H(2490)=-50.25971863; re-acceleration band [-50.62,-49.5) HIT; all other bands
MISS (< -54.5 plunge MISS above by 4.240; [-54.5,-52.5) turn down/descent MISS above by 2.240;
[-52.5,-51.7) decelerating MISS above by 1.440; [-51.7,-51.0) easing MISS above by 0.740;
[-51.0,-50.72) mean-rate MISS above by 0.460; [-50.72,-50.62) last-3/steady MISS above by
0.360; [-50.62,-49.5) re-acceleration HIT; > -49.5 strong MISS below by 0.760); the
re-acceleration continued - mean +0.083469 from +0.066034 (last-3 +0.097589; bins +0.070028,
+0.074431, +0.078677, +0.079994, +0.080271, +0.082972, +0.088256, +0.091605, +0.093497 -
accelerating all nine); above every positive parent except re-acceleration (last-3 parent
-50.70, actual above by 0.436; mean parent -50.78, actual above by 0.523; steady parent -50.65,
actual above by 0.394; re-acceleration parent -50.06, actual below by 0.196; easing parent
-51.56, actual above by 1.304; turn down parent -53.66, actual above by 3.404); no extrema; no
zero crossings; no new record (window min -52.743158138 at 8201, 54.718 above -107.460823771; H
sits 57.201 above it); drop 79.451983 (272.17 percent), H/peak2 -1.7217; shells 8200/8250/8300:
S1 -53.1047/-52.2913/-51.4659; S2 +6.9340/+7.0070/+7.1581; S3 -4.0590/-3.9392/-3.7488; S4
+1.3292/+1.4628/+1.5978; S5 -0.6476/-0.7162/-0.7329; S6 -0.4002/-0.4174/-0.4376; ge30
-2.1234/-2.0754/-2.0512; mid -0.6921/-0.6474/-0.5791; total -52.7638/-51.6172/-50.2597; changes
8200->8300: S1 +1.639, S2 +0.224, S3 +0.310, S4 +0.269, S5 -0.085, S6 -0.037, ge30 +0.072, mid
+0.113; net +2.5041. Aux 2490: Z3w 0.998383 borderline MISS 2.6e-6 over, E 532.718 borderline
MISS 0.282 under (dE -5.304; gamma window 6.264e-7, halves 5.714e-7/6.622e-7), wall 0.6087 HIT,
d0 0.091767 HIT; core aux HIT with two honest borderline notes. fluid-s3ext67 (n64q_s3 chunks
3061-3100): H(930)=61.443304836; re-acceleration band [+61.2,+63.5] HIT (0.243 over the edge);
all other bands MISS (< -1.0 plunge MISS above by 62.443; [-1.0,+58.8) turn/stronger fade MISS
above by 2.643; [+58.8,+60.30) mean rate MISS above by 1.143; [+60.30,+60.55) easing/steady
MISS above by 0.893; [+60.55,+61.2) last-3 rate MISS above by 0.243; [+61.2,+63.5]
re-acceleration HIT; > +63.5 strong MISS below by 2.057); a FIFTH accelerating mean window
(mean +0.287527 from +0.182016; last-3 +0.317156; bins +0.244727, +0.282008, +0.314897);
crest-2 margin -10.4866 (H/crest2 1.2058); parents comparison (last-3 parent 60.64, actual
above by 0.798; mean parent 60.18, actual above by 1.266; steady parent 60.40, actual above by
1.046; re-acceleration parent 63.03, actual below by 1.590; easing parent 60.39, actual above
by 1.050; turn down parent 57.39, actual above by 4.050); shells 3060/3080/3100: S1
+10.8627/+11.2336/+11.8677; S2 +56.4742/+56.9668/+57.5962; S3 -3.6563/-3.2014/-2.8494; S4
-7.1013/-6.9472/-6.7566; S5 +1.4870/+1.5083/+1.5282; S6 +0.9522/+0.8715/+0.7885; ge30
-3.5625/-3.3245/-3.0683; mid +2.5370/+2.4452/+2.3369; total +57.9930/+59.5522/+61.4433; changes
3060->3100: S1 +1.005, S2 +1.122, S3 +0.807, S4 +0.345, S5 +0.041, S6 -0.164, ge30 +0.494, mid
-0.200; net +3.4503 - ALL THREE major shells positive and accelerating. Aux 930: Z3w 0.996930
borderline HIT (5e-8 inside), E 1061.117 HIT (dE -9.977; gamma window 7.510e-7 in 6.2-7.8e-7),
wall 0.6368 HIT, d0ex 0.012867 HIT; 4/4 aux HIT and the gamma band HIT. Backbone vs seed 1 at
924/930: dZ3 -0.00013/-0.00012, dE -4.12/-4.15 percent, dwall 0.0536/0.0536, dd0
-0.039600/-0.039800. uni-b-criterion M2 complete (results/z3_b_criterion_m2.csv): no criterion
selects the recorded b - C2/C4/C5 LP optima (sphere relaxed to L1, SDP dropped) at distances
1.007/1.005/1.390 and PD-degenerate or H-indefinite (lambda_min7 0/-0.000000/-2.189), C1
projected-gradient optimum at 1.269 with lambda_min7 0.032162 (10.6x recorded) and margin
0.036; the criteria are mutually anti-correlated inside the cone; predictions (a) confirmed
(finite distance), (b) resolved NO (C2 not at b_recorded - the lift protocol did not solve the
margin-SDP), (c) not yet forced (C1 keeps u_j locally; M3 flow tests settle global status).
Wave 74 pre-registered in ADR-443. Data: results/z3_hopf_ext2490.csv,
results/z3_seed3_hopf_rebound68.csv, results/z3_b_criterion_m2.csv.
- **Routes wave 74 (ADR-444, 2027-01-02).** Two pre-registered chain tasks (seed-1 five
20-chunk passes 10.4/16.0/5.1/10.4/5.7 min, 47.6 min total, 100/100 chunks, zero failures, 15
slow chunks under host load - 8308@40.9s, 8311@46.9s, 8322@40.9s, 8325@48.1s, 8332@52.6s,
8333@66.5s, 8334@64s, 8335@51.2s, 8337@56.2s, 8338@180.8s, 8339@75.3s, 8377@79.3s, 8378@55.1s,
8379@57.9s, 8380@111.6s; seed-3 40/40 chunks over two launches, the first killed by a harness
timeout after chunk 3120, resumed 3121-3140 in 4.9 min, zero failures, no slow chunks).
fluid-t2520 (n64q_clean chunks 8301-8400, CHUNKS 8400): H(2520)=-47.416876277; last-3/steady
band [-47.50,-47.26) HIT; all other bands MISS (< -51.6 plunge MISS above by 4.183;
[-51.6,-49.7) turn down/descent MISS above by 2.283; [-49.7,-49.0) decelerating MISS above by
1.583; [-49.0,-48.1) easing MISS above by 0.683; [-48.1,-47.63) mean-rate MISS above by 0.213;
[-47.63,-47.50) continues MISS above by 0.083; [-47.50,-47.26) last-3/steady HIT; > -47.26
strong MISS below by 0.157); the rebound continued but EASED in the second half - mean
+0.094761 from +0.083469 (early bins faster), last-3 +0.078301, bins +0.101820, +0.105035,
+0.107572, +0.105881, +0.100683, +0.093458, +0.088943, +0.083948, +0.079868 (peaked +0.1076
then eased six straight); corrected parents from H(2490)=-50.25971863: last-3 parent -47.33,
actual below by 0.085; mean parent -47.76, actual above by 0.339; steady parent -47.45, actual
above by 0.038; re-acceleration parent -47.56, actual above by 0.143; easing parent -49.06,
actual above by 1.643; turn down parent -51.16, actual above by 3.743 (the ADR-443 printed
parents were one window stale from H(2460)=-52.7638 - audit recorded); no extrema; no zero
crossings; no new record (window min -50.22961029 at 8301, 57.231 above -107.460823771; H sits
60.044 above it); drop 76.609140 (262.43 percent), H/peak2 -1.6243; shells 8300/8350/8400: S1
-51.4659/-50.5226/-49.4688; S2 +7.1581/+7.4079/+7.5997; S3 -3.7488/-3.3814/-3.1361; S4
+1.5978/+1.6546/+1.5809; S5 -0.7329/-0.7362/-0.7931; S6 -0.4376/-0.4797/-0.5122; ge30
-2.0512/-2.0685/-2.1368; mid -0.5791/-0.5702/-0.5505; total -50.2597/-48.6960/-47.4169; changes
8300->8400: S1 +1.997, S2 +0.442, S3 +0.613, S4 -0.017, S5 -0.060, S6 -0.075, ge30 -0.086, mid
+0.029; net +2.8428. Aux 2520: Z3w 0.998395 HIT, E 526.568 HIT inside by 0.568 (dE -6.150;
gamma window 7.361e-7, halves 7.210e-7/7.405e-7 - gamma band 4.6-6.4e-7 MISS above by 0.96e-7),
wall 0.6093 HIT, d0 0.092967 MISS above by 0.000167 (slope ~4.1e-05/unit); Z3w/E/wall HIT,
gamma/d0 honest misses (quench cooling faster than the wave-73 re-center); wave-75 bands
re-center. fluid-s3ext68 (n64q_s3 chunks 3101-3140): H(942)=64.70026678; registered strong band
> +63.6 HIT by 1.100 - with the audit note that the registered seed-3 band table was also one
window stale (from H(918)=+57.9930); against the corrected parents from H(930)=61.443304836:
last-3 parent 65.25, actual below by 0.549; mean parent 64.89, actual below by 0.193; steady
parent 65.22, actual below by 0.522; re-acceleration parent 66.48, actual below by 1.783;
easing parent 63.84, actual above by 0.857; turn down parent 60.84, actual above by 3.857 - H
sits 0.193 below the mean parent: the rate EASED for the first time after five accelerating
windows (mean +0.271413 from +0.287527; last-3 +0.213625 from +0.317156; bins +0.313420,
+0.297389, +0.252561 decelerating all three); crest-2 margin -13.7435 (drop +1.269710, -26.97
percent above the crest); shells 3100/3120/3140: S1 +11.8677/+12.5069/+12.9127; S2
+57.5962/+58.2192/+58.7118; S3 -2.8494/-2.6462/-2.5903; S4 -6.7566/-6.5148/-6.2080; S5
+1.5282/+1.5380/+1.5294; S6 +0.7885/+0.7343/+0.6977; ge30 -3.0683/-2.7896/-2.4938; mid
+2.3369/+2.2379/+2.1407; total +61.4433/+63.2857/+64.7003; changes 3100->3140: S1 +1.045, S2
+1.116, S3 +0.259, S4 +0.549, S5 +0.001, S6 -0.091, ge30 +0.574, mid -0.196; net +3.2570. Aux
942: Z3w 0.996952 HIT, E 1051.026 HIT (dE -10.091; gamma window 7.534e-7 in 6.6-8.2e-7), wall
0.6373 HIT, d0ex 0.012767 HIT; 4/4 aux HIT and the gamma band HIT. Backbone vs seed 1 at
936/942: dZ3 -0.00012/-0.00012, dE -4.16/-4.16 percent, dwall 0.0536/0.0538, dd0
-0.040000/-0.040300. uni-b-criterion M3 flow tests complete (examples/z3_b_criterion_flows.rs,
results/z3_b_criterion_flows.csv): the ADR-411/412 protocol (3 seeds x 200 xorshift starts,
ITERS=3000, lr=0.05, FD tangential gradient, endpoints clustered at 5e-4) on the four M2
candidates; recorded control n_deeper 0/0/0 with min_v = V(u_j) = -0.401352713 and
ring-reaching endpoints (gd_lt_1e4 = 1) - u_j GLOBAL AND ISOLATED; c1_max_lambda_min FAILS
global (n_deeper 49/41/43 of 200; deeper minimum -0.308862, 0.009761 below V(u_j) = -0.299101;
u_j stays local at lambda_min7 0.032162); c2_max_margin and c4_min_support keep n_deeper = 0
with min_v = max_v = V(u_j) to 9 decimals on all 600 flows but no endpoint near the u_j ring
(gd_lt_1e4 = 0; lambda_min7 = 0 exactly flat direction) - u_j NON-ISOLATED. Verdict: the
recorded b is the only M2 candidate keeping u_j both global and isolated; prediction (c)
RESOLVED. Wave 75 pre-registered in ADR-444. Data: results/z3_hopf_ext2520.csv,
results/z3_seed3_hopf_rebound69.csv, results/z3_b_criterion_flows.csv.
