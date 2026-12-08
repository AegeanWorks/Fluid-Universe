//! Calibrate the d=3 joint-uniqueness count against the measurement precision.
//!
//! `examples/d3_joint_null.rs` counts the canonical bilinear functions
//! (p n + q) / (r n + s), |coeff| <= 20, that reproduce all three measured
//! Koide ratios inside a fixed window, and calibrates that count against
//! "independently shifted triples". The shifts there are up to 5% of each
//! target, while the lepton window is 1e-5 relative, so the null perturbs the
//! targets thousands of lepton sigma away from the measurement and rejects a
//! hypothesis that the data already exclude. A null built at the measurement
//! precision answers the question the count is supposed to answer: how often
//! does a triple the data are consistent with admit such a function?
//!
//! This example keeps the recorded statistic exactly and adds:
//!   1. the observed count for the pole and MS-bar scenarios,
//!   2. a shift-amplitude sweep (the recorded 5% null down to 0),
//!   3. a measurement-calibrated null, drawing Q_i from N(meas_i, sigma_i),
//!   4. a window sweep showing the count is a hard threshold near 2/3,
//!   5. the six-observable chi-square of the rule against the data.
//!
//! No claim is promoted by this program; it fixes the look-elsewhere
//! calibration of an existing one.

/// Relative windows exactly as recorded in d3_joint_null.rs.
const EPS: [f64; 3] = [1.0e-5, 3.0e-3, 3.0e-3];

/// Measured Koide ratios: pole-mass lepton, MS-bar down at M_Z, MS-bar up at M_Z
/// (the same inputs as d3_joint_null.rs and results/quarks.json).
const Q_POLE: f64 = 0.6666644634145;
const Q_MZ: f64 = 0.6678239941864693;
const Q_DOWN: f64 = 0.7480650548031402;
const Q_UP: f64 = 0.8875692313187327;

/// sigma_Q = sigma_rho2 / 3, from the PDG-style input mass uncertainties
/// propagated in examples/d3_mass_prediction.rs (sigma_rho2 = 2.05e-5,
/// 6.19e-3, 2.20e-3 for lepton, down, up). The lepton value follows the tau
/// mass (6.8e-5 relative); the quark values follow the scheme spreads used
/// there (4.7/2.4/0.6% for down, 30/0.6/0.12% for up).
const SIGMA_Q: [f64; 3] = [6.83e-6, 2.06e-3, 7.33e-4];

/// Six standardised deviations of the d=3 rule from the data, ordered
/// (rho^2, delta) for lepton, down, up. Printed by
/// `cargo run --example d3_mass_prediction` at this tree.
const Z_SIX: [f64; 6] = [-0.306, 0.286, -0.938, 0.010, -1.796, 1.395];

fn gcd4(mut a: i64, mut b: i64, mut c: i64, mut d: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    c = c.abs();
    d = d.abs();
    fn g(x: i64, y: i64) -> i64 {
        if y == 0 { x } else { g(y, x % y) }
    }
    g(g(a, b), g(c, d))
}

fn evaluate(p: i64, q: i64, r: i64, s: i64) -> Option<[f64; 3]> {
    let mut out = [0.0; 3];
    for n in 1..=3i64 {
        let den = r * n + s;
        if den == 0 {
            return None;
        }
        out[(n - 1) as usize] = (p * n + q) as f64 / den as f64;
    }
    Some(out)
}

fn matches(vals: [f64; 3], target: [f64; 3], eps: [f64; 3]) -> bool {
    (0..3).all(|i| vals[i].is_finite() && (vals[i] / target[i] - 1.0).abs() <= eps[i])
}

/// Number of canonical bilinear functions matching all three targets, plus the
/// family size actually scanned.
fn count(target: [f64; 3], eps: [f64; 3]) -> (usize, usize) {
    let mut hits = 0usize;
    let mut family = 0usize;
    for p in -20..=20i64 {
        for q in -20..=20i64 {
            for r in -20..=20i64 {
                if r <= 0 {
                    continue;
                }
                for s in -20..=20i64 {
                    if gcd4(p, q, r, s) != 1 {
                        continue;
                    }
                    family += 1;
                    if let Some(vals) = evaluate(p, q, r, s) {
                        if matches(vals, target, eps) {
                            hits += 1;
                        }
                    }
                }
            }
        }
    }
    (hits, family)
}

/// Deterministic xorshift64 stream with Box-Muller normals, so the calibration
/// is reproducible without a dependency.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(1.0e-300);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

fn main() {
    let pole = [Q_POLE, Q_DOWN, Q_UP];
    let mz = [Q_MZ, Q_DOWN, Q_UP];
    let (hits_pole, family) = count(pole, EPS);
    println!("family_size={family}");
    // family_size counts distinct functions: r > 0 with gcd(a,b,c,d) = 1, since
    // (p,q,r,s) and (-p,-q,-r,-s) are the same rational function. The recorded
    // "about 2.8 million" is the raw coefficient-tuple count over both signs.
    println!("observed_joint_hits_pole={hits_pole}");
    // The recorded MS-bar scenarios use their own wider lepton windows.
    for (label, eps_lep) in [("MZ_2e-3", 2.0e-3_f64), ("MZ_5e-3", 5.0e-3)] {
        let (hits, _) = count(mz, [eps_lep, EPS[1], EPS[2]]);
        println!("observed_joint_hits_{label}={hits}");
    }
    println!("rule_values={:.9}/{:.9}/{:.9}", 10.0 / 15.0, 9.0 / 12.0, 8.0 / 9.0);

    // 2. Shift-amplitude sweep with the recorded windows. The recorded null is
    // the 5% row; the rows below it run the same null closer to the data.
    println!("# shift sweep: fraction of 200 shifted triples with >=1 hit");
    let mut rng = Rng(20261208);
    for amp in [0.0_f64, 1.0e-4, 1.0e-3, 3.0e-3, 1.0e-2, 5.0e-2] {
        let trials = 200usize;
        let mut accepted = 0usize;
        for _ in 0..trials {
            let mut draw = [0.0; 3];
            for i in 0..3 {
                draw[i] = pole[i] * (1.0 + 2.0 * amp * (rng.uniform() - 0.5));
            }
            if count(draw, EPS).0 > 0 {
                accepted += 1;
            }
        }
        println!("shift_rel={amp:.1e} accepted={accepted}/{trials} fraction={:.3}",
            accepted as f64 / trials as f64);
    }

    // 3. Measurement-calibrated null: each target drawn from its own
    // measurement distribution, same fixed windows.
    println!("# measurement null: Q_i ~ N(meas_i, sigma_i), same windows");
    for sigma_scale in [1.0_f64, 2.0] {
        let trials = 200usize;
        let mut accepted = 0usize;
        let mut rng = Rng(987654321 + (sigma_scale as u64));
        for _ in 0..trials {
            let mut draw = [0.0; 3];
            for i in 0..3 {
                draw[i] = pole[i] + sigma_scale * SIGMA_Q[i] * rng.normal();
            }
            if count(draw, EPS).0 > 0 {
                accepted += 1;
            }
        }
        println!("sigma_scale={sigma_scale:.0} accepted={accepted}/{trials} fraction={:.3}",
            accepted as f64 / trials as f64);
    }

    // The recorded null is excluded by the data at this many sigma.
    for i in 0..3 {
        let shift = 0.05 * pole[i];
        println!("data_sigma_for_5pct_shift sector={i} sigmas={:.1}", shift / SIGMA_Q[i]);
    }

    // 4. Window sweep on the lepton coordinate: the count is a threshold on
    // proximity to the low-denominator rational 2/3, not a smooth statistic.
    println!("# lepton-window sweep (quark windows fixed)");
    for eps_lep in [2.5e-6_f64, 5.0e-6, 1.0e-5, 2.0e-5, 1.0e-4, 5.0e-4] {
        let (hits, _) = count(pole, [eps_lep, EPS[1], EPS[2]]);
        println!("eps_lepton={eps_lep:.1e} joint_hits={hits}");
    }
    // Perturbing the lepton target just past the window kills the count even
    // though the perturbation is still inside the measurement uncertainty.
    println!("# lepton-target perturbation at fixed eps=1e-5");
    for delta in [0.0_f64, 5.0e-6, 1.1e-5, 2.0e-4] {
        let mut t = pole;
        t[0] += delta;
        let (hits, _) = count(t, EPS);
        println!("delta_Q_lepton={delta:.1e} joint_hits={hits} in_sigma={:.2}", delta / SIGMA_Q[0]);
    }

    // 5. Six-observable chi-square of the rule: (rho^2, delta) per sector.
    let chi2: f64 = Z_SIX.iter().map(|z| z * z).sum();
    println!("chi2_six={chi2:.3} dof=6");
    // Survival function of chi-square with 6 dof (closed form for even dof).
    let p6 = (-0.5 * chi2).exp() * (1.0 + 0.5 * chi2 + chi2 * chi2 / 8.0);
    println!("chi2_six_p={p6:.3}");
}