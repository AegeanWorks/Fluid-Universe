//! Can a minimal family-symmetry-breaking sector generate the six couplings?
//!
//! The exact Z3 family-operator fit needs
//!   b = (-0.408176, -0.666138), c = (0.815769, -0.138611), d = (-0.307391, -0.496381).
//! This example asks whether a potential with fewer than six parameters has its
//! minimum there. The natural minimal sector is three complex fields with a
//! Z3-invariant potential
//!   V = sum_i (-mu_i^2 |chi_i|^2 + lambda |chi_i|^4) + kappa Re(chi_1 chi_2 chi_3),
//! whose VEV phases satisfy theta_1 + theta_2 + theta_3 = 0 or pi (mod 2 pi).
//! The example minimises V numerically for several parameter sets, records the
//! VEV phases and compares them with the required ones.

use std::f64::consts::TAU;

const REQUIRED: [(f64, f64); 3] = [
    (-0.408176, -0.666138),
    (0.815769, -0.138611),
    (-0.307391, -0.496381),
];

fn potential(x: &[f64], mu: &[f64; 3], lambda: f64, kappa: f64) -> f64 {
    let mut v = 0.0;
    for i in 0..3 {
        let r2 = x[2 * i] * x[2 * i] + x[2 * i + 1] * x[2 * i + 1];
        v += -mu[i] * mu[i] * r2 + lambda * r2 * r2;
    }
    let (a, b, c) = (
        (x[0], x[1]),
        (x[2], x[3]),
        (x[4], x[5]),
    );
    // Re(chi_1 chi_2 chi_3)
    let re = a.0 * (b.0 * c.0 - b.1 * c.1) - a.1 * (b.0 * c.1 + b.1 * c.0);
    v + kappa * re
}

fn minimise(mu: &[f64; 3], lambda: f64, kappa: f64, starts: usize) -> ([f64; 6], f64) {
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut best = ([0.0_f64; 6], f64::INFINITY);
    for _ in 0..starts {
        let mut x = [0.0_f64; 6];
        for j in 0..6 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            x[j] = -2.0 + 4.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let mut val = potential(&x, mu, lambda, kappa);
        let mut step = 0.02;
        for _ in 0..60_000 {
            let mut g = [0.0_f64; 6];
            for j in 0..6 {
                let h = 1e-6;
                let mut xp = x;
                let mut xm = x;
                xp[j] += h;
                xm[j] -= h;
                g[j] = (potential(&xp, mu, lambda, kappa) - potential(&xm, mu, lambda, kappa)) / (2.0 * h);
            }
            let gn: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if gn < 1e-13 { break; }
            for j in 0..6 { x[j] -= step * g[j] / (1.0 + gn); }
            let nv = potential(&x, mu, lambda, kappa);
            if nv > val { step *= 0.7; } else { val = nv; step *= 1.02; }
            if step < 1e-12 { break; }
        }
        if val < best.1 { best = (x, val); }
    }
    best
}

fn main() {
    // Structure of the required couplings.
    let mut sum = 0.0;
    for (re, im) in REQUIRED {
        let r = (re * re + im * im).sqrt();
        let th = im.atan2(re);
        println!("# required |chi|={r:.6} arg={th:.6}");
        sum += th;
    }
    let sum_mod = sum.rem_euclid(TAU);
    println!("# required phase sum = {sum:.6} (mod 2pi {sum_mod:.6})");
    // The minimal potential's prediction for several parameter sets.
    let sets: [(&[f64; 3], f64, f64); 4] = [
        (&[1.0, 1.0, 1.0], 0.5, -0.2),
        (&[1.0, 1.2, 0.8], 0.5, -0.5),
        (&[0.8, 1.3, 0.6], 1.0, 0.3),
        (&[1.4, 0.7, 1.1], 0.8, -0.8),
    ];
    for (mu, lambda, kappa) in sets {
        let (x, v) = minimise(mu, lambda, kappa, 6);
        let mut phases = [0.0_f64; 3];
        let mut mods = [0.0_f64; 3];
        for i in 0..3 {
            let (re, im) = (x[2 * i], x[2 * i + 1]);
            mods[i] = (re * re + im * im).sqrt();
            phases[i] = im.atan2(re);
        }
        let sum = phases.iter().sum::<f64>().rem_euclid(TAU);
        println!(
            "# mu={:?} lambda={:.1} kappa={:+.1}: VEV moduli={:?} phase_sum_mod2pi={:.5} V={:.5}",
            mu, lambda, kappa, mods, sum, v
        );
    }
    println!("# the minimal potential forces the phase sum to 0 or pi; the required sum is {:.5}", sum_mod);
}
