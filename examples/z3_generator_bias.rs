//! Is the quench generator phase-biased?
//!
//! The late drift of the weighted vacuum fractions (vacuum 0 up, vacuum 2
//! down; ADR-340/341) is seed-independent in direction. This tool tests the
//! cheapest alternative explanation: a bias in the initial condition.
//!
//! It rebuilds the driver's splitmix64 + Box-Muller unit-vector field for many
//! seeds at N=64 (periodic, matching the recorded quench) and measures the
//! weighted vacuum fractions, the weighted order, the texture phase and the
//! label wall with **no evolution**. The per-seed scatter and the 48-seed mean
//! then separate a generator bias (a consistent offset) from sampling noise.
//!
//! Usage: z3_generator_bias <seed_count> [N]
//! Prints one CSV row per seed plus a summary block.

use fluid_universe::simulation::Field3;
use std::f64::consts::PI;

const LENGTH: f64 = 10.0;

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E3779B97F4A7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

/// The driver's generator, verbatim: isotropic Gaussian direction per site,
/// normalised to a unit vector; periodic (no shell).
fn random_field(seed: u64, n: usize) -> Field3 {
    let mut state = seed;
    let mut gauss = || {
        let z = splitmix64(&mut state);
        let u1 = (z as f64 + 0.5) / (u64::MAX as f64 + 1.0);
        let z = splitmix64(&mut state);
        let u2 = (z as f64 + 0.5) / (u64::MAX as f64 + 1.0);
        let r = (-2.0 * u1.ln()).sqrt();
        let t = 2.0 * PI * u2;
        (r * t.cos(), r * t.sin())
    };
    let mut data = vec![[0.0; 3]; n * n * n];
    for v in data.iter_mut() {
        let (x0, x1) = gauss();
        let (x2, _) = gauss();
        let norm = (x0 * x0 + x1 * x1 + x2 * x2).sqrt();
        *v = [x0 / norm, x1 / norm, x2 / norm];
    }
    Field3 { n, dx: LENGTH / n as f64, data }
}

fn vacuum_label(phi: f64) -> usize {
    let step = 2.0 * PI / 3.0;
    let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

fn metrics(field: &Field3) -> (f64, f64, [f64; 3]) {
    let n = field.n;
    let (mut re, mut im, mut wsum) = (0.0, 0.0, 0.0);
    let mut wvac = [0.0f64; 3];
    for v in field.data.iter() {
        let rho2 = v[0] * v[0] + v[1] * v[1];
        let phi = v[1].atan2(v[0]);
        let (s3, c3) = (3.0 * phi).sin_cos();
        re += rho2 * c3;
        im += rho2 * s3;
        wsum += rho2;
        wvac[vacuum_label(phi)] += rho2;
    }
    let z3w = (re * re + im * im).sqrt() / wsum;
    let theta = im.atan2(re) / 3.0;
    for j in 0..3 {
        wvac[j] /= wsum;
    }
    let _ = n;
    (z3w, theta, wvac)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let seeds: u64 = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(48);
    let n: usize = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(64);
    println!("# Generator-bias test: the driver's splitmix64 Gaussian unit field, NO evolution.");
    println!("# N={n}, seeds 1..{seeds}, periodic. Vacua are rho2-weighted.");
    println!("# columns: seed,Z3w,theta,wvac0,wvac1,wvac2,d0,d1,d2");
    let mut sum = [0.0f64; 3];
    let mut sum2 = [0.0f64; 3];
    for seed in 1..=seeds {
        let field = random_field(seed, n);
        let (z3w, theta, wvac) = metrics(&field);
        let d = [
            wvac[0] - 1.0 / 3.0,
            wvac[1] - 1.0 / 3.0,
            wvac[2] - 1.0 / 3.0,
        ];
        for j in 0..3 {
            sum[j] += d[j];
            sum2[j] += d[j] * d[j];
        }
        println!(
            "{seed},{z3w:.6},{theta:+.6},{:.6},{:.6},{:.6},{:+.6},{:+.6},{:+.6}",
            wvac[0], wvac[1], wvac[2], d[0], d[1], d[2]
        );
    }
    let count = seeds as f64;
    println!("# summary: mean delta, stderr, per-seed std");
    for j in 0..3 {
        let mean = sum[j] / count;
        let var = (sum2[j] / count) - mean * mean;
        let std = var.max(0.0).sqrt();
        let sem = std / count.sqrt();
        println!(
            "# vac{j}: mean {mean:+.6}  sem {sem:.6}  std {std:.6}  {sigma:.1} sigma from zero",
            sigma = if sem > 0.0 { mean.abs() / sem } else { 0.0 }
        );
    }
}
