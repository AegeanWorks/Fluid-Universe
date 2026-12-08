//! Is the Z3 resolution law dynamical, or partly an estimator artifact?
//!
//! `simulation::z3_order` is a weighted mean of the cubic invariant
//! (a+ib)^3/|a+ib|^3 over SITES. It measures phase coherence at the lattice
//! scale, so for a fixed physical configuration sampled on a finer grid the
//! same order can be reported smaller purely because more incoherent
//! short-wavelength structure is resolved. The recorded law
//! Z3 ~ N^-2.87 (N = 64/96/128/144, t = 1.5) is therefore ambiguous: the
//! dynamics may order less at higher N, or the estimator may resolve more
//! noise at higher N.
//!
//! This program separates the two by measuring the order parameter after
//! coarse-graining the (a, b) components on a FIXED PHYSICAL scale
//! ell = b * L / N. Blocks of b = 2 at N = 64 and b = 3 at N = 96 both cover
//! ell = 0.3125; b = 4 and b = 6 both cover ell = 0.6250. If the smoothed
//! order is stable between the two grids while the native value is not, the
//! native law is at least partly an estimator bias.
//!
//! Usage: z3_scale_split <N> <steps>   (steps = 0 measures the analytic seed)
//! Both grids run the production relaxation: mu = 20, K = kappa = 1,
//! dt = 5e-4, fixed vacuum faces, unit normalization each step.

use fluid_universe::simulation::{analytic_field, force_field, normalize_field, z3_order, Field3};
use std::time::Instant;

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;

fn relax(field: &mut Field3, steps: usize) {
    let n = field.n;
    for _ in 0..steps {
        let force = force_field(field, MU, 1.0, 1.0);
        for site in 0..field.data.len() {
            let i = site / (n * n);
            let j = (site / n) % n;
            let k = site % n;
            if i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1 {
                continue;
            }
            let nv = field.data[site];
            let radial = force[site][0] * nv[0] + force[site][1] * nv[1] + force[site][2] * nv[2];
            for c in 0..3 {
                field.data[site][c] -= DT * (force[site][c] - radial * nv[c]);
            }
        }
        normalize_field(field);
    }
}

/// The same weighted cubic invariant as `z3_order`, applied to block means of
/// the (a, b) components on a grid of block size `b` (N must be divisible by b).
fn block_z3(field: &Field3, b: usize) -> f64 {
    let n = field.n;
    let m = n / b;
    let mut re = 0.0;
    let mut im = 0.0;
    let mut wt = 0.0;
    for bi in 0..m {
        for bj in 0..m {
            for bk in 0..m {
                let mut sa = 0.0;
                let mut sb = 0.0;
                for di in 0..b {
                    for dj in 0..b {
                        for dk in 0..b {
                            let site = (((bi * b + di) * n + (bj * b + dj)) * n) + (bk * b + dk);
                            sa += field.data[site][0];
                            sb += field.data[site][1];
                        }
                    }
                }
                let inv = 1.0 / (b * b * b) as f64;
                let a = sa * inv;
                let bb = sb * inv;
                let rho2 = a * a + bb * bb;
                if rho2 < 1e-12 {
                    continue;
                }
                let s = rho2 + 1e-12;
                let den = s * s.sqrt();
                re += rho2 * (a * a * a - 3.0 * a * bb * bb) / den;
                im += rho2 * (3.0 * a * a * bb - bb * bb * bb) / den;
                wt += rho2;
            }
        }
    }
    if wt <= 0.0 { 0.0 } else { (re * re + im * im).sqrt() / wt }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() == 3, "usage: z3_scale_split <N> <steps>");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let started = Instant::now();
    let mut field = analytic_field(n, LENGTH, false);
    normalize_field(&mut field);
    let analytic_native = z3_order(&field);
    let analytic_b2 = block_z3(&field, 2);
    let analytic_b3 = if n % 3 == 0 { block_z3(&field, 3) } else { f64::NAN };
    relax(&mut field, steps);
    let native = z3_order(&field);
    let b2 = block_z3(&field, 2);
    let b3 = if n % 3 == 0 { block_z3(&field, 3) } else { f64::NAN };
    let b4 = if n % 4 == 0 { block_z3(&field, 4) } else { f64::NAN };
    let b6 = if n % 6 == 0 { block_z3(&field, 6) } else { f64::NAN };
    println!(
        "N={n} steps={steps} t={:.2} analytic_native={analytic_native:.9} analytic_b2={analytic_b2:.9} analytic_b3={analytic_b3:.9}",
        steps as f64 * DT
    );
    println!(
        "N={n} native={native:.9} block2(ell={:.4})={b2:.9} block3(ell={:.4})={b3:.9} block4(ell={:.4})={b4:.9} block6(ell={:.4})={b6:.9} elapsed_s={:.1}",
        2.0 * LENGTH / n as f64,
        3.0 * LENGTH / n as f64,
        4.0 * LENGTH / n as f64,
        6.0 * LENGTH / n as f64,
        started.elapsed().as_secs_f64()
    );
}