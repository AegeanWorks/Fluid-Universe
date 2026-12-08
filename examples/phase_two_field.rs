//! Two-field variant: the U(1)-breaking phase set by a secondary field.
//!
//! Model: V = (1 - cos 3phi) + lambda (sigma^2 - rho^2(n)) cos(phi - psi)
//!            + (kappa/4)(sigma^2 - v^2)^2,  rho^2(n) = 5/(6-n) = 1, 5/4, 5/3.
//! All parameters are shared across n; n enters only through rho^2(n).
//!
//! Minimising the quartic in u = sigma^2 gives u* = v^2 - (2 lambda/kappa) cos
//! and the effective one-field potential
//!   V_eff = (1 - cos 3phi) + lambda (v^2 - rho^2) cos(theta)
//!           - (lambda^2/kappa) cos^2(theta),   theta = phi - psi,
//! i.e. harmonics 1, 2 and 3 with coefficients tied to lambda, kappa, v.
//! The scan uses this exact reduction; the best point is then confirmed by a
//! full 2D grid minimisation over (phi, sigma).

use std::f64::consts::TAU;

const TARGET: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
const RHO2: [f64; 3] = [1.0, 5.0 / 4.0, 5.0 / 3.0];

fn v_eff(phi: f64, n: usize, lam: f64, kappa: f64, v: f64, psi: f64) -> f64 {
    // Minimise the quartic in u = sigma^2 exactly, clamping u >= 0.
    let th = phi - psi;
    let u = (v * v - (2.0 * lam / kappa) * th.cos()).max(0.0);
    (1.0 - (3.0 * phi).cos()) + lam * (u - RHO2[n]) * th.cos()
        + 0.25 * kappa * (u - v * v) * (u - v * v)
}

fn wrap_z3(phi: f64) -> f64 {
    // The Z3 copies are the same vacuum, so the physical phase is phi mod 2 pi/3
    // mapped to [-pi/3, pi/3).
    let period = TAU / 3.0;
    let mut x = phi.rem_euclid(period);
    if x > period / 2.0 { x -= period; }
    x
}

fn global_min_phi(n: usize, lam: f64, kappa: f64, v: f64, psi: f64, m: usize) -> f64 {
    let mut best = (f64::INFINITY, 0.0_f64);
    for k in 0..=m {
        let phi = TAU * k as f64 / m as f64;
        let val = v_eff(phi, n, lam, kappa, v, psi);
        if val < best.0 { best = (val, phi); }
    }
    best.1
}

fn minima_eff(n: usize, lam: f64, kappa: f64, v: f64, psi: f64, m: usize) -> Vec<f64> {
    let vals: Vec<f64> = (0..=m).map(|k| TAU * k as f64 / m as f64).collect();
    let f: Vec<f64> = vals.iter().map(|p| v_eff(*p, n, lam, kappa, v, psi)).collect();
    let mut out = Vec::new();
    for k in 1..m {
        if f[k] <= f[k - 1] && f[k] <= f[k + 1] { out.push(vals[k]); }
    }
    out
}

fn nearest(xs: &[f64], target: f64) -> f64 {
    let mut best = f64::INFINITY;
    for x in xs {
        for k in -1..=1 {
            let d = (x + k as f64 * TAU - target).abs();
            if d < best { best = d; }
        }
    }
    best
}

fn main() {
    // Broad scan over the three shared parameters, kappa = 1.
    let kappa = 1.0_f64;
    let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut lam = -10.0_f64;
    while lam <= 10.0 {
        let mut v = 0.0_f64;
        while v <= 3.0 {
            let mut psi = 0.0_f64;
            while psi < TAU {
                let mut worst = 0.0_f64;
                for n in 0..3 {
                    let phi_star = global_min_phi(n, lam, kappa, v, psi, 360);
                    worst = worst.max((wrap_z3(phi_star).abs() - TARGET[n]).abs());
                }
                if worst < best.0 { best = (worst, lam, v, psi); }
                psi += 0.1;
            }
            v += 0.1;
        }
        lam += 0.25;
    }
    println!("# effective-potential scan: best max deviation {:.4} at lambda={:.2} v={:.2} psi={:.3}", best.0, best.1, best.2, best.3);
    for n in 0..3 {
        let phi_star = global_min_phi(n, best.1, kappa, best.2, best.3, 1440);
        println!("  n={} rho2={:.4} global_phi={:.5} z3_phase={:+.5} target={:.6} dev={:.4}", n + 1, RHO2[n], phi_star, wrap_z3(phi_star), TARGET[n], (wrap_z3(phi_star).abs() - TARGET[n]).abs());
    }
    // Refined scan around the optimum.
    let mut fine = (f64::INFINITY, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut lam2 = best.1 - 1.0;
    while lam2 <= best.1 + 1.0 {
        let mut v2 = (best.2 - 0.2).max(0.0);
        while v2 <= best.2 + 0.2 {
            let mut psi2 = best.3 - 0.3;
            while psi2 <= best.3 + 0.3 {
                let mut worst = 0.0_f64;
                for n in 0..3 {
                    let phi_star = global_min_phi(n, lam2, kappa, v2, psi2, 720);
                    worst = worst.max((wrap_z3(phi_star).abs() - TARGET[n]).abs());
                }
                if worst < fine.0 { fine = (worst, lam2, v2, psi2); }
                psi2 += 0.02;
            }
            v2 += 0.01;
        }
        lam2 += 0.02;
    }
    println!("# refined scan: best max deviation {:.5} at lambda={:.3} v={:.3} psi={:.3}", fine.0, fine.1, fine.2, fine.3);
    for n in 0..3 {
        let phi_star = global_min_phi(n, fine.1, kappa, fine.2, fine.3, 1440);
        println!("  n={} z3_phase={:+.6} target={:.6} dev={:.5}", n + 1, wrap_z3(phi_star), TARGET[n], (wrap_z3(phi_star).abs() - TARGET[n]).abs());
    }
    // 2D confirmation with the full potential at the best parameters.
    let (lam_b, v_b, psi_b) = (best.1, best.2, best.3);
    println!("# 2D grid confirmation (phi 1440, sigma 600)");
    for n in 0..3 {
        let (mp, ms) = (1440usize, 600usize);
        let smax = 3.0_f64;
        let mut best2 = (f64::INFINITY, 0.0_f64, 0.0_f64);
        for i in 0..=mp {
            let phi = TAU * i as f64 / mp as f64;
            for j in 0..=ms {
                let sigma = -smax + 2.0 * smax * j as f64 / ms as f64;
                let u = sigma * sigma - RHO2[n];
                let val = (1.0 - (3.0 * phi).cos()) + lam_b * u * (phi - psi_b).cos()
                    + 0.25 * kappa * (sigma * sigma - v_b * v_b) * (sigma * sigma - v_b * v_b);
                if val < best2.0 { best2 = (val, phi, sigma); }
            }
        }
        println!("  n={} 2D minimum at phi={:.5} sigma={:.4} z3_phase={:+.5} target={:.6} dev={:.4}", n + 1, best2.1, best2.2, wrap_z3(best2.1), TARGET[n], (wrap_z3(best2.1).abs() - TARGET[n]).abs());
    }
}
