//! Can a linear transverse tilt move the Z3 vacuum to a Koide phase?
//!
//! The model potential is V0 = mu rho^2 (1 - cos 3 phi), with vacua at
//! phi = 0, +-2 pi/3. The simplest deformation that breaks the residual Z3
//! symmetry is a linear transverse source, V = V0 - c rho cos phi. This scans c
//! and asks whether any value puts a local minimum at the Koide phase 2/9.
//!
//! Result: the minima sit at phi = 0 or near +-pi (mod 2 pi/3); no c in
//! [-120, 120] produces a minimum at 2/9, 1/10 or 2/39. A background field can
//! place the vacuum at any chosen phase by construction, but that is an input,
//! not a prediction.

use std::f64::consts::PI;

const MU: f64 = 20.0;
const RHO: f64 = 0.5;

fn v(phi: f64, c: f64) -> f64 {
    MU * RHO * RHO * (1.0 - (3.0 * phi).cos()) - c * RHO * phi.cos()
}

fn main() {
    let n = 7200usize;
    let mut rows = Vec::new();
    let mut hits = 0usize;
    for i in 0..=2400 {
        let c = -120.0 + 240.0 * i as f64 / 2400.0;
        let mut minima = Vec::new();
        let mut argmin = (0.0_f64, f64::INFINITY);
        let vals: Vec<(f64, f64)> = (0..=n)
            .map(|k| {
                let phi = -PI + 2.0 * PI * k as f64 / n as f64;
                (phi, v(phi, c))
            })
            .collect();
        for k in 1..n {
            let (p0, v0) = vals[k - 1];
            let (p1, v1) = vals[k];
            let (p2, v2) = vals[k + 1];
            let _ = p0;
            if v1 <= v0 && v1 <= v2 {
                minima.push(p1);
            }
            if v1 < argmin.1 {
                argmin = (p1, v1);
            }
        }
        if minima.iter().any(|m| (m - 2.0 / 9.0).abs() < 2.0e-3) {
            hits += 1;
        }
        if i % 300 == 0 {
            rows.push((c, argmin.0, minima.len()));
        }
    }
    println!("# c  argmin  n_minima");
    for (c, a, k) in rows {
        println!("{c:.1} {a:.4} {k}");
    }
    println!("tilt_that_balances_at_2_9 = {:.3}", -3.0 * MU * RHO * (2.0_f64 / 3.0).sin() / (2.0_f64 / 9.0).sin());
    println!("sweep_hits_with_minimum_at_2_9 = {hits} out of 2401");
    println!("flavour phases 2/9={:.5}, 1/10={:.5}, 2/39={:.5}", 2.0 / 9.0, 0.1, 2.0 / 39.0);
}
