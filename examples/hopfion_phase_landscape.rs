//! The Z3 phase landscape: are the flavour phases vacua?
//!
//! The potential is V = mu rho^2 (1 - cos 3 phi), which is minimised at
//! phi = 0, 2 pi/3, 4 pi/3. A previous test rotated the analytic seed and found
//! no change, but that seed has a = b = 0 (rho^2 = 0), so the rotation acted on
//! zero. This example measures the landscape for a non-zero transverse
//! component and reports the cost of the Koide phases 2/9, 1/10 and 2/39.

use fluid_universe::simulation::{energy_terms, normalize_field, Field3};

const N: usize = 32;
const LENGTH: f64 = 10.0;

fn uniform(rho: f64, phi: f64) -> Field3 {
    let dx = LENGTH / N as f64;
    let z = (1.0 - rho * rho).max(0.0).sqrt();
    let v = [rho * phi.cos(), rho * phi.sin(), z];
    Field3 { n: N, dx, data: vec![v; N * N * N] }
}

fn main() {
    let mu = 20.0_f64;
    let rho = 0.5_f64;
    let phi0 = (2.0 * std::f64::consts::PI) / 3.0;
    println!("# phi  V  V/minima_gap");
    let mut min_v = f64::INFINITY;
    let mut rows: Vec<(f64, f64)> = Vec::new();
    for i in 0..=120 {
        let phi = phi0 * i as f64 / 120.0;
        let mut f = uniform(rho, phi);
        normalize_field(&mut f);
        let e = energy_terms(&f, mu, 0.0, 0.0);
        rows.push((phi, e.potential));
        min_v = min_v.min(e.potential);
    }
    for (phi, v) in &rows {
        if (*phi - 0.0).abs() < 1e-12
            || (*phi - 2.0 / 9.0).abs() < phi0 / 240.0
            || (*phi - 0.1).abs() < phi0 / 240.0
            || (*phi - 2.0 / 39.0).abs() < phi0 / 240.0
            || (*phi - phi0 / 6.0).abs() < phi0 / 240.0
            || (*phi - phi0).abs() < 1e-12
        {
            println!("{phi:.6} {v:.6e} {:+.6e}", v - min_v);
        }
    }
    // Local minima over the scan.
    let mut minima = Vec::new();
    for w in rows.windows(3) {
        if w[1].1 <= w[0].1 && w[1].1 <= w[2].1 {
            minima.push(w[1].0);
        }
    }
    println!("minima at phi = {minima:?}");
    println!("flavour phases: 2/9={:.6}, 1/10={:.6}, 2/39={:.6}", 2.0 / 9.0, 0.1, 2.0 / 39.0);
    println!("cost at 2/9 relative to the vacuum: {:.6e}", {
        let mut f = uniform(rho, 2.0 / 9.0);
        normalize_field(&mut f);
        energy_terms(&f, mu, 0.0, 0.0).potential - min_v
    });
}
