//! D1: the conserved-phase-charge test of the Z3 negative.
//!
//! Specification: `paper/z3_conserved_charge_spec.md`. A scalar phase `theta`
//! with conserved total is coupled to the vector field's azimuth `phi` by
//!   F_lock = -(lambda/2) [1 - cos(3(phi - theta))],
//! the vector field relaxes as before plus the lock torque, and `theta` follows
//! Model-B dynamics `d_t theta = D lap(dF/dtheta)`, which conserves `int theta`.
//!
//! Usage: z3_conserved_charge <N> <lambda> <steps> [D]

use fluid_universe::simulation::{
    analytic_field, force_field, hopf_charge_grid, hopf_charge_spectral, normalize_field,
    z3_order, Field3,
};
use std::time::Instant;

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5e-4;

/// Periodic seven-point Laplacian. Periodic wrapping matters: with the faces
/// skipped, the sum of the stencil over the interior leaks through the
/// boundary and the conserved mean drifted 29% in the first version (0.0248 ->
/// 0.0176), which fails the specification's own conservation control.
fn laplacian(f: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * n * n];
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let c = (x * n + y) * n + z;
                let xp = ((x + 1) % n * n + y) * n + z;
                let xm = ((x + n - 1) % n * n + y) * n + z;
                let yp = (x * n + (y + 1) % n) * n + z;
                let ym = (x * n + (y + n - 1) % n) * n + z;
                let zp = (x * n + y) * n + (z + 1) % n;
                let zm = (x * n + y) * n + (z + n - 1) % n;
                out[c] = f[xp] + f[xm] + f[yp] + f[ym] + f[zp] + f[zm] - 6.0 * f[c];
            }
        }
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(64);
    let lambda: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(0.0);
    let steps: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(3000);
    let d_theta: f64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(1.0);

    let mut field = analytic_field(n, LENGTH, false);
    normalize_field(&mut field);
    // theta starts at the field's own azimuth, so the lock begins satisfied and
    // the only question is whether the conserved field holds it.
    let mut theta = vec![0.0f64; n * n * n];
    for site in 0..field.data.len() {
        theta[site] = field.data[site][1].atan2(field.data[site][0]);
    }
    let theta0: f64 = theta.iter().sum::<f64>() / theta.len() as f64;
    let z0 = z3_order(&field);
    let started = Instant::now();

    for _ in 0..steps {
        let force = force_field(&field, MU, 1.0, 1.0);
        let mut lock = vec![0.0f64; n * n * n];
        for site in 0..field.data.len() {
            let nv = field.data[site];
            let phi = nv[1].atan2(nv[0]);
            let s3 = (3.0 * (phi - theta[site])).sin();
            // dF/dtheta and the tangential torque have opposite signs.
            lock[site] = -(3.0 * lambda / 2.0) * s3;
        }
        let lap = laplacian(&lock, n);
        for site in 0..field.data.len() {
            let x = site / (n * n);
            let y = (site / n) % n;
            let z = site % n;
            let nv = field.data[site];
            // Lock torque: rotate n toward theta about z.
            let tau = lock[site];
            let spin = [tau * (-nv[1]), tau * nv[0], 0.0];
            let interior = x > 0 && y > 0 && z > 0 && x < n - 1 && y < n - 1 && z < n - 1;
            if interior {
                let radial = force[site][0] * nv[0] + force[site][1] * nv[1] + force[site][2] * nv[2];
                for c in 0..3 {
                    let f = force[site][c] - radial * nv[c] + spin[c];
                    field.data[site][c] -= DT * f;
                }
            }
            // theta updates everywhere: the field has fixed faces, but the
            // conserved phase must not have frozen boundary sites or its mean
            // drifts (measured: 13% with the faces held).
            theta[site] += DT * d_theta * lap[site];
        }
        normalize_field(&mut field);
    }

    let theta1: f64 = theta.iter().sum::<f64>() / theta.len() as f64;
    // The spectral estimator needs a power-of-two grid; N = 96 does not, so
    // fall back to the grid estimator there (which is also why the B10 series
    // was run at N = 128).
    let hopf = if n.is_power_of_two() {
        hopf_charge_spectral(&field)
    } else {
        hopf_charge_grid(&field)
    };
    println!(
        "experiment=D1 version=1 N={n} lambda={lambda} steps={steps} z3_t0={z0:.6} z3={:.9} hopf={hopf:.9} theta_mean={theta0:.9}->{theta1:.9} elapsed_s={:.1}",
        z3_order(&field),
        started.elapsed().as_secs_f64()
    );
}