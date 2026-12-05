//! Independent re-run of the claim-15 N=64 production scan.
//!
//! Mirrors the Python driver (sims/production.py): analytic H=1 field,
//! mu=20, dt=5e-4 raw gradient steps with boundary faces masked and
//! tangential (through-normalize) force, metrics every 600 steps,
//! 3600 steps total, final Hessian charge also on a spectrally 2x
//! upsampled field. Acceptance criteria follow the Python verdict:
//! the scan reproduced here is expected to FAIL verification exactly
//! as recorded (H estimator not converged, not converged, field
//! under-resolved) while Z3 crosses 0.5. Candidate evidence only;
//! claim 15 remains UNVERIFIED. Run twice for two-process agreement.
//! The N=96 convergence point and the t=6 extension are not re-run
//! here: at roughly 3.4x the sites of N=64 a single process would
//! approach the 900 s G-003 cap, so recorded values stand for those.

use fluid_universe::fft::{fft3d, signed_k};
use fluid_universe::simulation::{
    analytic_field, energy_terms, force_field, hopf_charge_spectral, normalize_field,
    z3_order, Field3,
};
use std::time::Instant;

const N: usize = 64;
const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;
const STEPS: usize = 3600;
const CHUNK: usize = 600;

fn tangential_force(field: &Field3) -> Vec<[f64; 3]> {
    let force = force_field(field, MU, 1.0, 1.0);
    force
        .iter()
        .zip(field.data.iter())
        .map(|(fv, nv)| {
            let radial = fv[0] * nv[0] + fv[1] * nv[1] + fv[2] * nv[2];
            [fv[0] - radial * nv[0], fv[1] - radial * nv[1], fv[2] - radial * nv[2]]
        })
        .collect()
}

fn force_rms_tangential(field: &Field3) -> f64 {
    let force = tangential_force(field);
    (force
        .iter()
        .map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
        .sum::<f64>()
        / (force.len() as f64 * 3.0))
        .sqrt()
}

fn max_bond(field: &Field3) -> f64 {
    let n = field.n;
    let idx = |x: usize, y: usize, z: usize| (x * n + y) * n + z;
    let mut worst = 0.0_f64;
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let here = field.data[idx(x, y, z)];
                for (nx, ny, nz) in [
                    ((x + 1) % n, y, z),
                    (x, (y + 1) % n, z),
                    (x, y, (z + 1) % n),
                ] {
                    let other = field.data[idx(nx, ny, nz)];
                    for c in 0..3 {
                        worst = worst.max((here[c] - other[c]).abs());
                    }
                }
            }
        }
    }
    worst
}

fn spectral_upsample2(field: &Field3) -> Field3 {
    let n = field.n;
    let m = 2 * n;
    let dx = field.dx / 2.0;
    let mut data = vec![[0.0; 3]; m * m * m];
    for comp in 0..3 {
        let mut re: Vec<f64> = field.data.iter().map(|v| v[comp]).collect();
        let mut im = vec![0.0; re.len()];
        fft3d(&mut re, &mut im, n, false);
        let mut gre = vec![0.0; m * m * m];
        let mut gim = vec![0.0; m * m * m];
        for i in 0..n {
            let gi = ((signed_k(i, n) % m as isize) + m as isize) as usize % m;
            for j in 0..n {
                let gj = ((signed_k(j, n) % m as isize) + m as isize) as usize % m;
                for k in 0..n {
                    let gk = ((signed_k(k, n) % m as isize) + m as isize) as usize % m;
                    let from = (i * n + j) * n + k;
                    let to = (gi * m + gj) * m + gk;
                    gre[to] = re[from];
                    gim[to] = im[from];
                }
            }
        }
        fft3d(&mut gre, &mut gim, m, true);
        for (site, slot) in data.iter_mut().enumerate() {
            slot[comp] = gre[site] * 8.0;
        }
    }
    let mut out = Field3 { n: m, dx, data };
    normalize_field(&mut out);
    out
}

fn main() {
    let started = Instant::now();
    let mut field = analytic_field(N, LENGTH, false);
    normalize_field(&mut field);
    let mut min_pre_norm = f64::INFINITY;
    let mut rows: Vec<(usize, f64, f64, f64, f64, f64)> = Vec::new();
    let mut step = 0usize;
    while step < STEPS {
        let force = tangential_force(&field);
        for site in 0..field.data.len() {
            let i = site / (N * N);
            let j = (site / N) % N;
            let k = site % N;
            if i == 0 || j == 0 || k == 0 || i == N - 1 || j == N - 1 || k == N - 1 {
                continue;
            }
            for c in 0..3 {
                field.data[site][c] -= DT * force[site][c];
            }
        }
        // min pre-normalization norm over interior updated sites
        for site in 0..field.data.len() {
            let i = site / (N * N);
            let j = (site / N) % N;
            let k = site % N;
            if i == 0 || j == 0 || k == 0 || i == N - 1 || j == N - 1 || k == N - 1 {
                continue;
            }
            let v = field.data[site];
            let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if norm < min_pre_norm { min_pre_norm = norm; }
        }
        normalize_field(&mut field);
        step += 1;
        if step % CHUNK == 0 {
            let terms = energy_terms(&field, MU, 1.0, 1.0);
            let h = hopf_charge_spectral(&field);
            let z3 = z3_order(&field);
            let rms = force_rms_tangential(&field);
            let bond = max_bond(&field);
            println!("step={step} E={:.9} H={h:.9} Z3={z3:.9} force_rms={rms:.9} max_bond={bond:.9}", terms.total);
            rows.push((step, h, z3, rms, bond, terms.total));
        }
    }
    let upsampled = spectral_upsample2(&field);
    let h_up = hopf_charge_spectral(&upsampled);
    let terms = energy_terms(&field, MU, 1.0, 1.0);
    let rms = force_rms_tangential(&field);
    let bond = max_bond(&field);
    let z3 = z3_order(&field);
    let h_native = rows.last().unwrap().1;
    println!("final E={:.9} E2={:.9} E4={:.9} V={:.9} H={h_native:.9} H_upsampled={h_up:.9} Z3={z3:.9} force_rms={rms:.9} max_bond={bond:.9} min_pre_norm={min_pre_norm:.12} elapsed_s={:.1}", terms.total, terms.e2, terms.e4, terms.potential, started.elapsed().as_secs_f64());
    // Recorded-verdict-pattern gates (see module docs).
    assert!((rows[0].1 - 0.9998405846563078).abs() < 0.005, "step600 H {} drifted", rows[0].1);
    assert!((rows[0].2 - 0.11699055739249345).abs() < 0.02, "step600 Z3 {} drifted", rows[0].2);
    assert!(h_native < 0.85, "final native H {h_native} not below 0.85");
    assert!(h_up > h_native + 0.1, "upsampled gap missing: {h_up} vs {h_native}");
    assert!((h_up - 0.989238051783456).abs() < 0.02, "H_upsampled {h_up} vs recorded 0.989238");
    assert!(z3 > 0.5 && (z3 - 0.6074303431126289).abs() < 0.05, "final Z3 {z3} vs recorded 0.607430");
    assert!(rms > 0.01 && rms < 0.1, "final force_rms {rms} outside recorded band");
    assert!(bond > 1.0, "final max_bond {bond} not under-resolved");
    assert!(min_pre_norm > 0.1, "min_pre_norm {min_pre_norm} <= 0.1");
    assert!(rows.last().unwrap().5 < rows.first().unwrap().5, "energy did not decrease");
    let h_ok = (h_native - 1.0).abs() <= 5.0e-3 && (h_native - h_up).abs() <= 5.0e-3;
    let z3_ok = z3 >= 0.5;
    let converged = rms <= 1.0e-2;
    let resolved = bond <= 0.5;
    assert!(!h_ok && z3_ok && !converged && !resolved, "verdict pattern mismatch");
    println!("claim_15_rerun: gates PASS (recorded UNVERIFIED pattern reproduced; candidate only)");
}
