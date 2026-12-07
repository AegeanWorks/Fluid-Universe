//! Independent re-run of the claim-14c damped scale iteration.
//!
//! Mirrors the Python driver (sims/scale_iteration.py): analytic H=1
//! field at N=64, L=10; per iteration 600 raw-dt gradient steps
//! (dt=5e-4, boundary faces masked, field renormalized each step),
//! then a trilinear vacuum rescale by sqrt(lambda*) with
//! lambda* = sqrt(E4/E2). Six iterations. This is a candidate search,
//! not a stability proof; run twice and compare outputs for the
//! two-process agreement check. Kept out of the audit manifest
//! because a full re-run takes minutes and checks() must stay fast.

use fluid_universe::simulation::{
    analytic_field, energy_terms, force_field, hopf_charge_spectral, normalize_field,
    z3_order, Field3,
};
use std::time::Instant;

const N: usize = 64;
const LENGTH: f64 = 10.0;
const ITERATIONS: usize = 6;
const STEPS: usize = 600;
const DT: f64 = 5.0e-4;

fn rescale_field(field: &Field3, scale: f64) -> Field3 {
    let n = field.n;
    let dx = field.dx;
    let half = LENGTH * 0.5;
    let vacuum = [0.0, 0.0, 1.0];
    let idx = |x: usize, y: usize, z: usize| (x * n + y) * n + z;
    let sample = |sx: f64, sy: f64, sz: f64, comp: usize| -> f64 {
        let mut total = 0.0;
        let base = [sx.floor() as i64, sy.floor() as i64, sz.floor() as i64];
        let frac = [sx - base[0] as f64, sy - base[1] as f64, sz - base[2] as f64];
        for corner in 0..8 {
            let mut weight = 1.0;
            let mut pos = [0i64; 3];
            for axis in 0..3 {
                if (corner >> axis) & 1 == 1 {
                    weight *= frac[axis];
                    pos[axis] = base[axis] + 1;
                } else {
                    weight *= 1.0 - frac[axis];
                    pos[axis] = base[axis];
                }
            }
            let inside = pos.iter().all(|&p| p >= 0 && (p as usize) < n);
            let value = if inside {
                field.data[idx(pos[0] as usize, pos[1] as usize, pos[2] as usize)][comp]
            } else {
                vacuum[comp]
            };
            total += weight * value;
        }
        total
    };
    let mut data = vec![[0.0; 3]; n * n * n];
    for x in 0..n {
        let cx = -half + x as f64 * dx;
        for y in 0..n {
            let cy = -half + y as f64 * dx;
            for z in 0..n {
                let cz = -half + z as f64 * dx;
                let sx = (cx / scale + half) / dx;
                let sy = (cy / scale + half) / dx;
                let sz = (cz / scale + half) / dx;
                let mut v = [
                    sample(sx, sy, sz, 0),
                    sample(sx, sy, sz, 1),
                    sample(sx, sy, sz, 2),
                ];
                let m = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if m > 1e-12 {
                    for c in v.iter_mut() {
                        *c /= m;
                    }
                }
                let boundary = x == 0 || y == 0 || z == 0 || x == n - 1 || y == n - 1 || z == n - 1;
                data[idx(x, y, z)] = if boundary { vacuum } else { v };
            }
        }
    }
    Field3 { n, dx, data }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let started = Instant::now();
    let mut field = analytic_field(N, LENGTH, false);
    let mut rows: Vec<(f64, f64, f64, f64)> = Vec::new();
    let mut best_abs = f64::INFINITY;
    let mut best_field = field.clone();
    for iteration in 0..ITERATIONS {
        for _ in 0..STEPS {
            let force = force_field(&field, 0.0, 1.0, 1.0);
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
            normalize_field(&mut field);
        }
        let terms = energy_terms(&field, 0.0, 1.0, 1.0);
        let force = force_field(&field, 0.0, 1.0, 1.0);
        let force_rms = (force
            .iter()
            .map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
            .sum::<f64>()
            / (force.len() as f64 * 3.0))
            .sqrt();
        // Python force_rms is the through-normalize JAX gradient RMS:
        // at a unit field that gradient is the tangential projection
        // (I - n n^T) F of the raw force. Report both.
        let tangential_rms = (field
            .data
            .iter()
            .zip(force.iter())
            .map(|(nv, fv)| {
                let radial = nv[0] * fv[0] + nv[1] * fv[1] + nv[2] * fv[2];
                (0..3).map(|c| (fv[c] - radial * nv[c]).powi(2)).sum::<f64>()
            })
            .sum::<f64>()
            / (force.len() as f64 * 3.0))
            .sqrt();
        let h = hopf_charge_spectral(&field);
        let z3 = z3_order(&field);
        let lambda = (terms.e4 / terms.e2).sqrt();
        let virial = terms.e2 - terms.e4;
        println!(
            "iter={iteration} E={:.9} E2={:.9} E4={:.9} virial={virial:.9} H={h:.9} Z3={z3:.9} force_rms={force_rms:.9} tangential_rms={tangential_rms:.9} lambda={lambda:.9}",
            terms.total, terms.e2, terms.e4
        );
        rows.push((terms.total, virial, h, tangential_rms));
        if virial.abs() < best_abs {
            best_abs = virial.abs();
            best_field = field.clone();
        }
        let lambda_eff = lambda.sqrt();
        field = rescale_field(&field, lambda_eff);
    }
    let best = rows
        .iter()
        .enumerate()
        .min_by(|a, b| a.1 .1.abs().partial_cmp(&b.1 .1.abs()).unwrap())
        .unwrap();
    let (best_e, best_virial, best_h, best_rms) = *best.1;
    let energy_decreased = rows.last().unwrap().0 < rows.first().unwrap().0;
    println!(
        "best_iter={} virial={best_virial:.9} H={best_h:.9} force_rms={best_rms:.9} E_best={best_e:.9} E_initial={:.9} elapsed_s={:.1}",
        best.0,
        rows.first().unwrap().0,
        started.elapsed().as_secs_f64()
    );
    assert!(best_virial.abs() < 0.1, "best |virial| {} not < 0.1", best_virial.abs());
    assert!(
        (best_h - 1.0).abs() < 0.01,
        "best |H-1| {} not < 0.01",
        (best_h - 1.0).abs()
    );
    assert!(energy_decreased, "final energy did not decrease");
    assert!(best_rms < 0.01, "best force rms {best_rms} not < 0.01");
    if let Some(path) = args.get(1) {
        let mut bytes = Vec::with_capacity(best_field.data.len() * 24);
        for v in &best_field.data {
            for c in 0..3 {
                bytes.extend_from_slice(&v[c].to_le_bytes());
            }
        }
        std::fs::write(path, bytes).expect("write candidate field");
        println!("saved best-virial field to {path} (|virial|={best_abs:.3e})");
    }
    println!("claim_14c_rerun: gates PASS (candidate only, no stability proof)");
}
