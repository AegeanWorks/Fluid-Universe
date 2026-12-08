//! Vessel potentials: does anchoring the amplitude stabilise the Z3 order?
//!
//! Every negative in the motif series traces to the same fact: in
//!   E = (k/2)|grad n|^2 + (kappa/2) F^2 + mu rho^2 (1 - cos 3 phi)
//! the amplitude rho^2 = a^2 + b^2 is a FLAT direction. Nothing anchors it, so
//! (i) a density interface has no tension and (ii) a uniform Z3 domain has no
//! restoring force, which is consistent with the observed Z3 ~ N^-2.87 decay.
//!
//! The Kabbalah layer supplies the missing ingredient: the sefirot are lights
//! *and vessels* (Cordovero), and the Zohar stores a "hidden light". This
//! program adds a vessel potential and asks the decisive question:
//!
//!   mode=anchor  V = (lambda/4)(rho^2 - v^2)^2, one well at v = 0.8.
//!                Bulk runs with the analytic seed: does Z3 become
//!                resolution-stable (N=64 vs N=96) instead of N^-2.87?
//!   mode=double  V = (lambda/4)(rho^2-0.81)^2 (rho^2-0.09)^2, two wells.
//!                The density step from the raqia test: does its contrast now
//!                survive, i.e. does the firmament become a real membrane?
//!
//! Usage: vessel_potential <N> <steps> <anchor|double> <bulk|wall>
//! mu = 20, K = kappa = 1, dt = 5e-4, lambda = 20, L = 10.

use fluid_universe::simulation::{analytic_field, energy_terms, force_field, normalize_field, z3_order, Field3};

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;
const LAM: f64 = 20.0;
const V_ANCHOR: f64 = 0.8;
const V1: f64 = 0.9;
const V2: f64 = 0.3;

fn vessel_force(n: [f64; 3], mode: &str) -> [f64; 3] {
    let (a, b) = (n[0], n[1]);
    let x = a * a + b * b;
    let dvdx = if mode == "anchor" {
        (LAM / 2.0) * (x - V_ANCHOR * V_ANCHOR)
    } else {
        let x1 = V1 * V1;
        let x2 = V2 * V2;
        (LAM / 2.0) * (x - x1) * (x - x2) * (2.0 * x - x1 - x2)
    };
    // dV/da = (dV/dx) * 2a ; force = -grad V.
    [-dvdx * 2.0 * a, -dvdx * 2.0 * b, 0.0]
}

fn vessel_energy(n: [f64; 3], mode: &str) -> f64 {
    let x = n[0] * n[0] + n[1] * n[1];
    if mode == "anchor" {
        (LAM / 4.0) * (x - V_ANCHOR * V_ANCHOR).powi(2)
    } else {
        let x1 = V1 * V1;
        let x2 = V2 * V2;
        (LAM / 4.0) * (x - x1).powi(2) * (x - x2).powi(2)
    }
}

fn build(n: usize, profile: &str) -> Field3 {
    if profile == "bulk" {
        let mut f = analytic_field(n, LENGTH, false);
        normalize_field(&mut f);
        return f;
    }
    let dx = LENGTH / n as f64;
    let half = LENGTH * 0.5;
    let w = 0.25;
    let mut data = vec![[0.0; 3]; n * n * n];
    for x in 0..n {
        let cx = -half + x as f64 * dx;
        let s = 0.5 * (1.0 + (cx / w).tanh());
        let rho = V1 - (V1 - V2) * s;
        for y in 0..n {
            for z in 0..n {
                let third = (1.0 - rho * rho).max(0.0).sqrt();
                data[(x * n + y) * n + z] = [rho, 0.0, third];
            }
        }
    }
    Field3 { n, dx, data }
}

fn mid_levels(field: &Field3) -> (f64, f64, f64) {
    let n = field.n;
    let j = n / 2;
    let k = n / 2;
    let rho = |i: usize| {
        let v = field.data[(i * n + j) * n + k];
        (v[0] * v[0] + v[1] * v[1]).sqrt()
    };
    let lo = rho(1);
    let hi = rho(n - 2);
    let dx = LENGTH / n as f64;
    let half = LENGTH * 0.5;
    let (a, b) = if hi > lo { (lo, hi) } else { (hi, lo) };
    let span = b - a;
    if span < 1e-9 {
        return (a, b, f64::NAN);
    }
    let find = |frac: f64| {
        let target = a + frac * span;
        for i in 1..n - 1 {
            let (f0, f1) = (rho(i), rho(i + 1));
            if (f0 - target) * (f1 - target) <= 0.0 && f1 != f0 {
                return -half + (i as f64 + (target - f0) / (f1 - f0)) * dx;
            }
        }
        f64::NAN
    };
    (a, b, (find(0.9) - find(0.1)).abs())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() >= 5, "usage: vessel_potential <N> <steps> <anchor|double> <bulk|wall>");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let mode = args[3].clone();
    let profile = args[4].clone();
    let mut field = build(n, &profile);
    let vol = field.dx * field.dx * field.dx;
    let extra0: f64 = field.data.iter().map(|v| vessel_energy(*v, &mode)).sum::<f64>() * vol;
    let e0 = energy_terms(&field, MU, 1.0, 1.0).total + extra0;
    let (lo0, hi0, w0) = mid_levels(&field);
    for step in 0..steps {
        let base = force_field(&field, MU, 1.0, 1.0);
        for site in 0..field.data.len() {
            let i = site / (n * n);
            let j = (site / n) % n;
            let k = site % n;
            if i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1 {
                continue;
            }
            let nv = field.data[site];
            let fv = vessel_force(nv, &mode);
            let total = [
                base[site][0] + fv[0],
                base[site][1] + fv[1],
                base[site][2] + fv[2],
            ];
            let radial = total[0] * nv[0] + total[1] * nv[1] + total[2] * nv[2];
            for c in 0..3 {
                field.data[site][c] -= DT * (total[c] - radial * nv[c]);
            }
        }
        normalize_field(&mut field);
        if step % 500 == 0 || step == steps - 1 {
            let extra: f64 = field.data.iter().map(|v| vessel_energy(*v, &mode)).sum::<f64>() * vol;
            let e = energy_terms(&field, MU, 1.0, 1.0).total + extra;
            let (lo, hi, w) = mid_levels(&field);
            println!(
                "mode={mode} profile={profile} N={n} step={step} t={:.2} z3={:.9} rho2_mean={:.4} lo={lo:.4} hi={hi:.4} contrast={:.4} width={w:.4} E={e:.3} drift={:.2e}",
                step as f64 * DT,
                z3_order(&field),
                field.data.iter().map(|v| v[0] * v[0] + v[1] * v[1]).sum::<f64>() / field.data.len() as f64,
                (hi - lo).abs(),
                (e - e0).abs() / e0.max(1.0)
            );
        }
    }
    let (_, _, w) = mid_levels(&field);
    let _ = (lo0, hi0, w0, w);
}