//! The firmament (*raqia*) test: can this model hold an amplitude interface?
//!
//! Genesis 1:6-8 separates the waters above from the waters below with a
//! *raqia*, a word built on a root meaning "to beat out" (hammered sheet,
//! work-hardened metal): a membrane under tension. In the FN+Z3 energy
//!   E = (k/2)|grad n|^2 + (kappa/2) F^2 + mu rho^2 (1 - cos 3 phi),
//! rho^2 = a^2 + b^2 is a FLAT direction: the potential vanishes for every rho
//! when phi = 0 (mod 2pi/3). An interface in rho therefore has no potential
//! penalty and should simply diffuse, while an interface in phi is held by the
//! potential and should be a stable wall (the recorded claim-6a tension).
//!
//! This program prepares each interface in a box uniform in y and z and tracks
//! its 10-90% width over time at the mid-slice. A growing width means no
//! surface tension; a constant width means a real membrane.
//!
//! Usage: raqia_interface <N> <steps> [amplitude|phase]
//! mu = 20, K = kappa = 1, dt = 5e-4, L = 10, fixed vacuum faces.

use fluid_universe::simulation::{force_field, normalize_field, Field3};

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;

fn build(n: usize, variant: &str) -> Field3 {
    let dx = LENGTH / n as f64;
    let half = LENGTH * 0.5;
    let w = 0.25;
    let mut data = vec![[0.0; 3]; n * n * n];
    for x in 0..n {
        let cx = -half + x as f64 * dx;
        let s = 0.5 * (1.0 + ((cx) / w).tanh()); // 0 on the left, 1 on the right
        for y in 0..n {
            for z in 0..n {
                let (rho, phi) = if variant == "phase" {
                    (0.8, (2.0 * std::f64::consts::PI / 3.0) * s)
                } else {
                    (0.9 - 0.6 * s, 0.0)
                };
                let third = (1.0 - rho * rho).max(0.0).sqrt();
                data[(x * n + y) * n + z] = [rho * phi.cos(), rho * phi.sin(), third];
            }
        }
    }
    Field3 { n, dx, data }
}

fn relax(field: &mut Field3, steps: usize, sample_every: usize, variant: &str) {
    let n = field.n;
    let half = LENGTH * 0.5;
    let dx = LENGTH / n as f64;
    for step in 0..steps {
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
        if step % sample_every == 0 || step == steps - 1 {
            let j = n / 2;
            let k = n / 2;
            let mut values: Vec<f64> = Vec::with_capacity(n);
            for i in 0..n {
                let v = field.data[(i * n + j) * n + k];
                values.push(if variant == "phase" {
                    let mut p = v[1].atan2(v[0]);
                    if p < 0.0 {
                        p += 2.0 * std::f64::consts::PI;
                    }
                    p
                } else {
                    (v[0] * v[0] + v[1] * v[1]).sqrt()
                });
            }
            let lo = values[1];
            let hi = values[n - 2];
            let (a, b) = if hi > lo { (lo, hi) } else { (hi, lo) };
            let span = b - a;
            let level = |frac: f64| a + frac * span;
            let find = |target: f64| -> f64 {
                for i in 1..n - 1 {
                    let (f0, f1) = (values[i], values[i + 1]);
                    if (f0 - target) * (f1 - target) <= 0.0 && f1 != f0 {
                        let t = (target - f0) / (f1 - f0);
                        return -half + (i as f64 + t) * dx;
                    }
                }
                f64::NAN
            };
            let x10 = find(level(0.1));
            let x90 = find(level(0.9));
            println!(
                "variant={variant} step={step} t={:.3} width_10_90={:.6} low={a:.6} high={b:.6}",
                step as f64 * DT,
                (x90 - x10).abs()
            );
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() >= 3, "usage: raqia_interface <N> <steps> [amplitude|phase]");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let variant = args.get(3).map(|s| s.as_str()).unwrap_or("amplitude");
    let mut field = build(n, variant);
    relax(&mut field, steps, 200, variant);
}