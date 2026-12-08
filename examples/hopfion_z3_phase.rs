//! Does the dynamical Z3 order carry a flavour phase?
//!
//! The analytic H=1 field has zero Z3 order; under the mu = 20 tangential flow
//! the recorded runs develop Z3 ~ 0.5. This example tracks both the magnitude
//! and the *phase* of the complex Z3 order parameter and compares it with the
//! Koide phases 2/9, 1/10 and 2/39. If the dynamics selected one of them, that
//! would be the first direct link between the field dynamics and the flavour
//! numbers.
//!
//! Usage: hopfion_z3_phase <steps>

use fluid_universe::simulation::{analytic_field, force_field, normalize_field, Field3};
use std::f64::consts::PI;
use std::time::Instant;

const N: usize = 64;
const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 2.5e-4;

fn z3_complex(field: &Field3) -> (f64, f64, f64) {
    let eps = 1.0e-12_f64;
    let (mut re, mut im, mut wt) = (0.0, 0.0, 0.0);
    for v in &field.data {
        let (a, b) = (v[0], v[1]);
        let rho2 = a * a + b * b;
        if rho2 < eps { continue; }
        let s = rho2 + eps;
        let den = s * s.sqrt();
        re += rho2 * (a * a * a - 3.0 * a * b * b) / den;
        im += rho2 * (3.0 * a * a * b - b * b * b) / den;
        wt += rho2;
    }
    (re, im, wt)
}

fn step(field: &Field3) -> Field3 {
    let force = force_field(field, MU, 1.0, 1.0);
    let mut out = field.clone();
    for (site, v) in field.data.iter().enumerate() {
        let i = site / (N * N);
        let j = (site / N) % N;
        let k = site % N;
        if i == 0 || j == 0 || k == 0 || i == N - 1 || j == N - 1 || k == N - 1 { continue; }
        let f = force[site];
        let radial = f[0] * v[0] + f[1] * v[1] + f[2] * v[2];
        for c in 0..3 {
            out.data[site][c] = v[c] - DT * (f[c] - radial * v[c]);
        }
    }
    normalize_field(&mut out);
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let steps: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(2000);
    let mut field = analytic_field(N, LENGTH, false);
    normalize_field(&mut field);
    println!("# step  |Z3|  phase  nearest_target");
    let targets = [("2/9", 2.0 / 9.0), ("1/10", 0.1), ("2/39", 2.0 / 39.0), ("0", 0.0)];
    let started = Instant::now();
    for s in 0..=steps {
        if s % 200 == 0 {
            let (re, im, wt) = z3_complex(&field);
            let mag = if wt > 0.0 { (re * re + im * im).sqrt() / wt } else { 0.0 };
            let phase = im.atan2(re);
            let mut best = ("", 9.0_f64);
            for (name, t) in targets {
                let d = (phase.abs() - t).abs();
                if d < best.1 { best = (name, d); }
            }
            println!("{s} {mag:.6} {phase:+.6} {} (d={:.2e})", best.0, best.1);
        }
        if s == steps { break; }
        field = step(&field);
    }
    println!("elapsed={:.1}s", started.elapsed().as_secs_f64());
    println!("targets: 2/9={:.6} 1/10={:.6} 2/39={:.6} pi/3={:.6}", 2.0 / 9.0, 0.1, 2.0 / 39.0, PI / 3.0);
}
