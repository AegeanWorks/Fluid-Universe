//! SU(2)_F family symmetry with generations in 2 + 1: allowed mass structure.
//!
//! With the three generations split as a doublet and a singlet, the invariants
//! are: a doublet mass m1 (the 2x2 block is proportional to the identity), a
//! vector coupling v (2 -> 1) and a singlet mass m3. After rotating the doublet
//! the matrix is
//!   M = [[m1, 0, v], [0, m1, 0], [v*, 0, m3]].
//! Its eigenvalues are m1 and (m1+m3 +- sqrt((m1-m3)^2 + 4|v|^2))/2, so the
//! spectrum is non-degenerate for v != 0. This example maps the reachable
//! (Q, delta) region and reports the closest approach to the three required
//! shapes. Two shape parameters per sector (m1/m3, |v|/m3) against two shape
//! observables means that a fit, if it exists, is a re-parametrisation.

use std::f64::consts::PI;

fn shape(m: [f64; 3]) -> Option<(f64, f64)> {
    let mut lam = m;
    lam.sort_by(|a, b| b.partial_cmp(a).unwrap());
    if lam.iter().any(|v| *v <= 1e-9) { return None; }
    let q = lam.iter().sum::<f64>() / lam.iter().map(|v| v.sqrt()).sum::<f64>().powi(2);
    let y: Vec<f64> = lam.iter().map(|v| v.sqrt()).collect();
    let mean = y.iter().sum::<f64>() / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in y.iter().enumerate() {
        let th = -2.0 * PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let mut d = im.atan2(re);
    while d > PI / 3.0 { d -= 2.0 * PI / 3.0; }
    while d <= -PI / 3.0 { d += 2.0 * PI / 3.0; }
    Some((q, d.abs()))
}

fn main() {
    let targets = [(2.0 / 3.0, 2.0 / 9.0, "2/9"), (0.75, 0.1, "1/10"), (8.0 / 9.0, 2.0 / 39.0, "2/39")];
    let mut qmin = f64::INFINITY;
    let mut qmax = f64::NEG_INFINITY;
    let mut dmax = 0.0_f64;
    let mut best = [(f64::INFINITY, 0.0_f64, 0.0_f64, 0.0_f64); 3];
    let mut grid = 0usize;
    for i in 1..=600 {
        let x = 1.0e-6 * (10.0_f64).powf(9.0 * i as f64 / 600.0); // m1/m3 from 1e-6
        for j in 0..=600 {
            let y = 1.0e-6 * (10.0_f64).powf(9.0 * j as f64 / 600.0); // |v|/m3 from 1e-6
            let m3 = 1.0_f64;
            let m1 = x * m3;
            let v = y * m3;
            let disc = ((m1 - m3) * (m1 - m3) + 4.0 * v * v).sqrt();
            let s = [(m1 + m3 + disc) / 2.0, (m1 + m3 - disc) / 2.0, m1];
            if let Some((q, d)) = shape(s) {
                grid += 1;
                qmin = qmin.min(q);
                qmax = qmax.max(q);
                dmax = dmax.max(d);
                for t in 0..3 {
                    let (tq, td, _) = targets[t];
                    let e = (q - tq).powi(2) + (d - td).powi(2);
                    if e < best[t].0 { best[t] = (e, x, y, q); }
                }
            }
        }
    }
    println!("# reachable region: {} grid points, Q in [{:.4}, {:.4}], max |delta| {:.4}", grid, qmin, qmax, dmax);
    for t in 0..3 {
        let (tq, td, name) = targets[t];
        println!("# target {name} (Q={tq:.4}, delta={td:.4}): closest distance {:.4} at m1/m3={:.4}, |v|/m3={:.4}, Q={:.4}",
            best[t].0.sqrt(), best[t].1, best[t].2, best[t].3);
    }
    println!("# two shape parameters per sector for two shape observables: a fit is a re-parametrisation");
}
