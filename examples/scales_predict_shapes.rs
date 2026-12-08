//! A breaking sector that sets both the scales and the shapes.
//!
//! Suppose the family-breaking sector gives each sector an overall scale a_s
//! (the mean sqrt(m) of that sector) and a shared adjoint VEV Phi with spectrum
//! lambda = (l1, l2, -l1-l2). If the sector mass matrix is M_s = a_s I + Phi,
//! the sqrt-masses are chi_i = a_s + lambda_i, so the shape (Q, delta) of each
//! sector is a function of lambda/a_s alone. The three observed scales then
//! predict the three shapes from only TWO shared shape parameters (l1, l2),
//! against six observables - a genuinely predictive construction if it works.
//! This example scans (l1, l2) and reports the error against all three targets.

use std::f64::consts::PI;

const SCALES: [f64; 3] = [0.5519, 0.6558, 4.5980];

fn shape(chi: [f64; 3]) -> Option<(f64, f64)> {
    let mut x = chi;
    x.sort_by(|a, b| b.partial_cmp(a).unwrap());
    if x.iter().any(|v| *v <= 1e-9) { return None; }
    let sum_m: f64 = x.iter().map(|v| v * v).sum();
    let sum_r: f64 = x.iter().sum();
    let q = sum_m / (sum_r * sum_r);
    let mean = sum_r / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in x.iter().enumerate() {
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
    let targets = [(2.0 / 3.0, 2.0 / 9.0), (0.75, 0.1), (8.0 / 9.0, 2.0 / 39.0)];
    let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64);
    let mut bestpred = [(0.0_f64, 0.0_f64); 3];
    let n = 400usize;
    for i1 in 0..=n {
        let l1 = -0.5 * SCALES[0] + 1.0 * SCALES[0] * i1 as f64 / n as f64;
        for i2 in 0..=n {
            let l2 = -0.5 * SCALES[0] + 1.0 * SCALES[0] * i2 as f64 / n as f64;
            let l3 = -l1 - l2;
            let mut worst = 0.0_f64;
            let mut pred = [(0.0_f64, 0.0_f64); 3];
            let mut ok = true;
            for s in 0..3 {
                let a = SCALES[s];
                let chi = [a + l1, a + l2, a + l3];
                match shape(chi) {
                    Some((q, d)) => {
                        pred[s] = (q, d);
                        let e = (q - targets[s].0).powi(2) + (d - targets[s].1).powi(2);
                        worst = worst.max(e.sqrt());
                    }
                    None => { ok = false; }
                }
            }
            if ok && worst < best.0 { best = (worst, l1, l2); bestpred = pred; }
        }
    }
    println!("# scales (mean sqrt m): {:?}", SCALES);
    println!("# best shared adjoint spectrum: l1 = {:.5}, l2 = {:.5} -> worst shape error {:.4}", best.1, best.2, best.0);
    for s in 0..3 {
        println!("#   sector {s}: predicted Q={:.4}, delta={:.4} ; required Q={:.4}, delta={:.4}",
            bestpred[s].0, bestpred[s].1, targets[s].0, targets[s].1);
    }
    println!("# two shared parameters against six observables: a fit would be a genuine prediction");
}
