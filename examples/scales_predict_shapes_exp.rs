//! Non-linear shape-scale map: sqrt-masses a_s exp(lambda_i / a_s).
//!
//! The linear map a_s I + Phi gives Q = 1/3 + sum(lambda^2)/(9 a_s^2), which is
//! monotone decreasing and cannot match the observed increasing trend. This
//! example tests the non-linear maps
//!   (A) M_s = a_s exp(Phi/a_s)   ->  chi_i = a_s exp(lambda_i / a_s),
//!   (B) M_s = exp(Phi/a_s)       ->  chi_i = exp(lambda_i / a_s),
//! for which the previous identity does not apply. The shared traceless
//! spectrum lambda is scanned; the three sector shapes are compared with the
//! required (Q, delta) values at the observed scales.

use std::f64::consts::PI;

const SCALES: [f64; 3] = [0.5519, 0.6558, 4.5980];
const TQ: [f64; 3] = [2.0 / 3.0, 0.75, 8.0 / 9.0];
const TD: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn shape(chi: [f64; 3]) -> Option<(f64, f64)> {
    let mut x = chi;
    x.sort_by(|a, b| b.partial_cmp(a).unwrap());
    if x.iter().any(|v| *v <= 1e-12) { return None; }
    let q = x.iter().map(|v| v * v).sum::<f64>() / x.iter().sum::<f64>().powi(2);
    let mean = x.iter().sum::<f64>() / 3.0;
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
    for variant in 0..2 {
        let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64);
        let mut bestpred = [(0.0_f64, 0.0_f64); 3];
        let mut trend = [0.0_f64; 3];
        let n = 500usize;
        let range = 4.0_f64;
        for i1 in 0..=n {
            let l1 = -range * SCALES[0] + 2.0 * range * SCALES[0] * i1 as f64 / n as f64;
            for i2 in 0..=n {
                let l2 = -range * SCALES[0] + 2.0 * range * SCALES[0] * i2 as f64 / n as f64;
                let l3 = -l1 - l2;
                let mut worst = 0.0_f64;
                let mut pred = [(0.0_f64, 0.0_f64); 3];
                let mut ok = true;
                for s in 0..3 {
                    let a = SCALES[s];
                    let chi = if variant == 0 {
                        [a * (l1 / a).exp(), a * (l2 / a).exp(), a * (l3 / a).exp()]
                    } else {
                        [(l1 / a).exp(), (l2 / a).exp(), (l3 / a).exp()]
                    };
                    match shape(chi) {
                        Some((q, d)) => {
                            pred[s] = (q, d);
                            let e = ((q - TQ[s]).powi(2) + (d - TD[s]).powi(2)).sqrt();
                            worst = worst.max(e);
                        }
                        None => { ok = false; }
                    }
                }
                if ok && worst < best.0 {
                    best = (worst, l1, l2);
                    bestpred = pred;
                    trend = [pred[0].0, pred[1].0, pred[2].0];
                }
            }
        }
        let name = if variant == 0 { "a_s exp(Phi/a_s)" } else { "exp(Phi/a_s)" };
        println!("# variant {name}: best worst-error {:.4} at l1={:.5}, l2={:.5}", best.0, best.1, best.2);
        for s in 0..3 {
            println!("#   sector {s}: Q={:.4} delta={:.4} ; required Q={:.4} delta={:.4}",
                bestpred[s].0, bestpred[s].1, TQ[s], TD[s]);
        }
        println!("#   Q trend across the three sectors: {:.4}, {:.4}, {:.4}", trend[0], trend[1], trend[2]);
    }
    println!("# two shared parameters against six observables");
}
