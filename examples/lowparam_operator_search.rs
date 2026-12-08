//! Systematic search over low-parameter operators, then quantisation.
//!
//! Part 1: a four-parameter family of operators that could in principle fix the
//! couplings from a symmetry-breaking sector:
//!   M_s = D + lambda_s R,   D = diag(1, x, y),   R = u u^dag,
//!   u = (1, e^{i theta}, e^{i phi}) / sqrt(3),
//! with (x, y, theta, phi) shared and lambda_s the observed sector scales.
//! The scan asks whether any point reproduces all three shapes.
//!
//! Part 2: quantisation alternatives. Flux quantisation gives phases 2 pi p/q
//! (rational multiples of 2 pi); instanton-induced scales give ratios
//! exp(integer x action). Both are checked against the data.

use std::f64::consts::PI;

const SCALES: [f64; 3] = [0.5519, 0.6558, 4.5980];
const TQ: [f64; 3] = [2.0 / 3.0, 0.75, 8.0 / 9.0];
const TD: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn shape(mut ev: Vec<f64>) -> Option<(f64, f64)> {
    ev.sort_by(|a, b| b.partial_cmp(a).unwrap());
    if ev.iter().any(|v| *v <= 1e-9) { return None; }
    let q = ev.iter().map(|v| v * v).sum::<f64>() / ev.iter().sum::<f64>().powi(2);
    let x: Vec<f64> = ev.iter().map(|v| v.abs().sqrt()).collect();
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in x.iter().enumerate() {
        let th = -2.0 * PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let mut d = (2.0 * im / 3.0).atan2(2.0 * re / 3.0);
    while d > PI / 3.0 { d -= 2.0 * PI / 3.0; }
    while d <= -PI / 3.0 { d += 2.0 * PI / 3.0; }
    Some((q, d.abs()))
}

fn eig(m: [[f64; 3]; 3]) -> Vec<f64> {
    // symmetric 3x3 Jacobi (the matrices here are real symmetric)
    let mut a = m;
    for _ in 0..100 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..3 {
            for j in (i + 1)..3 {
                if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; }
            }
        }
        if mx < 1e-13 { break; }
        let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
        let c = 1.0 / (t * t + 1.0).sqrt();
        let s = t * c;
        for k in 0..3 {
            let (akp, akq) = (a[k][p], a[k][q]);
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
        }
        for k in 0..3 {
            let (apk, aqk) = (a[p][k], a[q][k]);
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
        }
    }
    vec![a[0][0], a[1][1], a[2][2]]
}

fn main() {
    // Part 1: the four-parameter scan. theta, phi are phases; the matrix is
    // complex Hermitian, so use its real 6x6 representation.
    let mut best = (f64::INFINITY, [0.0_f64; 4]);
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut valid = 0usize;
    for _ in 0..300_000 {
        let mut r = [0.0_f64; 4];
        for j in 0..4 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            r[j] = -1.0 + 2.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let (x, y, theta, phi) = (r[0], r[1], r[2] * PI, r[3] * PI);
        // R = u u^dag with u = (1, e^{i theta}, e^{i phi})/sqrt3 (complex Hermitian)
        let u = [(1.0_f64, 0.0_f64), (theta.cos(), theta.sin()), (phi.cos(), phi.sin())];
        let mut worst = 0.0_f64;
        let mut ok = true;
        for s in 0..3 {
            let lam = SCALES[s];
            // real 6x6 representation of M = D + lam R
            let mut h = vec![vec![0.0_f64; 6]; 6];
            let d = [1.0_f64, x, y];
            for i in 0..3 {
                for j in 0..3 {
                    let re = lam * (u[i].0 * u[j].0 + u[i].1 * u[j].1) / 3.0;
                    let im = lam * (u[j].0 * u[i].1 - u[i].0 * u[j].1) / 3.0;
                    h[i][j] += re;
                    h[3 + i][3 + j] += re;
                    h[i][3 + j] -= im;
                    h[3 + i][j] += im;
                }
                h[i][i] += d[i];
                h[3 + i][3 + i] += d[i];
            }
            // eigenvalues of the real symmetric 6x6 are doubled: take three
            let mut a = h;
            for _ in 0..80 {
                let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
                for i in 0..6 {
                    for j in (i + 1)..6 {
                        if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; }
                    }
                }
                if mx < 1e-12 { break; }
                let th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..6 {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..6 {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
            let mut ev: Vec<f64> = (0..3).map(|i| a[i][i]).collect();
            ev.sort_by(|m, n| n.partial_cmp(m).unwrap());
            match shape(ev) {
                Some((q, dd)) => {
                    worst = worst.max(((q - TQ[s]).powi(2) + (dd - TD[s]).powi(2)).sqrt());
                }
                None => { ok = false; }
            }
        }
        if ok {
            valid += 1;
            if worst < best.0 { best = (worst, r); }
        }
    }
    println!("# part 1: four-parameter operator family M_s = diag(1,x,y) + lambda_s u u^dag");
    println!("#   valid points {} ; best worst error {:.4} at x={:.3} y={:.3} theta={:.3} phi={:.3}",
        valid, best.0, best.1[0], best.1[1], best.1[2] * PI, best.1[3] * PI);

    // Part 2: quantisation checks.
    println!("# part 2: quantisation");
    for (delta, name) in [(2.0 / 9.0, "2/9"), (0.1, "1/10"), (2.0 / 39.0, "2/39")] {
        let x = delta / (2.0 * PI);
        let mut bestq = (f64::INFINITY, 0i64, 1i64);
        for q in 1..=200i64 {
            let p = (x * q as f64).round() as i64;
            let e = (x - p as f64 / q as f64).abs();
            if e < bestq.0 { bestq = (e, p, q); }
        }
        println!("#   delta={name}: delta/(2pi)={x:.6}, best p/q with q<=200 = {}/{}, error {:.2e} rad",
            bestq.1, bestq.2, bestq.0 * 2.0 * PI);
    }
    // instanton: ln(scale ratios) should be integer multiples of an action
    let l1 = (SCALES[1] / SCALES[0]).ln();
    let l2 = (SCALES[2] / SCALES[0]).ln();
    println!("#   ln(scale ratios) = 0, {l1:.4}, {l2:.4}; ratio {:.2} (needs small integers for a quantised action)",
        l2 / l1);
}
