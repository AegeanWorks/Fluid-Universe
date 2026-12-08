//! Non-rank-one two-spurion SU(3): chi = (1, omega, omega^2) alignment.
//!
//! With chi in the 3bar aligned as (1, omega, omega^2), the Hermitian invariant
//! A_ij = chi_i chi_j^* is the circulant (1, omega^2, omega) - full rank, unlike
//! the (1,1,1) alignment which gave J. The 6 spurion eta is a Hermitian
//! circulant (alpha, beta, beta^*). Then
//!   M(r) = eta + r A
//! is Hermitian circulant with coefficients a = alpha + r, b = beta + r omega^2,
//! c = beta^* + r omega, and eigenvalues lambda_k = a + b omega^k + c omega^(2k).
//! The example scans r, computes the Koide shape (Q, delta) of the eigenvalue
//! triple and reports the closest approach to the three required points.

use std::f64::consts::TAU;

fn eig(m: [[(f64, f64); 3]; 3]) -> Vec<f64> {
    // eigenvalues of a Hermitian circulant: lambda_k = a + b w^k + c w^(2k)
    let (a, b, c) = (m[0][0].0, (m[0][1].0, m[0][1].1), (m[0][2].0, m[0][2].1));
    let _ = a;
    let mut out = Vec::new();
    for k in 0..3 {
        let w1 = (TAU * k as f64 / 3.0).cos();
        let w1i = (TAU * k as f64 / 3.0).sin();
        let w2 = (2.0 * TAU * k as f64 / 3.0).cos();
        let w2i = (2.0 * TAU * k as f64 / 3.0).sin();
        let re = a + b.0 * w1 - b.1 * w1i + c.0 * w2 - c.1 * w2i;
        out.push(re);
    }
    out
}

fn shape(lambda: [f64; 3]) -> Option<(f64, f64)> {
    if lambda.iter().any(|v| *v <= 1e-9) { return None; }
    let mut m = lambda;
    m.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let q = m.iter().sum::<f64>() / m.iter().map(|v| v.sqrt()).sum::<f64>().powi(2);
    let y: Vec<f64> = m.iter().map(|v| v.sqrt()).collect();
    let mean = y.iter().sum::<f64>() / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in y.iter().enumerate() {
        let th = -TAU * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let mut d = im.atan2(re);
    while d > std::f64::consts::PI / 3.0 { d -= TAU / 3.0; }
    while d <= -std::f64::consts::PI / 3.0 { d += TAU / 3.0; }
    Some((q, d.abs()))
}

fn main() {
    let targets = [(2.0 / 3.0, 2.0 / 9.0), (0.75, 0.1), (8.0 / 9.0, 2.0 / 39.0)];
    // A = circulant (1, omega^2, omega) as (a, b, c) with c = b^*
    let w2 = (2.0 * TAU / 3.0).cos();
    let w2i = (2.0 * TAU / 3.0).sin();
    let a_mat = (1.0_f64, (w2, w2i), (w2, -w2i));
    // several Hermitian eta alignments
    let etas = [
        (1.0_f64, 0.30, 0.4_f64),
        (1.0, 0.40, 1.2),
        (1.0, 0.20, 0.0),
        (2.0, 0.50, 2.0),
    ];
    for (alpha, rho, theta) in etas {
        let beta = (rho * theta.cos(), rho * theta.sin());
        let mut worst = (f64::INFINITY, 0.0_f64);
        let mut devs = Vec::new();
        for (tq, td) in targets {
            let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64);
            let mut r = -1.5_f64;
            while r <= 2.5 {
                // M(r) coefficients
                let a = alpha + r * a_mat.0;
                let b = (beta.0 + r * a_mat.1.0, beta.1 + r * a_mat.1.1);
                let c = (beta.0 + r * a_mat.2.0, beta.1 + r * a_mat.2.1);
                let m = [[(a, 0.0), (b.0, b.1), (c.0, c.1)],
                         [(b.0, -b.1), (a, 0.0), (b.0, b.1)],
                         [(c.0, -c.1), (b.0, -b.1), (a, 0.0)]];
                let lam = eig(m);
                if let Some((q, dd)) = shape([lam[0], lam[1], lam[2]]) {
                    let e = (q - tq).powi(2) + (dd - td).powi(2);
                    if e < best.0 { best = (e, r, q); }
                }
                r += 0.0005;
            }
            devs.push(best);
            worst = (worst.0.min(best.0), 0.0);
        }
        let worst_dev = devs.iter().map(|b| b.0).fold(0.0_f64, f64::max).sqrt();
        println!("# eta (alpha={:.1}, |beta|={:.2}, arg={:.2}): worst distance {:.4}", alpha, rho, theta, worst_dev);
        for (i, b) in devs.iter().enumerate() {
            println!("   target {:?}: closest r={:.4} Q={:.4} distance {:.4}", targets[i], b.1, b.2, b.0.sqrt());
        }
    }
    println!("# required (Q, delta): (0.6667,0.2222) (0.7500,0.1000) (0.8889,0.0513)");
}
