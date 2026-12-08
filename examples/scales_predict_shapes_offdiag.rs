//! Off-diagonal shared spurion: M_s = a_s P + Phi.
//!
//! The linear identity Q = 1/3 + sum(lambda^2)/(9 a_s^2) assumed the sector
//! scale entering as a_s I, which shifts every eigenvalue equally. If instead the
//! scale couples through a fixed projector P = u u^dag (u = (1,1,1)/sqrt3) and
//! the spurion Phi is off-diagonal, the eigenvalues are not a_s + lambda_i and
//! the identity does not apply. This example scans the four spurion parameters
//! (two diagonal, one complex off-diagonal) and reports the reachable (Q, delta)
//! region against the required values.

use std::f64::consts::PI;

type C = (f64, f64);

fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }

fn eig(mut a: [[C; 3]; 3]) -> Vec<f64> {
    for _ in 0..100 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..3 {
            for j in (i + 1)..3 {
                let m = (a[i][j].0 * a[i][j].0 + a[i][j].1 * a[i][j].1).sqrt();
                if m > mx { mx = m; p = i; q = j; }
            }
        }
        if mx < 1e-13 { break; }
        let apq = a[p][q];
        let phi = apq.1.atan2(apq.0);
        let theta = 0.5 * (2.0 * mx).atan2(a[q][q].0 - a[p][p].0);
        let (c, s) = (theta.cos(), theta.sin());
        let mut u = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { u[i][i] = (1.0, 0.0); }
        u[p][p] = (c, 0.0);
        u[q][q] = (c, 0.0);
        u[p][q] = (s * phi.cos(), s * phi.sin());
        u[q][p] = (-s * phi.cos(), s * phi.sin());
        let mut ud = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { for j in 0..3 { ud[i][j] = (u[j][i].0, -u[j][i].1); } }
        let mut t = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { for j in 0..3 {
            let mut z = (0.0, 0.0);
            for k in 0..3 { z = cadd(z, cmul(ud[i][k], a[k][j])); }
            t[i][j] = z;
        } }
        for i in 0..3 { for j in 0..3 {
            let mut z = (0.0, 0.0);
            for k in 0..3 { z = cadd(z, cmul(t[i][k], u[k][j])); }
            a[i][j] = z;
        } }
    }
    vec![a[0][0].0, a[1][1].0, a[2][2].0]
}

fn shape(chi: [f64; 3]) -> Option<(f64, f64)> {
    let mut x = chi;
    x.sort_by(|a, b| b.partial_cmp(a).unwrap());
    if x.iter().any(|v| *v <= 1e-9) { return None; }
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
    let scales = [0.5519_f64, 0.6558, 4.5980];
    let tq = [2.0 / 3.0, 0.75, 8.0 / 9.0];
    let td = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut best = (f64::INFINITY, [0.0_f64; 4]);
    let mut trend = [0.0_f64; 3];
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut count = 0usize;
    for _ in 0..400_000 {
        let mut r = [0.0_f64; 4];
        for j in 0..4 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            r[j] = -1.0 + 2.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let (x, y, wr, wi) = (r[0], r[1], r[2], r[3]);
        let z = -x - y;
        // Phi = [[x, w, 0],[w*, y, 0],[0,0,z]], P = J/3
        let mut base = [[(0.0, 0.0); 3]; 3];
        base[0][0] = (x, 0.0);
        base[1][1] = (y, 0.0);
        base[2][2] = (z, 0.0);
        base[0][1] = (wr, wi);
        base[1][0] = (wr, -wi);
        let mut worst = 0.0_f64;
        let mut t = [0.0_f64; 3];
        let mut ok = true;
        for s in 0..3 {
            let a = scales[s];
            // positive-definite shift so the eigenvalues are valid sqrt-masses
            let mut m = base;
            for i in 0..3 {
                for j in 0..3 { m[i][j] = cadd(m[i][j], (a / 3.0, 0.0)); }
                m[i][i].0 += 3.0;
            }
            let lam = eig(m);
            match shape([lam[0], lam[1], lam[2]]) {
                Some((q, d)) => {
                    t[s] = q;
                    worst = worst.max(((q - tq[s]).powi(2) + (d - td[s]).powi(2)).sqrt());
                }
                None => { ok = false; }
            }
        }
        if ok {
            count += 1;
            if worst < best.0 { best = (worst, r); trend = t; }
        }
    }
    println!("# valid points: {} ; best worst error {:.4}", count, best.0);
    println!("# parameters: x={:.4}, y={:.4}, w=({:.4},{:.4})", best.1[0], best.1[1], best.1[2], best.1[3]);
    println!("# Q trend across the three sectors: {:.4}, {:.4}, {:.4}", trend[0], trend[1], trend[2]);
    println!("# required Q trend: 0.6667, 0.7500, 0.8889");
    println!("# four spurion parameters against six observables");
}
