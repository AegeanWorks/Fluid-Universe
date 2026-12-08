//! Where does the claim-14e saddle go? Gradient flow along the unstable mode.
//!
//! The analytic H=1 pure-FN field is a saddle with two negative tangent
//! eigenvalues (-2.596, -2.450). This example extracts the lowest Ritz vector
//! with Lanczos, displaces the field by eps along it, and runs the tangential
//! gradient flow (dt = 5e-4, through-normalization), recording the total energy,
//! Hopf charge and Z3 order every 50 steps. A control run without the
//! displacement is printed alongside.
//!
//! Usage: hopfion_saddle_flow <steps> [eps]

use fluid_universe::simulation::{
    analytic_field, energy_terms, force_field, hopf_charge_spectral, normalize_field, z3_order, Field3,
};
use std::time::Instant;

const N: usize = 64;
const LENGTH: f64 = 10.0;

fn jacobi(a: &mut Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v = vec![vec![0.0; n]; n];
    for i in 0..n { v[i][i] = 1.0; }
    for _ in 0..100 {
        let mut off = 0.0;
        for i in 0..n { for j in (i + 1)..n { off += a[i][j] * a[i][j]; } }
        if off < 1.0e-22 { break; }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q].abs() < 1.0e-18 { continue; }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let (vkp, vkq) = (v[k][p], v[k][q]);
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i][i]).collect(), v)
}

fn step_tangential(field: &Field3, dt: f64) -> Field3 {
    let mut out = field.clone();
    let force = force_field(field, 0.0, 1.0, 1.0);
    for (i, v) in field.data.iter().enumerate() {
        let f = force[i];
        let radial = f[0] * v[0] + f[1] * v[1] + f[2] * v[2];
        for c in 0..3 {
            out.data[i][c] = v[c] - dt * (f[c] - radial * v[c]);
        }
    }
    normalize_field(&mut out);
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let steps: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(400);
    let eps: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(0.02);
    let mut field = analytic_field(N, LENGTH, false);
    normalize_field(&mut field);
    let count = N * N * N;
    let mut frames = vec![[[0.0_f64; 3]; 2]; count];
    for (i, v) in field.data.iter().enumerate() {
        let refv = if v[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
        let mut e1 = [
            v[1] * refv[2] - v[2] * refv[1],
            v[2] * refv[0] - v[0] * refv[2],
            v[0] * refv[1] - v[1] * refv[0],
        ];
        let m = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
        for c in 0..3 { e1[c] /= m; }
        let e2 = [
            v[1] * e1[2] - v[2] * e1[1],
            v[2] * e1[0] - v[0] * e1[2],
            v[0] * e1[1] - v[1] * e1[0],
        ];
        frames[i] = [e1, e2];
    }
    let force0 = force_field(&field, 0.0, 1.0, 1.0);
    let mut radial = vec![0.0_f64; count];
    for i in 0..count {
        let v = field.data[i];
        radial[i] = v[0] * force0[i][0] + v[1] * force0[i][1] + v[2] * force0[i][2];
    }
    let h = 1e-5_f64;
    let apply = |u: &[[f64; 2]]| -> Vec<[f64; 2]> {
        let mut plus = field.clone();
        let mut minus = field.clone();
        for i in 0..count {
            let [e1, e2] = frames[i];
            for c in 0..3 {
                let d = u[i][0] * e1[c] + u[i][1] * e2[c];
                plus.data[i][c] += h * d;
                minus.data[i][c] -= h * d;
            }
        }
        let fp = force_field(&plus, 0.0, 1.0, 1.0);
        let fm = force_field(&minus, 0.0, 1.0, 1.0);
        let mut out = vec![[0.0_f64; 2]; count];
        for i in 0..count {
            let [e1, e2] = frames[i];
            let mut hh = [0.0_f64; 3];
            for c in 0..3 {
                hh[c] = (fp[i][c] - fm[i][c]) / (2.0 * h)
                    - radial[i] * u[i][0] * e1[c]
                    - radial[i] * u[i][1] * e2[c];
            }
            out[i][0] = hh[0] * e1[0] + hh[1] * e1[1] + hh[2] * e1[2];
            out[i][1] = hh[0] * e2[0] + hh[1] * e2[1] + hh[2] * e2[2];
        }
        out
    };
    let dot = |a: &[[f64; 2]], b: &[[f64; 2]]| -> f64 {
        a.iter().zip(b.iter()).map(|(x, y)| x[0] * y[0] + x[1] * y[1]).sum()
    };
    let norm = |a: &[[f64; 2]]| -> f64 { dot(a, a).sqrt() };
    let mut v: Vec<[f64; 2]> = (0..count)
        .map(|i| {
            let x = i as f64;
            [(x * 0.0013).sin() + (x * 0.0007).cos(), (x * 0.0019).cos() - (x * 0.0011).sin()]
        })
        .collect();
    let nv = norm(&v);
    for a in v.iter_mut() { a[0] /= nv; a[1] /= nv; }
    let mut basis: Vec<Vec<[f64; 2]>> = Vec::new();
    let mut alphas: Vec<f64> = Vec::new();
    let mut betas: Vec<f64> = Vec::new();
    let mut previous: Vec<[f64; 2]> = vec![[0.0; 2]; count];
    let mut beta_prev = 0.0_f64;
    for _ in 0..20 {
        basis.push(v.clone());
        let mut w = apply(&v);
        let alpha = dot(&w, &v);
        alphas.push(alpha);
        for i in 0..count {
            for c in 0..2 { w[i][c] -= alpha * v[i][c] + beta_prev * previous[i][c]; }
        }
        for _ in 0..2 {
            for b in &basis {
                let coef = dot(&w, b);
                for i in 0..count { w[i][0] -= coef * b[i][0]; w[i][1] -= coef * b[i][1]; }
            }
        }
        let beta = norm(&w);
        betas.push(beta);
        previous = v;
        v = w;
        let nv = norm(&v);
        for a in v.iter_mut() { a[0] /= nv; a[1] /= nv; }
        beta_prev = beta;
    }
    let m = alphas.len();
    let mut t = vec![vec![0.0_f64; m]; m];
    for i in 0..m {
        t[i][i] = alphas[i];
        if i + 1 < m { t[i][i + 1] = betas[i]; t[i + 1][i] = betas[i]; }
    }
    let (vals, vecs) = jacobi(&mut t);
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| vals[a].partial_cmp(&vals[b]).unwrap());
    let mut ritz: Vec<[f64; 2]> = vec![[0.0; 2]; count];
    for (i, b) in basis.iter().enumerate() {
        let y = vecs[i][order[0]];
        for j in 0..count { ritz[j][0] += y * b[j][0]; ritz[j][1] += y * b[j][1]; }
    }
    let nr = norm(&ritz);
    for a in ritz.iter_mut() { a[0] /= nr; a[1] /= nr; }
    println!("lowest_ritz={:.6}", vals[order[0]]);
    // Perturbed start.
    let mut f = field.clone();
    for i in 0..count {
        let [e1, e2] = frames[i];
        for c in 0..3 { f.data[i][c] += eps * (ritz[i][0] * e1[c] + ritz[i][1] * e2[c]); }
    }
    normalize_field(&mut f);
    let started = Instant::now();
    let dt = 5.0e-4_f64;
    println!("# step  E_total  H  Z3");
    for s in 0..=steps {
        if s % 50 == 0 {
            let e = energy_terms(&f, 0.0, 1.0, 1.0);
            println!("{s} {:.6e} {:.6} {:.6}", e.total, hopf_charge_spectral(&f), z3_order(&f));
        }
        if s == steps { break; }
        f = step_tangential(&f, dt);
    }
    println!("elapsed={:.1}s", started.elapsed().as_secs_f64());
    // Control: no displacement.
    let mut g = analytic_field(N, LENGTH, false);
    normalize_field(&mut g);
    println!("# control");
    for s in 0..=steps {
        if s % 100 == 0 {
            let e = energy_terms(&g, 0.0, 1.0, 1.0);
            println!("{s} {:.6e} {:.6} {:.6}", e.total, hopf_charge_spectral(&g), z3_order(&g));
        }
        if s == steps { break; }
        g = step_tangential(&g, dt);
    }
}
