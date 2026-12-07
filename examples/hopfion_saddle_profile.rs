//! Nonlinear energy profile along the lowest eigenmode of the claim-14e field.
//!
//! Builds the constrained tangent Hessian of the analytic H=1 pure-FN field
//! (same operator as hopfion_hessian_lanczos), runs Lanczos with full
//! reorthogonalization, extracts the Ritz vector of the lowest eigenvalue, and
//! evaluates the full nonlinear energy at finite displacements along it.
//! A maximum at eps = 0 shows the point is a saddle of the energy itself, not
//! only of its quadratic form.
//!
//! Usage: hopfion_saddle_profile <lanczos_steps>

use fluid_universe::simulation::{analytic_field, energy_terms, force_field, normalize_field};
use std::time::Instant;

const N: usize = 64;
const LENGTH: f64 = 10.0;

fn jacobi(a: &mut Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
    let mut v = vec![vec![0.0; n]; n];
    for i in 0..n {
        v[i][i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                off += a[i][j] * a[i][j];
            }
        }
        if off < 1.0e-22 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q].abs() < 1.0e-18 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let vals = (0..n).map(|i| a[i][i]).collect::<Vec<f64>>();
    (vals, v)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let steps: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(24);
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
    let eps = 1e-5_f64;
    let apply = |u: &[[f64; 2]]| -> Vec<[f64; 2]> {
        let mut plus = field.clone();
        let mut minus = field.clone();
        for i in 0..count {
            let [e1, e2] = frames[i];
            for c in 0..3 {
                let d = u[i][0] * e1[c] + u[i][1] * e2[c];
                plus.data[i][c] += eps * d;
                minus.data[i][c] -= eps * d;
            }
        }
        let fp = force_field(&plus, 0.0, 1.0, 1.0);
        let fm = force_field(&minus, 0.0, 1.0, 1.0);
        let mut out = vec![[0.0_f64; 2]; count];
        for i in 0..count {
            let [e1, e2] = frames[i];
            let mut h = [0.0_f64; 3];
            for c in 0..3 {
                h[c] = (fp[i][c] - fm[i][c]) / (2.0 * eps)
                    - radial[i] * u[i][0] * e1[c]
                    - radial[i] * u[i][1] * e2[c];
            }
            out[i][0] = h[0] * e1[0] + h[1] * e1[1] + h[2] * e1[2];
            out[i][1] = h[0] * e2[0] + h[1] * e2[1] + h[2] * e2[2];
        }
        out
    };
    let dot = |a: &[[f64; 2]], b: &[[f64; 2]]| -> f64 {
        a.iter().zip(b.iter()).map(|(x, y)| x[0] * y[0] + x[1] * y[1]).sum()
    };
    let norm = |a: &[[f64; 2]]| -> f64 { dot(a, a).sqrt() };
    let started = Instant::now();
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
    for _ in 0..steps {
        basis.push(v.clone());
        let mut w = apply(&v);
        let alpha = dot(&w, &v);
        alphas.push(alpha);
        for i in 0..count {
            for c in 0..2 {
                w[i][c] -= alpha * v[i][c] + beta_prev * previous[i][c];
            }
        }
        for _ in 0..2 {
            for b in &basis {
                let coef = dot(&w, b);
                for i in 0..count {
                    w[i][0] -= coef * b[i][0];
                    w[i][1] -= coef * b[i][1];
                }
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
        if i + 1 < m {
            t[i][i + 1] = betas[i];
            t[i + 1][i] = betas[i];
        }
    }
    let (vals, vecs) = jacobi(&mut t);
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| vals[a].partial_cmp(&vals[b]).unwrap());
    println!("lowest_ritz={:.6} next={:.6} elapsed={:.1}s", vals[order[0]], vals[order[1]], started.elapsed().as_secs_f64());
    let mut ritz: Vec<[f64; 2]> = vec![[0.0; 2]; count];
    let col = order[0];
    for (i, b) in basis.iter().enumerate() {
        let y = vecs[i][col];
        for j in 0..count {
            ritz[j][0] += y * b[j][0];
            ritz[j][1] += y * b[j][1];
        }
    }
    let nr = norm(&ritz);
    for a in ritz.iter_mut() { a[0] /= nr; a[1] /= nr; }
    println!("rayleigh={:.6}", dot(&apply(&ritz), &ritz));
    println!("# eps  E_total  delta_vs_zero  E2  E4  V");
    let base = energy_terms(&field, 0.0, 1.0, 1.0);
    for e in [-0.08_f64, -0.04, -0.02, -0.01, 0.0, 0.01, 0.02, 0.04, 0.08] {
        let mut f = field.clone();
        for i in 0..count {
            let [e1, e2] = frames[i];
            for c in 0..3 {
                f.data[i][c] += e * (ritz[i][0] * e1[c] + ritz[i][1] * e2[c]);
            }
        }
        normalize_field(&mut f);
        let en = energy_terms(&f, 0.0, 1.0, 1.0);
        println!(
            "{e:+.2} {:.6e} {:+.3e} {:.6e} {:.6e} {:.6e}",
            en.total, en.total - base.total, en.e2, en.e4, en.potential
        );
    }
}
