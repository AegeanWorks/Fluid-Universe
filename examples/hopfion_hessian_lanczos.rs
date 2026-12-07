//! Independent tangent-Hessian (Lanczos) analysis of the pure-FN
//! scale-stationary Hopfion candidate (claims 14c/14d).
//!
//! Loads a saved unit-vector field (3 little-endian f64 per site), builds
//! a tangent basis per site, and applies the constrained Hessian
//! H_t(v) = P[ (F(n+eps v) - F(n-eps v)) / (2 eps) ] - (n.F0) v
//! where F is the pure-FN energy gradient and P the tangent projector.
//! Lanczos with full reorthogonalization returns the lowest eigenvalues.
//! Usage: hopfion_hessian_lanczos <field.bin|analytic> <lanczos_steps>

use fluid_universe::linalg::symmetric_eigenvalues;
use fluid_universe::simulation::{analytic_field, force_field, normalize_field, Field3};
use std::time::Instant;

fn load(path: &str) -> Field3 {
    let bytes = std::fs::read(path).expect("read field");
    let count = bytes.len() / 24;
    let n = (count as f64).cbrt().round() as usize;
    assert_eq!(n * n * n, count, "field is not a cubic grid");
    let mut data = vec![[0.0; 3]; count];
    for (i, slot) in data.iter_mut().enumerate() {
        for c in 0..3 {
            let off = (i * 3 + c) * 8;
            slot[c] = f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap());
        }
    }
    Field3 { n, dx: 10.0 / n as f64, data }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 3, "usage: hopfion_hessian_lanczos <field.bin> <steps>");
    let field = if args[1] == "analytic" {
        let mut f = analytic_field(64, 10.0, false);
        normalize_field(&mut f);
        f
    } else {
        load(&args[1])
    };
    let steps: usize = args[2].parse().expect("steps");
    let n = field.n;
    let count = n * n * n;
    let started = Instant::now();
    // Tangent frame (e1, e2) per site.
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
            let v = field.data[i];
            let [e1, e2] = frames[i];
            let mut h = [0.0_f64; 3];
            for c in 0..3 {
                h[c] = (fp[i][c] - fm[i][c]) / (2.0 * eps) - radial[i] * u[i][0] * e1[c] - radial[i] * u[i][1] * e2[c];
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
    // Deterministic start vector.
    let mut v: Vec<[f64; 2]> = (0..count)
        .map(|i| {
            let x = i as f64;
            [ (x * 0.0013).sin() + (x * 0.0007).cos(), (x * 0.0019).cos() - (x * 0.0011).sin() ]
        })
        .collect();
    let nv = norm(&v);
    for a in v.iter_mut() { a[0] /= nv; a[1] /= nv; }
    let mut alphas: Vec<f64> = Vec::new();
    let mut betas: Vec<f64> = Vec::new();
    let mut previous: Vec<[f64; 2]> = vec![[0.0; 2]; count];
    let mut basis: Vec<Vec<[f64; 2]>> = Vec::new();
    let mut beta_prev = 0.0_f64;
    for _ in 0..steps {
        let mut w = apply(&v);
        let alpha = dot(&w, &v);
        alphas.push(alpha);
        for i in 0..count {
            for c in 0..2 {
                w[i][c] -= alpha * v[i][c] + beta_prev * previous[i][c];
            }
        }
        // Full reorthogonalization against every stored direction (twice).
        for _ in 0..2 {
            for b in &basis {
                let coefficient = dot(&w, b);
                for i in 0..count {
                    w[i][0] -= coefficient * b[i][0];
                    w[i][1] -= coefficient * b[i][1];
                }
            }
        }
        let beta = norm(&w);
        betas.push(beta);
        if beta < 1e-12 { break; }
        basis.push(v.clone());
        previous = v.clone();
        for i in 0..count {
            v[i][0] = w[i][0] / beta;
            v[i][1] = w[i][1] / beta;
        }
        beta_prev = beta;
    }
    let m = alphas.len();
    let mut tri = vec![vec![0.0_f64; m]; m];
    for i in 0..m {
        tri[i][i] = alphas[i];
        if i + 1 < m {
            tri[i][i + 1] = betas[i];
            tri[i + 1][i] = betas[i];
        }
    }
    let mut eig = symmetric_eigenvalues(&tri);
    eig.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let negatives = eig.iter().filter(|v| **v < 0.0).count();
    println!(
        "field={} n={n} steps={m} min_eig={:.9} second={:.9} negatives={negatives} elapsed_s={:.1}",
        args[1],
        eig.first().copied().unwrap_or(f64::NAN),
        eig.get(1).copied().unwrap_or(f64::NAN),
        started.elapsed().as_secs_f64()
    );
    let head: Vec<String> = eig.iter().take(10).map(|v| format!("{v:.6}")).collect();
    println!("lowest10={head:?}");
}
