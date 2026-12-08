//! Single-spurion SU(3) family model: what does it predict?
//!
//! In an SU(3) family model the mass matrix of a sector is built from Yukawa
//! couplings to a spurion chi that breaks the family symmetry. With ONE spurion
//! of fixed representation and a single (sector-dependent) Yukawa y_s, each
//! sector's mass matrix is M_s = y_s chi. The eigenvalues scale with y_s, so
//! every scale-invariant shape quantity - the Koide quotient Q, the Koide phase
//! delta, the amplitude rho^2 - is the same for all three sectors.
//!
//! The data require Q = 2/3, 3/4, 8/9 and delta = 2/9, 1/10, 2/39, i.e. three
//! different shapes. This example verifies the invariance numerically and
//! records the mismatch.

use std::f64::consts::PI;

type C = (f64, f64);

fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn cconj(a: C) -> C { (a.0, -a.1) }
fn cabs(a: C) -> f64 { (a.0 * a.0 + a.1 * a.1).sqrt() }

fn herm_eig(mut a: [[C; 3]; 3]) -> Vec<f64> {
    // Jacobi for a 3x3 Hermitian matrix; returns the eigenvalues.
    for _ in 0..200 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..3 {
            for j in (i + 1)..3 {
                let m = cabs(a[i][j]);
                if m > mx { mx = m; p = i; q = j; }
            }
        }
        if mx < 1e-15 { break; }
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
        for i in 0..3 { for j in 0..3 { ud[i][j] = cconj(u[j][i]); } }
        let mut tmp = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let mut s2 = (0.0, 0.0);
                for k in 0..3 { s2 = cadd(s2, cmul(ud[i][k], a[k][j])); }
                tmp[i][j] = s2;
            }
        }
        let mut out = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let mut s2 = (0.0, 0.0);
                for k in 0..3 { s2 = cadd(s2, cmul(tmp[i][k], u[k][j])); }
                out[i][j] = s2;
            }
        }
        a = out;
    }
    (0..3).map(|i| a[i][i].0).collect()
}

fn koide(m: [f64; 3]) -> (f64, f64) {
    let s: f64 = m.iter().sum();
    let r: f64 = m.iter().map(|v| v.sqrt()).sum();
    let q = s / (r * r);
    let mut x = m;
    x.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let y: Vec<f64> = x.iter().map(|v| v.sqrt()).collect();
    let mean = (y[0] + y[1] + y[2]) / 3.0;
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
    (q, d.abs())
}

fn main() {
    // A deterministic Hermitian spurion VEV.
    let chi: [[C; 3]; 3] = [
        [(0.7, 0.0), (0.2, -0.3), (0.1, 0.15)],
        [(0.2, 0.3), (0.9, 0.0), (0.25, -0.1)],
        [(0.1, -0.15), (0.25, 0.1), (0.4, 0.0)],
    ];
    let lam = herm_eig(chi);
    println!("# spurion eigenvalues {:?}", lam);
    println!("# sector  Yukawa  Q        delta");
    let ys = [1.0_f64, 0.5, 0.1];
    let mut first: Option<(f64, f64)> = None;
    for (s, y) in ys.iter().enumerate() {
        // masses = (y * lambda)^2
        let m = [ (y * lam[0]).powi(2), (y * lam[1]).powi(2), (y * lam[2]).powi(2) ];
        let (q, d) = koide(m);
        println!("  {s}  {y:.2}  {q:.9}  {d:.9}");
        if first.is_none() { first = Some((q, d)); }
    }
    let (q0, d0) = first.unwrap();
    // Deviation of the shared shape from the three required shapes.
    let tq = [2.0 / 3.0, 3.0 / 4.0, 8.0 / 9.0];
    let td = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut worst_q = 0.0_f64;
    let mut worst_d = 0.0_f64;
    for s in 0..3 {
        worst_q = worst_q.max((q0 - tq[s]).abs());
        worst_d = worst_d.max((d0 - td[s]).abs());
    }
    println!("# shared shape Q={:.6} delta={:.6}; worst deviation from the three required shapes: Q {:.4}, delta {:.4}",
        q0, d0, worst_q, worst_d);
    println!("# a single spurion predicts one shape for all sectors, but Q must differ by {:.4} and delta by {:.4}",
        tq[2] - tq[0], td[0] - td[2]);
}
