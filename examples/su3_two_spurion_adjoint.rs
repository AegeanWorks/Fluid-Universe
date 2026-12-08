//! SU(3)_F with two spurions: adjoint Phi and 3bar chi.
//!
//! Generations are in the 3. The mass matrix can be built from the adjoint
//! spurion (a polynomial, aI + b Phi + c Phi^2) and from the 3bar spurion through
//! the antisymmetric matrix A_ij = eps_ijk chi^k, with an extra i for
//! Hermiticity:
//!   M = a I + b Phi + c Phi^2 + i e A.
//! The last term is not a function of Phi, so the spectrum is no longer a
//! quadratic function of an equally spaced set and may reach the Koide region.
//! This example scans the six shape parameters (Phi's two eigenvalues, a, b, c,
//! e with |chi| fixed) and reports the reachable (Q, delta) region and the
//! closest approach to the three required shapes.

use std::f64::consts::PI;

type C = (f64, f64);

fn mul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn add(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn conj(a: C) -> C { (a.0, -a.1) }
fn abs(a: C) -> f64 { (a.0 * a.0 + a.1 * a.1).sqrt() }

fn herm_eig(mut a: [[C; 3]; 3]) -> Vec<f64> {
    for _ in 0..100 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..3 {
            for j in (i + 1)..3 {
                if abs(a[i][j]) > mx { mx = abs(a[i][j]); p = i; q = j; }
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
        for i in 0..3 { for j in 0..3 { ud[i][j] = conj(u[j][i]); } }
        let mut t = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { for j in 0..3 {
            let mut z = (0.0, 0.0);
            for k in 0..3 { z = add(z, mul(ud[i][k], a[k][j])); }
            t[i][j] = z;
        } }
        for i in 0..3 { for j in 0..3 {
            let mut z = (0.0, 0.0);
            for k in 0..3 { z = add(z, mul(t[i][k], u[k][j])); }
            a[i][j] = z;
        } }
    }
    vec![a[0][0].0, a[1][1].0, a[2][2].0]
}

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
    let mut best = [(f64::INFINITY, 0.0_f64, 0.0_f64); 3];
    let mut bestp = [[0.0_f64; 6]; 3];
    let mut qmin = f64::INFINITY;
    let mut qmax = f64::NEG_INFINITY;
    let mut dmax = 0.0_f64;
    let mut state = 0x2545F4914F6CDD1D_u64;
    let mut count = 0usize;
    for _ in 0..200_000 {
        let mut r = [0.0_f64; 6];
        for j in 0..6 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            r[j] = -2.0 + 4.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let (l1, l2, a, b, c, e) = (r[0], r[1], r[2], r[3], r[4], r[5]);
        let l3 = -l1 - l2;
        // A from chi = (0,0,1): A_01 = -1, A_10 = 1
        let mut m = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let lam_i = [l1, l2, l3][i];
                let lam_j = [l1, l2, l3][j];
                let mut z = if i == j { a + b * lam_i + c * lam_i * lam_i } else { 0.0 };
                // Phi^2 off-diagonal is zero in the diagonal basis
                let _ = lam_j;
                // i e A
                let aij = if i == 0 && j == 1 { -1.0 } else if i == 1 && j == 0 { 1.0 } else { 0.0 };
                z += 0.0;
                m[i][j] = (z, e * aij);
            }
        }
        let lam = herm_eig(m);
        if let Some((q, d)) = shape([lam[0], lam[1], lam[2]]) {
            count += 1;
            qmin = qmin.min(q);
            qmax = qmax.max(q);
            dmax = dmax.max(d);
            for t in 0..3 {
                let (tq, td, _) = targets[t];
                let err = (q - tq).powi(2) + (d - td).powi(2);
                if err < best[t].0 { best[t] = (err, q, d); bestp[t] = [l1, l2, a, b, c, e]; }
            }
        }
    }
    // Local refinement around each best point.
    for t in 0..3 {
        let mut p = bestp[t];
        let mut step = 0.2_f64;
        let mut cur = best[t].0;
        let (tq, td, _) = (targets[t].0, targets[t].1, targets[t].2);
        for _ in 0..200_000 {
            let mut q6 = [0.0_f64; 6];
            for j in 0..6 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                q6[j] = p[j] + step * (((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5);
            }
            let (l1, l2, a, b, c, e) = (q6[0], q6[1], q6[2], q6[3], q6[4], q6[5]);
            let l3 = -l1 - l2;
            let mut m = [[(0.0, 0.0); 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    let lam_i = [l1, l2, l3][i];
                    let z = if i == j { a + b * lam_i + c * lam_i * lam_i } else { 0.0 };
                    let aij = if i == 0 && j == 1 { -1.0 } else if i == 1 && j == 0 { 1.0 } else { 0.0 };
                    m[i][j] = (z, e * aij);
                }
            }
            let lam = herm_eig(m);
            if let Some((q, d)) = shape([lam[0], lam[1], lam[2]]) {
                let err = (q - tq).powi(2) + (d - td).powi(2);
                if err < cur { cur = err; p = q6; }
            }
            step *= 0.99999;
        }
        best[t] = (cur, 0.0, 0.0);
        bestp[t] = p;
    }
    println!("# valid points: {} ; reachable Q in [{:.4}, {:.4}], max |delta| {:.4}", count, qmin, qmax, dmax);
    for t in 0..3 {
        let (tq, td, name) = targets[t];
        println!("# target {name}: refined distance {:.4}", best[t].0.sqrt());
    }
    println!("# six shape parameters per sector (l1, l2, a, b, c, e) against two observables");
}
