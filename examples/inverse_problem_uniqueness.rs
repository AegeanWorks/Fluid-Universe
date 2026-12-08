//! The inverse problem: is the action unique given the six numbers?
//!
//! Field content and symmetries fixed: three complex fields Phi_n with a U(1)^3
//! symmetry (each rotates independently), the most general renormalisable
//! potential being
//!   V = sum_n [ m_n^2 |Phi_n|^2 + lambda_n |Phi_n|^4 ]
//!       + sum_{n<m} lambda_nm |Phi_n|^2 |Phi_m|^2 .
//! It has nine real parameters (three masses, three quartics, three cross terms).
//! The ground state is Phi_n = r_n e^{i theta_n}; stationarity in the moduli gives
//!   m_n^2 + 2 lambda_n r_n^2 + sum_{m != n} lambda_nm r_m^2 = 0,
//! three equations. The phases do not appear: they are exact Goldstone
//! directions of the broken U(1)^3.
//!
//! Parts: (1) solve m^2 for a chosen lambda set at the observed moduli and verify
//! stationarity; (2) the 6x6 Hessian and its nullity; (3) the Jacobian rank of the
//! stationarity map and a two-parameter-set demonstration that the action is not
//! unique; (4) the same six numbers from a different action.

use std::f64::consts::PI;

fn v(x: &[f64], m2: &[f64; 3], lam: &[f64; 3], cross: &[f64; 3]) -> f64 {
    let mut t = 0.0;
    for n in 0..3 {
        let r2 = x[2 * n] * x[2 * n] + x[2 * n + 1] * x[2 * n + 1];
        t += m2[n] * r2 + lam[n] * r2 * r2;
    }
    t + cross[0] * (x[0] * x[0] + x[1] * x[1]) * (x[2] * x[2] + x[3] * x[3])
      + cross[1] * (x[0] * x[0] + x[1] * x[1]) * (x[4] * x[4] + x[5] * x[5])
      + cross[2] * (x[2] * x[2] + x[3] * x[3]) * (x[4] * x[4] + x[5] * x[5])
}

fn jacobi(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _ in 0..100 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..n { for j in i + 1..n { if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; } } }
        if mx < 1e-13 { break; }
        let theta = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
        let (c, s) = (theta.cos(), theta.sin());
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
    }
    (0..n).map(|i| a[i][i]).collect()
}

fn main() {
    // observed moduli |c|/a = sqrt((n^2+1)/(4n)), from Q(n) = 1/3 + 2|c|^2/(3a^2)
    let r: [f64; 3] = [(2.0_f64 / 4.0).sqrt(), (5.0_f64 / 8.0).sqrt(), (10.0_f64 / 12.0).sqrt()];
    let r2 = [r[0] * r[0], r[1] * r[1], r[2] * r[2]];
    println!("# observed moduli r = {:?}, r^2 = {:?}", r, r2);

    // choose a lambda set; solve the masses from stationarity
    let lam = [1.0_f64, 1.0, 1.0];
    let cross = [0.1_f64, 0.1, 0.1];
    let solve_m2 = |lam: &[f64; 3], cross: &[f64; 3]| -> [f64; 3] {
        [0, 1, 2].map(|n| {
            let mut s = 2.0 * lam[n] * r2[n];
            for m in 0..3 { if m != n { s += cross[[n.min(m), n.max(m)].iter().sum::<usize>() % 3] * r2[m]; } }
            -s
        })
    };
    // cross terms are indexed (0,1), (0,2), (1,2): build the right ones
    let cross_of = |n: usize, m: usize, cross: &[f64; 3]| -> f64 {
        let (a, b) = if n < m { (n, m) } else { (m, n) };
        match (a, b) { (0, 1) => cross[0], (0, 2) => cross[1], (1, 2) => cross[2], _ => 0.0 }
    };
    let m2: [f64; 3] = [0, 1, 2].map(|n| {
        let mut s = 2.0 * lam[n] * r2[n];
        for m in 0..3 { if m != n { s += cross_of(n, m, &cross) * r2[m]; } }
        -s
    });
    println!("# chosen lambda = {:?}, cross = {:?} -> masses^2 = {:?}", lam, cross, m2);

    let x0 = [r[0], 0.0, r[1], 0.0, r[2], 0.0];
    // stationarity residual: dV/dx at the VEV
    let h = 1.0e-6;
    let mut grad = [0.0_f64; 6];
    for i in 0..6 {
        let mut pp = x0; let mut pm = x0;
        pp[i] += h; pm[i] -= h;
        grad[i] = (v(&pp, &m2, &lam, &cross) - v(&pm, &m2, &lam, &cross)) / (2.0 * h);
    }
    println!("# stationarity residual max|grad V| = {:.2e}", grad.iter().fold(0.0_f64, |a, b| a.max(b.abs())));

    // Hessian at the VEV, analytic: H[2n][2n] = 8 lam_n r_n^2,
    // H[2n][2m] = 4 lambda_nm r_n r_m, and the phase block is identically zero.
    let mut hm = vec![vec![0.0_f64; 6]; 6];
    for n in 0..3 {
        hm[2 * n][2 * n] = 8.0 * lam[n] * r2[n];
        for m in (n + 1)..3 {
            let c = cross_of(n, m, &cross) * 4.0 * r[n] * r[m];
            hm[2 * n][2 * m] = c;
            hm[2 * m][2 * n] = c;
        }
    }
    let mut ev = jacobi(hm);
    ev.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let zeros = ev.iter().filter(|e| e.abs() < 1e-9).count();
    println!("# Hessian eigenvalues {:?}; nullity {zeros} of 6 (the three phase directions)", ev.iter().map(|e| (e * 1000.0).round() / 1000.0).collect::<Vec<_>>());

    // Jacobian rank of the stationarity map in the nine parameters
    // F_n = m_n^2 + 2 lam_n r_n^2 + sum lambda_nm r_m^2 ; dF/dp has rank 3.
    let mut jac = vec![vec![0.0_f64; 9]; 3];
    for n in 0..3 {
        jac[n][n] = 1.0;             // d/d m_n^2
        jac[n][3 + n] = 2.0 * r2[n]; // d/d lam_n
        for m in 0..3 {
            if m == n { continue; }
            let (a, b) = if n < m { (n, m) } else { (m, n) };
            let idx = match (a, b) { (0, 1) => 6, (0, 2) => 7, (1, 2) => 8, _ => 6 };
            jac[n][idx] += r2[m];
        }
    }
    // rank by elimination
    let mut rank = 0usize;
    let mut m = jac.clone();
    for c in 0..9 {
        let mut piv = None;
        for i in rank..3 { if m[i][c].abs() > 1e-12 { piv = Some(i); break; } }
        if let Some(p) = piv {
            m.swap(rank, p);
            let d = m[rank][c];
            for j in c..9 { m[rank][j] /= d; }
            for i in 0..3 {
                if i != rank {
                    let f = m[i][c];
                    if f != 0.0 { for j in c..9 { m[i][j] -= f * m[rank][j]; } }
                }
            }
            rank += 1;
        }
    }
    println!("# stationarity Jacobian: 9 parameters, rank {rank}, nullity {} -> an {}-parameter family of actions", 9 - rank, 9 - rank);

    // a second action with different lambdas, same VEVs
    let lam2 = [2.0_f64, 0.5, 1.5];
    let cross2 = [0.2_f64, 0.05, 0.3];
    let m2b: [f64; 3] = [0, 1, 2].map(|n| {
        let mut s = 2.0 * lam2[n] * r2[n];
        for m in 0..3 { if m != n { s += cross_of(n, m, &cross2) * r2[m]; } }
        -s
    });
    let mut grad2 = [0.0_f64; 6];
    for i in 0..6 {
        let mut pp = x0; let mut pm = x0;
        pp[i] += h; pm[i] -= h;
        grad2[i] = (v(&pp, &m2b, &lam2, &cross2) - v(&pm, &m2b, &lam2, &cross2)) / (2.0 * h);
    }
    // the three sector quotients follow from each VEV: Q_n = 1/3 + 2 r_n^2/3
    let qn: [f64; 3] = [0, 1, 2].map(|n| 1.0 / 3.0 + 2.0 * r2[n] / 3.0);
    println!("# second action lambda = {:?}, cross = {:?}: residual {:.2e}, same moduli, Q = {:?}",
        lam2, cross2, grad2.iter().fold(0.0_f64, |a, b| a.max(b.abs())), qn);
    println!("# verdict: the six numbers do not determine the action. The potential has 9 parameters and 3");
    println!("#   stationarity equations (rank 3, nullity 6), and the three phases are exact Goldstone");
    println!("#   directions (Hessian nullity 3). Fixing the phases requires explicit breaking terms, one");
    println!("#   parameter per phase; the moduli family remains six-dimensional.");
    let _ = PI;
}
