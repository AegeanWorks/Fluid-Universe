//! Structural obstruction: Z3-symmetric (circulant) mass matrices fit the
//! masses but predict zero mixing.
//!
//! With sqrt(m_k) = a (1 + sqrt2 rho cos(d + 2 pi k/3)), the mass matrix
//! N = M^2 is a Hermitian circulant with eigenvalues m_k. Every circulant is
//! diagonalised by the same Fourier basis F, so V = F_u^dag F_d is a
//! permutation: |V| = 1 on the diagonal and 0 off it, for any parameters.
//! This example verifies that numerically, then estimates how much Z3 breaking
//! an off-diagonal perturbation needs to reproduce the measured CKM entries.

use std::f64::consts::PI;

type C = (f64, f64);

fn cmul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn fourier() -> [[C; 3]; 3] {
    let mut f = [[(0.0, 0.0); 3]; 3];
    for j in 0..3 {
        for k in 0..3 {
            let th = 2.0 * PI * (j * k) as f64 / 3.0;
            f[j][k] = (th.cos() / 3.0_f64.sqrt(), th.sin() / 3.0_f64.sqrt());
        }
    }
    f
}

fn circulant(a: f64, rho: f64, delta: f64) -> [[C; 3]; 3] {
    let c = a * rho / 2.0_f64.sqrt();
    let (sd, cd) = (delta.sin(), delta.cos());
    let mut m = [[(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        m[i][i] = (a, 0.0);
        let j = (i + 1) % 3; // P: (P v)_i = v_{i+1}
        m[i][j] = (c * cd, c * sd);
        let j2 = (i + 2) % 3; // P^dag
        m[i][j2] = (c * cd, -c * sd);
    }
    m
}

fn matmul(x: [[C; 3]; 3], y: [[C; 3]; 3]) -> [[C; 3]; 3] {
    let mut z = [[(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                let p = cmul(x[i][k], y[k][j]);
                z[i][j].0 += p.0;
                z[i][j].1 += p.1;
            }
        }
    }
    z
}

/// (F^dag E F)_{ij} for E with unit entries at (i,j) and (j,i).
fn g_factor(f: &[[C; 3]; 3], i: usize, j: usize) -> f64 {
    let mut g = (0.0, 0.0);
    for p in 0..3 {
        for q in 0..3 {
            if !((p == i && q == j) || (p == j && q == i)) {
                continue;
            }
            let (fr, fi) = f[p][i];
            let (gr, gi) = f[q][j];
            let z = cmul((fr, -fi), (gr, gi));
            g.0 += z.0;
            g.1 += z.1;
        }
    }
    (g.0 * g.0 + g.1 * g.1).sqrt()
}

fn main() {
    let f = fourier();
    let sectors: [(&str, [f64; 3], f64, f64); 3] = [
        ("lepton", [0.00051099895, 0.1056583755, 1.776932], 1.0, 2.0 / 9.0),
        ("down", [0.00267, 0.05316, 2.839], 1.25, 0.1),
        ("up", [0.00123, 0.620, 168.26], 5.0 / 3.0, 2.0 / 39.0),
    ];
    println!("# circulant mass matrices N = M^2: eigenvalues and basis residual");
    for (name, masses, rho2, delta) in sectors {
        let mean = masses.iter().map(|v| v.sqrt()).sum::<f64>() / 3.0;
        let rho = rho2.sqrt();
        let m = circulant(mean, rho, -delta);
        let n = matmul(m, m);
        // Eigenvalues of N must be the (descending) masses.
        let lam: Vec<f64> = (0..3)
            .map(|k| (mean * (1.0 + 2.0_f64.sqrt() * rho * (-delta + 2.0 * PI * k as f64 / 3.0).cos())).powi(2))
            .collect();
        let mut worst = 0.0_f64;
        for i in 0..3 {
            for k in 0..3 {
                let mut re = 0.0;
                let mut im = 0.0;
                for j in 0..3 {
                    let z = cmul(n[i][j], f[j][k]);
                    re += z.0;
                    im += z.1;
                }
                let (lr, li) = f[i][k];
                worst = worst.max(((re - lr * lam[k]).powi(2) + (im - li * lam[k]).powi(2)).sqrt());
            }
        }
        println!(
            "{name:6} eigenvalues=[{:.6e} {:.6e} {:.6e}] residual={worst:.2e}",
            lam[0], lam[1], lam[2]
        );
    }
    // V = F_u^dag F_d with the same F -> identity.
    let mut worst_v = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let mut re = 0.0;
            let mut im = 0.0;
            for k in 0..3 {
                let (ar, ai) = f[k][i];
                let (br, bi) = f[k][j];
                re += ar * br + ai * bi;
                im += ar * bi - ai * br;
            }
            let want = if i == j { 1.0 } else { 0.0 };
            worst_v = worst_v.max((re - want).abs().max(im.abs()));
        }
    }
    println!("mixing_offdiagonal_max={worst_v:.2e} -> |V| = identity for any parameters");
    println!(
        "PDG contrast: |V_us|={:.4} |V_cb|={:.4} |V_ub|={:.5}",
        0.2243, 0.0422, 0.00394
    );

    // Required Z3 breaking in the up-type mass matrix:
    // sin(theta_ij) ~ |G_ij| eps / |m_i - m_j|, G = F^dag E F.
    let up = [168.26_f64, 0.620, 0.00123]; // descending: t, c, u
    for (name, theta, i, j) in [
        ("V_us", 0.2243, 1usize, 2usize), // c-u
        ("V_cb", 0.0422, 0usize, 1usize), // t-c
        ("V_ub", 0.00394, 0usize, 2usize), // t-u
    ] {
        let factor = g_factor(&f, i, j);
        let dm = (up[i] - up[j]).abs();
        let eps = theta * dm / factor;
        println!(
            "{name}: |G_ij|={factor:.4} |dm|={dm:.4e} GeV required_eps={eps:.4e} GeV eps/m_t={:.3e}",
            eps / up[0]
        );
    }
}
