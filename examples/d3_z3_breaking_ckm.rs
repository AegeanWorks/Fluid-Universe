//! Can a single Z3-breaking entry reproduce the CKM hierarchy?
//!
//! The unbroken flavour sector is circulant (Layer 2c): N0 = F diag(m) F^dag.
//! Add one real off-diagonal entry eps E (E_ab = E_ba = 1) in the generation
//! basis, so H = diag(m) + eps G with G = F^dag E F. Diagonalising H gives the
//! up-type mixing W, and V = W^dag because the other sector stays circulant.
//! For each broken generation pair the scan reports the eps that best matches
//! |V_us|, |V_cb|, |V_ub| and the residuals of that best fit.

use std::f64::consts::PI;

type C = (f64, f64);

fn cmul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn cadd(a: C, b: C) -> C {
    (a.0 + b.0, a.1 + b.1)
}
fn cconj(a: C) -> C {
    (a.0, -a.1)
}
fn cabs(a: C) -> f64 {
    (a.0 * a.0 + a.1 * a.1).sqrt()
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

fn mmul(x: &[[C; 3]; 3], y: &[[C; 3]; 3]) -> [[C; 3]; 3] {
    let mut z = [[(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = (0.0, 0.0);
            for k in 0..3 {
                s = cadd(s, cmul(x[i][k], y[k][j]));
            }
            z[i][j] = s;
        }
    }
    z
}

fn adjoint(x: &[[C; 3]; 3]) -> [[C; 3]; 3] {
    let mut z = [[(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            z[i][j] = cconj(x[j][i]);
        }
    }
    z
}

/// Cyclic Jacobi for a 3x3 Hermitian matrix. Returns (eigenvalues, eigenvectors
/// as columns). The rotation phase handles complex off-diagonals.
fn herm_eig(mut a: [[C; 3]; 3]) -> (Vec<f64>, [[C; 3]; 3]) {
    let mut v = [[(1.0, 0.0), (0.0, 0.0), (0.0, 0.0)], [(0.0, 0.0), (1.0, 0.0), (0.0, 0.0)], [(0.0, 0.0), (0.0, 0.0), (1.0, 0.0)]];
    for _ in 0..200 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0);
        for i in 0..3 {
            for j in (i + 1)..3 {
                let m = cabs(a[i][j]);
                if m > mx {
                    mx = m;
                    p = i;
                    q = j;
                }
            }
        }
        if mx < 1.0e-16 {
            break;
        }
        let apq = a[p][q];
        let phi = apq.1.atan2(apq.0);
        let theta = 0.5 * (2.0 * mx).atan2(a[q][q].0 - a[p][p].0);
        let (c, s) = (theta.cos(), theta.sin());
        let mut u = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 {
            u[i][i] = (1.0, 0.0);
        }
        u[p][p] = (c, 0.0);
        u[q][q] = (c, 0.0);
        u[p][q] = (s * phi.cos(), s * phi.sin());
        u[q][p] = (-s * phi.cos(), s * phi.sin());
        let ud = adjoint(&u);
        a = mmul(&mmul(&ud, &a), &u);
        v = mmul(&v, &u);
    }
    (vec![a[0][0].0, a[1][1].0, a[2][2].0], v)
}

fn g_matrix(f: &[[C; 3]; 3], p: usize, q: usize) -> [[C; 3]; 3] {
    let mut e = [[(0.0, 0.0); 3]; 3];
    e[p][q] = (1.0, 0.0);
    e[q][p] = (1.0, 0.0);
    mmul(&mmul(&adjoint(f), &e), f)
}

fn v_of(g: &[[C; 3]; 3], masses: [f64; 3], eps: f64) -> [[f64; 3]; 3] {
    let mut h = [[(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            h[i][j] = cadd(h[i][j], (g[i][j].0 * eps, g[i][j].1 * eps));
        }
        h[i][i].0 += masses[i];
    }
    let (vals, vecs) = herm_eig(h);
    let mut order = [0usize, 1, 2];
    order.sort_by(|&x, &y| vals[y].partial_cmp(&vals[x]).unwrap());
    let mut v = [[0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            v[i][j] = cabs(vecs[j][order[i]]);
        }
    }
    v
}

fn main() {
    let f = fourier();
    let measured = [0.2243_f64, 0.0422, 0.00394]; // us, cb, ub
    let sectors: [(&str, [f64; 3]); 2] = [
        ("up", [168.26, 0.620, 0.00123]),
        ("down", [2.839, 0.05316, 0.00267]),
    ];
    println!("# single Z3-breaking entry: best fit to |V_us|, |V_cb|, |V_ub|");
    // Sanity: eps = 0 must give the identity, and V must be unitary.
    {
        let g = g_matrix(&f, 0, 1);
        let v0 = v_of(&g, [168.26, 0.620, 0.00123], 0.0);
        let mut off = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                if i != j {
                    off = off.max(v0[i][j]);
                }
            }
        }
        let vb = v_of(&g, [168.26, 0.620, 0.00123], 0.03948);
        let mut uni = 0.0_f64;
        for i in 0..3 {
            let s: f64 = (0..3).map(|j| vb[i][j] * vb[i][j]).sum();
            uni = uni.max((s - 1.0).abs());
        }
        println!("check eps=0 offdiagonal_max={off:.2e} unitarity_error={uni:.2e}");
    }
    let mut best_global = f64::INFINITY;
    let mut best_label = String::new();
    for (name, masses) in sectors {
        for (p, q) in [(0usize, 1usize), (1usize, 2usize), (0usize, 2usize)] {
            let g = g_matrix(&f, p, q);
            let mut h0 = [[(0.0, 0.0); 3]; 3];
            for i in 0..3 {
                h0[i][i] = (masses[i], 0.0);
            }
            let mut best = (f64::INFINITY, 0.0, [0.0; 3]);
            // Scan eps on a log grid from 1e-5 to 1e3 GeV in the broken-sector units.
            let mut e = 1.0e-5_f64 * masses[0];
            while e < 1.0e3 * masses[0] {
                let mut h = h0;
                for i in 0..3 {
                    for j in 0..3 {
                        h[i][j] = cadd(h[i][j], (g[i][j].0 * e, g[i][j].1 * e));
                    }
                }
                let (mut vals, vecs) = herm_eig(h);
                // Keep mass ordering: descending.
                let mut order = [0usize, 1, 2];
                order.sort_by(|&x, &y| vals[y].partial_cmp(&vals[x]).unwrap());
                // V = W^dag, so |V_ij| = |W_ji|.
                let mut v = [[0.0_f64; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        v[i][j] = cabs(vecs[j][order[i]]);
                    }
                }
                // Mass order is t,c,u (descending), so the CKM entries are
                // V_us = v[c][u] = v[1][2], V_cb = v[t][c] = v[0][1],
                // V_ub = v[t][u] = v[0][2].
                let pred = [v[1][2], v[0][1], v[0][2]];
                let s: f64 = (0..3).map(|k| (pred[k] - measured[k]).powi(2)).sum();
                if s < best.0 {
                    best = (s, e, pred);
                }
                vals.clear();
                e *= 1.08;
            }
            let label = format!("{name}/pair({p},{q})");
            println!(
                "{label:16} best_eps={:.3e} residual={:.3e} pred=[{:.4} {:.4} {:.5}]",
                best.1, best.0.sqrt(), best.2[0], best.2[1], best.2[2]
            );
            if best.0 < best_global {
                best_global = best.0;
                best_label = label;
            }
        }
    }
    println!("measured        [{:.4} {:.4} {:.5}]", measured[0], measured[1], measured[2]);
    // One parameter cannot fit three numbers: show the two single-target fits.
    {
        let g = g_matrix(&f, 0, 1);
        let masses = [168.26, 0.620, 0.00123];
        for (target, want) in [("V_us", 0.2243_f64), ("V_cb", 0.0422), ("V_ub", 0.00394)] {
            let mut best = (f64::INFINITY, 0.0, [[0.0_f64; 3]; 3]);
            let mut e = 1.0e-6_f64;
            while e < 1.0e3 {
                let v = v_of(&g, masses, e);
                // V_us = v[0][1], V_cb = v[1][2], V_ub = v[0][2] for descending masses
                let got = match target {
                    "V_us" => v[1][2],
                    "V_cb" => v[0][1],
                    _ => v[0][2],
                };
                if (got - want).abs() < best.0 {
                    best = ((got - want).abs(), e, v);
                }
                e *= 1.05;
            }
            println!(
                "fit {target}: eps={:.3e} -> |V_us|={:.3e} |V_cb|={:.3e} |V_ub|={:.3e}",
                best.1, best.2[1][2], best.2[0][1], best.2[0][2]
            );
        }
    }
    println!("best={best_label} rms_residual={:.3e}", best_global.sqrt());
}
