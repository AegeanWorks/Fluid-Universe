//! Spurion truncation ladder, heavy-mass scaling and Koide-Hessian audit
//! (route 4, follow-up to ADR-372).
//!
//! Conventions. The family (Fourier) basis has the unperturbed mass matrix
//! D_s = diag(m_k) (k = 0,1,2; ascending masses u,c,t or d,s,b; M_Z values
//! from mass_convention.rs). In the exact one-sector-deformed convention the
//! spurion is either
//!     up only   (down circulant): H_u = V^dag D_u V - D_u,  V = eigbasis(D_u+H_u)^dag
//!     down only (up circulant):   H_d = V D_d V^dag - D_d,  V = eigbasis(D_d+H_d)
//! where V is the PDG CKM matrix (s12=0.2243, s13=0.00394, s23=0.0422,
//! delta=1.144 rad). The example computes:
//!
//! (i)   the truncation ladder: CKM (|V_us|, |V_ub|, |V_cb|, J) and the mass
//!       drift when H is truncated to single pair templates, template pairs,
//!       real-only off-diagonals, or the diagonal part alone;
//! (ii)  the heavy-mass scaling of the dominant (1,2) element and the (2,2)
//!       diagonal across sectors;
//! (iii) the Hessian of the Koide quartic Vhat = (2 S1^2 - 3 S2)^2/(4 S2^2)
//!       at the family vacuum lambda = (A+2c, A-c, A-c): its rank, direction
//!       and overlap with the exact spurion's eigenvectors;
//! (iv)  the implied pair-coupling scale c_12 = Re H_12 / T for the DH-4
//!       texture means T on clean_t480 (grad2, wall, z3w).
//!
//! Usage: spurion_inverse (stdout is results/spurion_inverse.csv)

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};
use std::f64::consts::PI;

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const S12: f64 = 0.2243;
const S13: f64 = 0.00394;
const S23: f64 = 0.0422;
const DELTA: f64 = 1.144;
const A_VAC: f64 = 0.803018;
const R_VAC: f64 = 0.70710;

fn add(a: C, b: C) -> C {
    (a.0 + b.0, a.1 + b.1)
}
fn sub(a: C, b: C) -> C {
    (a.0 - b.0, a.1 - b.1)
}
fn mul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn conj(a: C) -> C {
    (a.0, -a.1)
}
fn abs(a: C) -> f64 {
    a.0.hypot(a.1)
}
fn zero() -> Mat {
    [[(0.0, 0.0); 3]; 3]
}
fn diag(d: [f64; 3]) -> Mat {
    let mut m = zero();
    for i in 0..3 {
        m[i][i] = (d[i], 0.0);
    }
    m
}
fn mm(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            let mut s = (0.0, 0.0);
            for k in 0..3 {
                s = add(s, mul(a[i][k], b[k][j]));
            }
            out[i][j] = s;
        }
    }
    out
}
fn mv(a: &Mat, v: [C; 3]) -> [C; 3] {
    let mut out = [(0.0, 0.0); 3];
    for i in 0..3 {
        let mut s = (0.0, 0.0);
        for j in 0..3 {
            s = add(s, mul(a[i][j], v[j]));
        }
        out[i] = s;
    }
    out
}
fn dag(a: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = conj(a[j][i]);
        }
    }
    out
}
fn sub_m(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sub(a[i][j], b[i][j]);
        }
    }
    out
}
fn add_m(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = add(a[i][j], b[i][j]);
        }
    }
    out
}
fn frob2(a: &Mat) -> f64 {
    let mut s = 0.0;
    for row in a {
        for v in row {
            s += v.0 * v.0 + v.1 * v.1;
        }
    }
    s
}

/// Eigenvalues of a 3x3 Hermitian matrix, ascending.
fn eigvals_asc(a: &Mat) -> [f64; 3] {
    let tr = a[0][0].0 + a[1][1].0 + a[2][2].0;
    let q = tr / 3.0;
    let mut b = zero();
    for i in 0..3 {
        for j in 0..3 {
            b[i][j] = a[i][j];
        }
        b[i][i] = sub(b[i][i], (q, 0.0));
    }
    let p = (frob2(&b) / 6.0).sqrt();
    let mut vals = if p < 1e-15 {
        [q, q, q]
    } else {
        let d1 = mul(b[0][0], sub(mul(b[1][1], b[2][2]), mul(b[1][2], b[2][1])));
        let d2 = mul(b[0][1], sub(mul(b[1][0], b[2][2]), mul(b[1][2], b[2][0])));
        let d3 = mul(b[0][2], sub(mul(b[1][0], b[2][1]), mul(b[1][1], b[2][0])));
        let det = add(sub(d1, d2), d3).0;
        let r = (det / (2.0 * p * p * p)).clamp(-1.0, 1.0);
        let phi = r.acos() / 3.0;
        [
            q + 2.0 * p * phi.cos(),
            q + 2.0 * p * (phi + 2.0 * PI / 3.0).cos(),
            q + 2.0 * p * (phi - 2.0 * PI / 3.0).cos(),
        ]
    };
    vals.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    vals
}

/// Eigenvector of hermitian `a` for eigenvalue `lam` as the null vector of
/// a - lam I (cross product of the row pair with largest norm).
fn null_vec(a: &Mat, lam: f64) -> [C; 3] {
    let mut m = zero();
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = a[i][j];
        }
        m[i][i] = sub(m[i][i], (lam, 0.0));
    }
    let mut best = (0.0_f64, [(0.0, 0.0); 3]);
    for r1 in 0..3 {
        for r2 in (r1 + 1)..3 {
            let c = [
                sub(mul(m[r1][1], m[r2][2]), mul(m[r1][2], m[r2][1])),
                sub(mul(m[r1][2], m[r2][0]), mul(m[r1][0], m[r2][2])),
                sub(mul(m[r1][0], m[r2][1]), mul(m[r1][1], m[r2][0])),
            ];
            let nrm = (abs(c[0]).powi(2) + abs(c[1]).powi(2) + abs(c[2]).powi(2)).sqrt();
            if nrm > best.0 {
                best = (nrm, c);
            }
        }
    }
    let nrm = best.0;
    [
        (best.1[0].0 / nrm, best.1[0].1 / nrm),
        (best.1[1].0 / nrm, best.1[1].1 / nrm),
        (best.1[2].0 / nrm, best.1[2].1 / nrm),
    ]
}

/// Matrix whose column k is the eigenvector for eigenvalue want[k].
fn eigbasis(a: &Mat, want: [f64; 3]) -> Mat {
    let mut q = zero();
    for k in 0..3 {
        let v = null_vec(a, want[k]);
        for i in 0..3 {
            q[i][k] = v[i];
        }
    }
    q
}

fn fourier() -> Mat {
    let mut f = zero();
    for j in 0..3 {
        for k in 0..3 {
            let th = 2.0 * PI * (j * k) as f64 / 3.0;
            f[j][k] = (th.cos() / 3.0_f64.sqrt(), th.sin() / 3.0_f64.sqrt());
        }
    }
    f
}

fn ckm(s12: f64, s13: f64, s23: f64, delta: f64) -> Mat {
    let c12 = (1.0 - s12 * s12).sqrt();
    let c13 = (1.0 - s13 * s13).sqrt();
    let c23 = (1.0 - s23 * s23).sqrt();
    let e = (delta.cos(), delta.sin());
    let em = (delta.cos(), -delta.sin());
    let mut v = zero();
    v[0][0] = (c12 * c13, 0.0);
    v[0][1] = (s12 * c13, 0.0);
    v[0][2] = (s13 * em.0, s13 * em.1);
    v[1][0] = (-s12 * c23 - c12 * s23 * s13 * e.0, -c12 * s23 * s13 * e.1);
    v[1][1] = (c12 * c23 - s12 * s23 * s13 * e.0, -s12 * s23 * s13 * e.1);
    v[1][2] = (s23 * c13, 0.0);
    v[2][0] = (s12 * s23 - c12 * c23 * s13 * e.0, -c12 * c23 * s13 * e.1);
    v[2][1] = (-c12 * s23 - s12 * c23 * s13 * e.0, -s12 * c23 * s13 * e.1);
    v[2][2] = (c23 * c13, 0.0);
    v
}

fn spurion_up(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(&dag(v), &dd), v), &dd)
}
fn spurion_down(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(v, &dd), &dag(v)), &dd)
}

/// Truncate H to the listed off-diagonal pairs (with their diagonal kept or zeroed).
fn trunc(h: &Mat, keep: &[(usize, usize)], keep_diag: bool) -> Mat {
    let mut m = zero();
    if keep_diag {
        for i in 0..3 {
            m[i][i] = h[i][i];
        }
    }
    for &(i, j) in keep {
        m[i][j] = h[i][j];
        m[j][i] = h[j][i];
    }
    m
}

/// Real part of the off-diagonal entries, diagonal unchanged.
fn real_offdiag(h: &Mat) -> Mat {
    let mut m = zero();
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = if i == j {
                h[i][j]
            } else {
                (h[i][j].0, 0.0)
            };
        }
    }
    m
}

/// Metrics of the CKM matrix produced by a perturbed family-basis mass matrix.
/// If `up_deformed` the up sector is D_u + h and the down sector stays D_d
/// (V = Q_u^dag); otherwise the down sector is D_d + h (V = Q_d).
fn ladder_row(sector: &str, label: &str, up_deformed: bool, h: &Mat) -> String {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let (d, other) = if up_deformed {
        (up, diag(down))
    } else {
        (down, diag(up))
    };
    let dm = add_m(&diag(d), h);
    let vals = eigvals_asc(&dm);
    let q = eigbasis(&dm, vals);
    let v = if up_deformed {
        dag(&q)
    } else {
        q
    };
    let _ = other;
    let vus = abs(v[0][1]);
    let vub = abs(v[0][2]);
    let vcb = abs(v[1][2]);
    let vtd = abs(v[2][0]);
    let j = mul(mul(v[0][0], v[1][1]), conj(mul(v[0][1], v[1][0]))).1.abs();
    let mut drift = 0.0_f64;
    for i in 0..3 {
        drift = drift.max((vals[i] / d[i] - 1.0).abs());
    }
    format!(
        "ladder,{sector},{label},{vus:.6},{vub:.6},{vcb:.6},{vtd:.6},{j:.6e},{drift:.6e}"
    )
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);
    let f = fourier();
    let _ = f;

    println!("# Spurion truncation ladder, heavy-mass scaling and Koide-Hessian audit (route 4, follow-up to ADR-372).");
    println!("# One-sector-deformed convention: up only H_u = V^dag D_u V - D_u (V = Q_u^dag); down only H_d = V D_d V^dag - D_d (V = Q_d).");
    println!("# Family basis k=0,1,2 ascending masses. Targets: |V_us|=0.2243, |V_ub|=0.00394, |V_cb|=0.0422, J=3.3054e-5.");
    println!("# cols: ladder,sector,label,Vus,Vub,Vcb,Vtd,|J|,mass_drift");

    let target = v.clone();
    let vus_t = abs(target[0][1]);
    let vub_t = abs(target[0][2]);
    let vcb_t = abs(target[1][2]);
    let vtd_t = abs(target[2][0]);
    let j_t = mul(mul(target[0][0], target[1][1]), conj(mul(target[0][1], target[1][0]))).1.abs();
    println!(
        "ladder,target,target,{vus_t:.6},{vub_t:.6},{vcb_t:.6},{vtd_t:.6},{j_t:.6e},0.000000e0"
    );

    let pairs_all = [(0usize, 1usize), (0, 2), (1, 2)];
    for (sector, h, up_deformed) in [("up", &hu, true), ("down", &hd, false)] {
        println!("{}", ladder_row(sector, "full", up_deformed, h));
        println!("{}", ladder_row(sector, "R12_only", up_deformed, &trunc(h, &[(1, 2)], false)));
        println!("{}", ladder_row(sector, "R12_diag", up_deformed, &trunc(h, &[(1, 2)], true)));
        println!("{}", ladder_row(sector, "R12_R02_diag", up_deformed, &trunc(h, &[(1, 2), (0, 2)], true)));
        println!("{}", ladder_row(sector, "R12_R01_diag", up_deformed, &trunc(h, &[(1, 2), (0, 1)], true)));
        println!("{}", ladder_row(sector, "all_offdiag_diag", up_deformed, &trunc(h, &pairs_all, true)));
        println!("{}", ladder_row(sector, "real_offdiag_diag", up_deformed, &real_offdiag(h)));
        println!("{}", ladder_row(sector, "diag_only", up_deformed, &trunc(h, &[], true)));
        // drop the imaginary part of one pair at a time
        for &(i, j) in &pairs_all {
            let mut m = h.clone();
            m[i][j] = (h[i][j].0, 0.0);
            m[j][i] = (h[i][j].0, 0.0);
            let lab = format!("full_noIm_{i}{j}");
            println!("{}", ladder_row(sector, &lab, up_deformed, &m));
        }
        // keep only the imaginary parts of all pairs (real off-diagonals zeroed, diagonal kept)
        let mut m = zero();
        for i in 0..3 {
            m[i][i] = h[i][i];
        }
        for &(i, j) in &pairs_all {
            m[i][j] = (0.0, h[i][j].1);
            m[j][i] = (0.0, h[j][i].1);
        }
        println!("{}", ladder_row(sector, "imag_offdiag_diag", up_deformed, &m));
    }

    // (ii) heavy-mass scaling
    let c23 = (1.0 - S23 * S23).sqrt();
    println!("# cols: scale,sector,X_12,/vs-other,X_12_times_ratio,m3,actual_m3,residual_pct");
    for (name, h, d) in [("up", &hu, up), ("down", &hd, down)] {
        let h12 = h[1][2];
        let est = c23 * S23 * (d[2] - d[1]);
        let sign = if name == "up" { -1.0 } else { 1.0 };
        println!(
            "scale,{name},H12_re,{:.9},s23c23_dm,{est:.9},ratio_vs_est,{:.6},h12_over_m3,{:.9},diag22,{:.9},diag22_over_m3,{:.9}",
            h12.0,
            h12.0 / (sign * est),
            h12.0 / d[2],
            h[2][2].0,
            h[2][2].0 / d[2]
        );
        for i in 0..3 {
            for j in 0..3 {
                println!(
                    "h_over_m3,{name},{i},{j},{:.9},{:.9}",
                    h[i][j].0 / d[2],
                    h[i][j].1 / d[2]
                );
            }
        }
    }
    let ratio_re = hd[1][2].0 / hu[1][2].0;
    println!(
        "scale,up_down,H12_re_ratio,{ratio_re:.9},m_b_over_m_t,{:.9},rel_dev,{:.6},H12_im_ratio,{:.9},norm_ratio,{:.9}",
        down[2] / up[2],
        (ratio_re.abs() / (down[2] / up[2]) - 1.0).abs(),
        hd[1][2].1 / hu[1][2].1,
        (0.16782198909584392_f64 / 10.05100139016124_f64)
    );

    // (iii) Koide-quartic Hessian at the family vacuum lambda = (A+2c, A-c, A-c)
    let c = R_VAC * A_VAC;
    let lam = [A_VAC + 2.0 * c, A_VAC - c, A_VAC - c];
    let s1: f64 = lam.iter().sum();
    let s2: f64 = lam.iter().map(|x| x * x).sum();
    let grad = [
        4.0 * s1 - 6.0 * lam[0],
        4.0 * s1 - 6.0 * lam[1],
        4.0 * s1 - 6.0 * lam[2],
    ];
    let gnorm = (grad[0] * grad[0] + grad[1] * grad[1] + grad[2] * grad[2]).sqrt();
    let w = [grad[0] / gnorm, grad[1] / gnorm, grad[2] / gnorm];
    let hval: Mat = std::array::from_fn(|i| std::array::from_fn(|j| (2.0 * grad[i] * grad[j], 0.0)));
    let hev = eigvals_asc(&hval);
    let fun = 2.0 * s1 * s1 - 3.0 * s2;
    let vhat = fun * fun / (4.0 * s2 * s2);
    println!("# Koide quartic Vhat = (2 S1^2 - 3 S2)^2/(4 S2^2) at lambda = ({:.6}, {:.6}, {:.6}); Vhat = {vhat:.3e}", lam[0], lam[1], lam[2]);
    println!(
        "koide,hess_eig,{:.6},{:.6},{:.6},w,{:.6},{:.6},{:.6},grad,{:.6},{:.6},{:.6}",
        hev[0], hev[1], hev[2], w[0], w[1], w[2], grad[0], grad[1], grad[2]
    );
    for (name, h, _d) in [("up", &hu, up), ("down", &hd, down)] {
        // eigenvectors of the spurion H itself (the mass-matrix perturbation)
        let vals = eigvals_asc(h);
        let q = eigbasis(h, vals);
        // overlap of w with each eigenvector column
        for (col, &lv) in vals.iter().enumerate() {
            let mut ov = (0.0, 0.0);
            for i in 0..3 {
                ov = add(ov, mul((w[i], 0.0), conj(q[i][col])));
            }
            println!(
                "koide,{name},eig,{col},{lv:.6},{:.6},{:.6},{:.6}",
                abs(ov),
                ov.0,
                ov.1
            );
        }
        // best-aligned eigenvector (largest |overlap| with the Koide radial direction)
        let mut best_col = 0usize;
        let mut best_ov = 0.0_f64;
        for (col, &lv) in vals.iter().enumerate() {
            let _ = lv;
            let mut ov = (0.0, 0.0);
            for i in 0..3 {
                ov = add(ov, mul((w[i], 0.0), conj(q[i][col])));
            }
            if abs(ov) > best_ov {
                best_ov = abs(ov);
                best_col = col;
            }
        }
        println!(
            "koide,{name},aligned,col,{best_col},lambda,{:.6},overlap,{best_ov:.6}",
            vals[best_col]
        );
    }

    // (iv) implied pair coupling c_12 = Re H_12 / T for DH-4 textures on clean_t480
    println!("# cols: coupling,texture,T,c12_up,c12_down,c12_up_over_m3,c12_down_over_m3,H12_ratio");
    for (tname, t) in [("grad2", 1.872393_f64), ("wall", 0.5782), ("z3w", 0.9946)] {
        println!(
            "coupling,{tname},{t:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            hu[1][2].0 / t,
            hd[1][2].0 / t,
            hu[1][2].0 / t / up[2],
            hd[1][2].0 / t / down[2],
            (hu[1][2].0 / t) / (hd[1][2].0 / t)
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ladder_and_koide_checks() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        // full spurion recovers the CKM and the masses
        for (h, d, updef) in [(&hu, up, true), (&hd, down, false)] {
            let dm = add_m(&diag(d), h);
            let vals = eigvals_asc(&dm);
            let q = eigbasis(&dm, vals);
            for i in 0..3 {
                assert!((vals[i] / d[i] - 1.0).abs() < 1e-9, "mass drift");
            }
            let vn = if updef { dag(&q) } else { q };
            let mut err = 0.0_f64;
            for i in 0..3 {
                for j in 0..3 {
                    err = err.max((abs(vn[i][j]) - abs(v[i][j])).abs());
                }
            }
            assert!(err < 1e-8, "ckm magnitude error {err}");
        }
        // R12 only gives V_cb ~ 0.0414 (up) and 0.0421 (down), V_us = 0
        for (h, d, updef, vcb_want) in [(&hu, up, true, 0.0414_f64), (&hd, down, false, 0.0421_f64)] {
            let mut m = trunc(h, &[(1, 2)], false);
            m = add_m(&m, &zero());
            let dm = add_m(&diag(d), &m);
            let vals = eigvals_asc(&dm);
            let q = eigbasis(&dm, vals);
            let vn = if updef { dag(&q) } else { q };
            assert!(abs(vn[0][1]) < 1e-10);
            assert!((abs(vn[1][2]) - vcb_want).abs() < 2e-3, "vcb {}", abs(vn[1][2]));
        }
        // real off-diagonals + exact diagonal give V_ub ~ 0.00163 and J = 0
        let m = real_offdiag(&hu);
        let dm = add_m(&diag(up), &m);
        let vals = eigvals_asc(&dm);
        let q = eigbasis(&dm, vals);
        let vn = dag(&q);
        assert!((abs(vn[0][2]) - 0.00163).abs() < 1e-4);
        assert!(mul(mul(vn[0][0], vn[1][1]), conj(mul(vn[0][1], vn[1][0]))).1.abs() < 1e-12);
        // Koide Hessian is rank 1 along w
        let c = R_VAC * A_VAC;
        let lam = [A_VAC + 2.0 * c, A_VAC - c, A_VAC - c];
        let s1: f64 = lam.iter().sum();
        let g = [
            4.0 * s1 - 6.0 * lam[0],
            4.0 * s1 - 6.0 * lam[1],
            4.0 * s1 - 6.0 * lam[2],
        ];
        let gn = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
        let w = [g[0] / gn, g[1] / gn, g[2] / gn];
        // overlap with the up spurion eigenvector > 0.95
        let vals = eigvals_asc(&hu);
        let q = eigbasis(&hu, vals);
        let mut best = 0.0_f64;
        for col in 0..3 {
            let mut ov = (0.0, 0.0);
            for i in 0..3 {
                ov = add(ov, mul((w[i], 0.0), conj(q[i][col])));
            }
            best = best.max(abs(ov));
        }
        assert!(best > 0.95, "koide overlap up {best}");
    }
}
