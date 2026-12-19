//! Spurion S3 irrep-model test (route 4, follow-up to ADR-374).
//!
//! Using the orthonormal 3A1 + 3E basis of examples/spurion_s3_decomposition.rs,
//! this example quantifies which minimal S3 spurion multiplets can reproduce
//! the exact CKM spurions H_u = V^dag D_u V - D_u and H_d = V D_d V^dag - D_d
//! at the PDG CKM parameters and M_Z masses:
//!
//!  (a) the 2x8 coefficient matrix M = [c_u; c_d] (trace-zero subspace):
//!      singular values, row cosine, rank-1 and rank-2 fractions;
//!  (b) the one-multiplet model H_d ~ k H_u: best k and residual;
//!  (c) the irrep-split model (independent A1 and E scales per sector):
//!      scales, cosines, residuals and the combined weighted residual;
//!  (d) the fixed-A1/E-ratio no-go: sector ||A1||/||E|| ratios and the best
//!      shared-shape fit (one shape, sector scale);
//!  (e) the two-real-template fit H_off ~ alpha R12 + beta R_A1;
//!  (f) the second-order diagonal prediction from the exact off-diagonal part
//!      in each sector;
//!  (g) near-simple rational scales (post-hoc approximations, look-elsewhere
//!      caution).
//!
//! Usage: spurion_irrep_model (stdout is results/spurion_irrep_model.csv)

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};
use std::f64::consts::PI;

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const S12: f64 = 0.2243;
const S13: f64 = 0.00394;
const S23: f64 = 0.0422;
const DELTA: f64 = 1.144;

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
fn scale_m(a: &Mat, s: f64) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = (a[i][j].0 * s, a[i][j].1 * s);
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
fn frob(a: &Mat) -> f64 {
    frob2(a).sqrt()
}
fn inner(a: &Mat, b: &Mat) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            s += mul(conj(a[i][j]), b[i][j]).0;
        }
    }
    s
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

fn sym_pairs(x: f64, y: f64, z: f64) -> Mat {
    let mut m = zero();
    m[0][1] = (x, 0.0);
    m[1][0] = (x, 0.0);
    m[0][2] = (y, 0.0);
    m[2][0] = (y, 0.0);
    m[1][2] = (z, 0.0);
    m[2][1] = (z, 0.0);
    m
}
fn im_pairs(x: f64, y: f64, z: f64) -> Mat {
    let mut m = zero();
    m[0][1] = (0.0, x);
    m[1][0] = (0.0, -x);
    m[0][2] = (0.0, y);
    m[2][0] = (0.0, -y);
    m[1][2] = (0.0, z);
    m[2][1] = (0.0, -z);
    m
}

const A1: [usize; 2] = [1, 2];
const E: [usize; 6] = [3, 4, 5, 6, 7, 8];

fn basis() -> [Mat; 9] {
    let mut b = [zero(); 9];
    b[0] = scale_m(&diag([1.0, 1.0, 1.0]), 1.0 / 3.0_f64.sqrt());
    b[1] = scale_m(&sym_pairs(1.0, 1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[2] = scale_m(&im_pairs(1.0, 1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[3] = scale_m(&diag([1.0, 1.0, -2.0]), 1.0 / 6.0_f64.sqrt());
    b[4] = scale_m(&diag([1.0, -1.0, 0.0]), 1.0 / 2.0_f64.sqrt());
    b[5] = scale_m(&sym_pairs(1.0, 1.0, -2.0), 1.0 / (2.0 * 3.0_f64.sqrt()));
    b[6] = scale_m(&sym_pairs(1.0, -1.0, 0.0), 0.5);
    b[7] = scale_m(&im_pairs(1.0, 1.0, -2.0), 1.0 / (2.0 * 3.0_f64.sqrt()));
    b[8] = scale_m(&im_pairs(1.0, -1.0, 0.0), 0.5);
    b
}

fn coefficients(h: &Mat, b: &[Mat; 9]) -> [f64; 9] {
    std::array::from_fn(|k| inner(&b[k], h))
}

/// Fit vector `vd` ~ c * `vu`: returns (c, cosine, squared residual relative to |vd|^2).
fn fit_scale(vu: &[f64], vd: &[f64]) -> (f64, f64, f64) {
    let dot: f64 = vu.iter().zip(vd.iter()).map(|(a, b)| a * b).sum();
    let nu2: f64 = vu.iter().map(|a| a * a).sum();
    let nd2: f64 = vd.iter().map(|a| a * a).sum();
    let c = dot / nu2;
    let res2: f64 = vd
        .iter()
        .zip(vu.iter())
        .map(|(d, u)| (d - c * u).powi(2))
        .sum::<f64>()
        / nd2;
    (c, dot / (nu2 * nd2).sqrt(), res2)
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);
    let b = basis();
    let cu = coefficients(&hu, &b);
    let cd = coefficients(&hd, &b);

    println!("# Spurion S3 irrep-model test (route 4, follow-up to ADR-374).");
    println!("# Orthonormal 3A1+3E basis: 0 diag_A1, 1 realoff_A1, 2 imag_A1, 3 diag_E1, 4 diag_E2, 5 realoff_E1, 6 realoff_E2, 7 imag_E1, 8 imag_E2.");
    println!("# H_u = V^dag D_u V - D_u; H_d = V D_d V^dag - D_d; PDG CKM s12=0.2243 s13=0.00394 s23=0.0422 delta=1.144 rad; M_Z masses.");
    println!("# cols: kind,name,a,b,c,d,e,f");

    // (a) coefficient matrix on the 8 trace-zero coordinates
    let idx = A1.iter().chain(E.iter()).copied().collect::<Vec<usize>>();
    let vu: Vec<f64> = idx.iter().map(|&k| cu[k]).collect();
    let vd: Vec<f64> = idx.iter().map(|&k| cd[k]).collect();
    let nu: f64 = vu.iter().map(|a| a * a).sum::<f64>().sqrt();
    let nd: f64 = vd.iter().map(|a| a * a).sum::<f64>().sqrt();
    let cos = vu.iter().zip(vd.iter()).map(|(a, b)| a * b).sum::<f64>() / (nu * nd);
    // singular values of the 2x8 matrix: sqrt of eigenvalues of M M^T
    let a11 = nu * nu;
    let a22 = nd * nd;
    let a12 = nu * nd * cos;
    let tr = a11 + a22;
    let det = a11 * a22 - a12 * a12;
    let disc = (tr * tr - 4.0 * det).max(0.0).sqrt();
    let s1 = ((tr + disc) / 2.0).sqrt();
    let s2 = ((tr - disc) / 2.0).sqrt();
    println!("matrix,row_cos,{cos:.9},rank1_frac,{:.9},s1,{s1:.9},s2,{s2:.9}", (s1 * s1) / (s1 * s1 + s2 * s2));

    // (b) one-multiplet model H_d ~ k H_u
    let (k, cos_all, res2_all) = fit_scale(&vu, &vd);
    println!("rank1,k,{k:.9},cos,{cos_all:.9},res2,{res2_all:.9},residual_norm_frac,{:.9}", res2_all.sqrt());

    // (c) irrep-split model
    let vu_a1: Vec<f64> = A1.iter().map(|&i| cu[i]).collect();
    let vd_a1: Vec<f64> = A1.iter().map(|&i| cd[i]).collect();
    let vu_e: Vec<f64> = E.iter().map(|&i| cu[i]).collect();
    let vd_e: Vec<f64> = E.iter().map(|&i| cd[i]).collect();
    let (ca1, cos_a1, res_a1) = fit_scale(&vu_a1, &vd_a1);
    let (ce, cos_e, res_e) = fit_scale(&vu_e, &vd_e);
    let n_a1_u = vu_a1.iter().map(|a| a * a).sum::<f64>().sqrt();
    let n_e_u = vu_e.iter().map(|a| a * a).sum::<f64>().sqrt();
    let n_a1_d = vd_a1.iter().map(|a| a * a).sum::<f64>().sqrt();
    let n_e_d = vd_e.iter().map(|a| a * a).sum::<f64>().sqrt();
    // combined residual relative to ||H_d||^2: (A1 part residual + E part residual)/||H_d||^2
    let tot_d2 = frob2(&hd);
    let comb = (n_a1_d * n_a1_d * res_a1 + n_e_d * n_e_d * res_e) / tot_d2;
    let comb_u = (n_a1_u * n_a1_u * res_a1 + n_e_u * n_e_u * res_e) / frob2(&hu);
    println!(
        "irrep,A1,scale,{ca1:.9},cos,{cos_a1:.9},res2,{res_a1:.9},norm_u,{n_a1_u:.9},norm_d,{n_a1_d:.9}"
    );
    println!(
        "irrep,E,scale,{ce:.9},cos,{cos_e:.9},res2,{res_e:.9},norm_u,{n_e_u:.9},norm_d,{n_e_d:.9}"
    );
    println!("irrep,combined_res2_down,{comb:.9},combined_res2_up,{comb_u:.9},residual_norm_down,{:.9}", comb.sqrt());

    // (d) fixed A1/E ratio no-go: if a single spurion multiplet with a fixed A1:E ratio and shared
    // shapes is scaled per sector, the only freedom is the rank-1 model of (b); the ratio itself
    // differs between sectors by r_d/r_u, which is the source of the rank-1 residual.
    let r_u = n_a1_u / n_e_u;
    let r_d = n_a1_d / n_e_d;
    println!(
        "ratio,A1_over_E_up,{r_u:.9},A1_over_E_down,{r_d:.9},ratio_down_over_up,{:.9},fixed_ratio_rank1_res2,{res2_all:.9},fixed_ratio_rank1_cos,{cos_all:.9}",
        r_d / r_u
    );

    // (e) two-real-template fit of the off-diagonal parts: alpha R12 + beta R_A1
    // R12 = sym_pairs(0,0,1); R_A1 = sym_pairs(1,1,1); fitted to the three complex entries (12,02,01).
    for (name, h) in [("up", &hu), ("down", &hd)] {
        let off12 = h[1][2];
        let off02 = h[0][2];
        let off01 = h[0][1];
        // least squares for alpha, beta in alpha*R12 + beta*R_A1 over the 3 pairs (design [[1,1],[0,1],[0,1]])
        // normal equations: A^T A = [[1,1],[1,3]] (det 2), A^T b = [off12, off02+off01]
        let b1 = off12;
        let b2 = add(off02, off01);
        let alpha = scale_c(sub(scale_c(b1, 3.0), b2), 0.5);
        let beta = scale_c(sub(b2, b1), 0.5);
        let pred12 = add(alpha, beta);
        let pred02 = beta;
        let pred01 = beta;
        let r2 = frob_c(sub(pred12, off12)) + frob_c(sub(pred02, off02)) + frob_c(sub(pred01, off01));
        let total = frob2(&off_diag(h));
        println!(
            "two_template,{name},alpha_re,{:.9},alpha_im,{:.9},beta_re,{:.9},beta_im,{:.9},resid_frac,{:.9},offdiag_resid_frac,{:.9}",
            alpha.0,
            alpha.1,
            beta.0,
            beta.1,
            r2 / total,
            (r2 / total).sqrt()
        );
    }

    // (f) second-order diagonal prediction from the exact off-diagonal part
    for (name, h, d) in [("up", &hu, up), ("down", &hd, down)] {
        let off = off_diag(h);
        let pred: [f64; 3] = std::array::from_fn(|i| {
            (0..3)
                .filter(|&j| j != i)
                .map(|j| -abs(h[i][j]).powi(2) / (d[i] - d[j]))
                .sum()
        });
        let actual = [h[0][0].0, h[1][1].0, h[2][2].0];
        let rel: [f64; 3] = std::array::from_fn(|i| (pred[i] - actual[i]) / actual[i]);
        let _ = off;
        println!(
            "diag2,{name},actual,{:.9},{:.9},{:.9},pred,{:.9},{:.9},{:.9},rel,{:.6},{:.6},{:.6}",
            actual[0], actual[1], actual[2], pred[0], pred[1], pred[2], rel[0], rel[1], rel[2]
        );
    }

    // (g) rational approximations of the irrep scales (post-hoc)
    let rat = |x: f64| -> (u32, f64) {
        // best 1/n
        let n = (1.0 / x.abs()).round() as u32;
        (n, (x.abs() - 1.0 / n as f64) / x.abs())
    };
    let (na1, ra1) = rat(ca1);
    let (ne, re) = rat(ce);
    let (nk, rk) = rat(k);
    println!(
        "rational,A1,1_over,{na1},rel_dev,{ra1:.3e},sign,-1;E,1_over,{ne},rel_dev,{re:.3e},sign,+1;k,1_over,{nk},rel_dev,{rk:.3e},sign,-1"
    );
    println!("# NOTE: the 1/n comparisons are post-hoc rational approximations (look-elsewhere caution), not derivations.");
}

fn scale_c(a: C, s: f64) -> C {
    (a.0 * s, a.1 * s)
}
fn frob_c(a: C) -> f64 {
    a.0 * a.0 + a.1 * a.1
}

fn off_diag(h: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            if i != j {
                out[i][j] = h[i][j];
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn irrep_model_identities() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        let b = basis();
        let cu = coefficients(&hu, &b);
        let cd = coefficients(&hd, &b);
        let idx = A1.iter().chain(E.iter()).copied().collect::<Vec<usize>>();
        let vu: Vec<f64> = idx.iter().map(|&k| cu[k]).collect();
        let vd: Vec<f64> = idx.iter().map(|&k| cd[k]).collect();
        let (k, cos, res2) = fit_scale(&vu, &vd);
        assert!((k + 0.016201190).abs() < 1e-6, "k {k}");
        assert!((cos + 0.970303019).abs() < 1e-6, "cos {cos}");
        assert!((res2 - 0.058512).abs() < 2e-4, "res2 {res2}");
        let vu_a1: Vec<f64> = A1.iter().map(|&i| cu[i]).collect();
        let vd_a1: Vec<f64> = A1.iter().map(|&i| cd[i]).collect();
        let vu_e: Vec<f64> = E.iter().map(|&i| cu[i]).collect();
        let vd_e: Vec<f64> = E.iter().map(|&i| cd[i]).collect();
        let (ca1, _, res_a1) = fit_scale(&vu_a1, &vd_a1);
        let (ce, _, res_e) = fit_scale(&vu_e, &vd_e);
        assert!((ca1 + 0.022727132).abs() < 1e-7, "ca1 {ca1}");
        assert!((ce + 0.014287197).abs() < 1e-7, "ce {ce}");
        assert!(res_a1 < 0.002);
        assert!(res_e < 0.03);
        let r_u = vu_a1.iter().map(|a| a * a).sum::<f64>().sqrt()
            / vu_e.iter().map(|a| a * a).sum::<f64>().sqrt();
        let r_d = vd_a1.iter().map(|a| a * a).sum::<f64>().sqrt()
            / vd_e.iter().map(|a| a * a).sum::<f64>().sqrt();
        assert!((r_u - 0.541562).abs() < 2e-3, "r_u {r_u}");
        assert!((r_d - 0.852413).abs() < 2e-3, "r_d {r_d}");
        // diagonal second-order prediction matches down sector to within 20%
        let pred: [f64; 3] = std::array::from_fn(|i| {
            (0..3)
                .filter(|&j| j != i)
                .map(|j| -abs(hd[i][j]).powi(2) / (down[i] - down[j]))
                .sum()
        });
        let actual = [hd[0][0].0, hd[1][1].0, hd[2][2].0];
        for i in 0..3 {
            assert!(((pred[i] - actual[i]) / actual[i]).abs() < 0.2, "diag {i}");
        }
    }
}
