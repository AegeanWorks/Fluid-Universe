//! Two-multiplet spurion shape and scale test (route 4, follow-up to ADR-375).
//!
//! In the orthonormal 3A1 + 3E basis the exact spurions H_u = V^dag D_u V - D_u
//! and H_d = V D_d V^dag - D_d are well approximated by two S3 shapes (one A1,
//! one E) with independent up/down scales. This example asks:
//!
//!  (a) are the A1 and E shapes (and the E sub-copies realoff, diag, imag)
//!      common to the two sectors up to sign?
//!  (b) is the A1-to-E relative scale ratio c_A1/c_E a simple function of the
//!      quark mass hierarchy?
//!  (c) what does the minimal real two-template model (alpha R_A1 + beta R_E1
//!      plus second-order diagonal) give for the CKM?
//!  (d) how good is the exact irrep-split (shared shapes, sector scales) fit?
//!
//! Usage: spurion_two_multiplet (stdout is results/spurion_two_multiplet.csv)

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

fn cosine(a: &[f64], b: &[f64]) -> f64 {
    let dot: f64 = a.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
    let na: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
    dot / (na * nb)
}

fn unit(v: &[f64]) -> Vec<f64> {
    let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.iter().map(|x| x / n).collect()
}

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

fn ckm_metrics(sector: &str, d: [f64; 3], h: &Mat) -> (f64, f64, f64, f64, f64) {
    let dm = add_m(&diag(d), h);
    let vals = eigvals_asc(&dm);
    let q = eigbasis(&dm, vals);
    let v = if sector == "up" { dag(&q) } else { q };
    let vus = abs(v[0][1]);
    let vub = abs(v[0][2]);
    let vcb = abs(v[1][2]);
    let j = mul(mul(v[0][0], v[1][1]), conj(mul(v[0][1], v[1][0]))).1.abs();
    let mut drift = 0.0_f64;
    for i in 0..3 {
        drift = drift.max((vals[i] / d[i] - 1.0).abs());
    }
    (vus, vub, vcb, j, drift)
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
    let a1 = [1usize, 2];
    let e = [3usize, 4, 5, 6, 7, 8];

    println!("# Two-multiplet spurion shape and scale test (route 4, follow-up to ADR-375).");
    println!("# Orthonormal 3A1+3E basis: 0 diag_A1, 1 realoff_A1, 2 imag_A1, 3 diag_E1, 4 diag_E2, 5 realoff_E1, 6 realoff_E2, 7 imag_E1, 8 imag_E2.");
    println!("# H_u = V^dag D_u V - D_u; H_d = V D_d V^dag - D_d; PDG CKM s12=0.2243 s13=0.00394 s23=0.0422 delta=1.144 rad; M_Z masses.");
    println!("# cols: kind,name,a,b,c,d,e,f");

    // (a) shapes and cosines
    let vecs = |idx: &[usize], c: &[f64; 9]| -> Vec<f64> { idx.iter().map(|&k| c[k]).collect() };
    let vua = vecs(&a1, &cu);
    let vda = vecs(&a1, &cd);
    let vue = vecs(&e, &cu);
    let vde = vecs(&e, &cd);
    let ua = unit(&vua);
    let da = unit(&vda);
    let ue = unit(&vue);
    let de = unit(&vde);
    let cos_a1 = cosine(&vua, &vda);
    let cos_e = cosine(&vue, &vde);
    let co12: [usize; 2] = [5, 6];
    let cdi: [usize; 2] = [3, 4];
    let cim: [usize; 2] = [7, 8];
    let cos_ro = cosine(&vecs(&co12, &cu), &vecs(&co12, &cd));
    let cos_dg = cosine(&vecs(&cdi, &cu), &vecs(&cdi, &cd));
    let cos_im = cosine(&vecs(&cim, &cu), &vecs(&cim, &cd));
    println!(
        "shape,A1,cos,{cos_a1:.9},u_re,{:.6},u_im,{:.6},d_re,{:.6},d_im,{:.6}",
        ua[0], ua[1], da[0], da[1]
    );
    println!(
        "shape,E,cos,{cos_e:.9},realoff_cos,{cos_ro:.9},diag_cos,{cos_dg:.9},imag_cos,{cos_im:.9}"
    );
    for (nm, arr) in [("E_up", &ue), ("E_down", &de)] {
        println!(
            "unit_shape,{nm},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            arr[0], arr[1], arr[2], arr[3], arr[4], arr[5]
        );
    }

    // (b) irrep scale ratio and mass-function comparison
    let (ca1, _, _) = fit_scale(&vua, &vda);
    let (ce, _, _) = fit_scale(&vue, &vde);
    let ratio = ca1 / ce;
    let mb = down[2];
    let ms = down[1];
    let md = down[0];
    let mt = up[2];
    let mc = up[1];
    let mu = up[0];
    let cands: [(&str, f64); 12] = [
        ("m_b/m_t", mb / mt),
        ("m_s/m_c", ms / mc),
        ("m_c/m_t", mc / mt),
        ("m_s/m_b", ms / mb),
        ("m_d/m_b", md / mb),
        ("m_b/m_c", mb / mc),
        ("m_u/m_c", mu / mc),
        ("m_d/m_s", md / ms),
        ("sqrt(m_b/m_t)", (mb / mt).sqrt()),
        ("sqrt(m_b m_s/(m_t m_c))", ((mb * ms) / (mt * mc)).sqrt()),
        ("(m_b/m_s)/(m_t/m_c)", (mb / ms) / (mt / mc)),
        ("m_s/m_t", ms / mt),
    ];
    println!(
        "scale,A1,{ca1:.9},E,{ce:.9},ratio,{ratio:.9},inverse,{:.9}",
        1.0 / ratio
    );
    let mut best_dev = f64::INFINITY;
    let mut best_name = "";
    let mut best_val = 0.0;
    for (nm, val) in cands {
        let dev = (val / ratio - 1.0).abs();
        let dev_inv = ((1.0 / val) / (1.0 / ratio) - 1.0).abs();
        let dmin = dev.min(dev_inv);
        if dmin < best_dev {
            best_dev = dmin;
            best_name = nm;
            best_val = if dev <= dev_inv { val } else { 1.0 / val };
        }
        println!("mass_cand,{nm},{val:.9},{dev:.6},{dev_inv:.6}");
    }
    println!(
        "mass_best,{best_name},{best_val:.9},{best_dev:.6}"
    );

    // (c) real two-template reconstruction and CKM
    let r_a1 = sym_pairs(1.0, 1.0, 1.0);
    let r_e1 = sym_pairs(0.0, 0.0, 1.0);
    for (nm, h, d) in [("up", &hu, up), ("down", &hd, down)] {
        // fit alpha*R_A1 + beta*R_E1 to (H12, H02, H01) real parts: rows [1,1],[1,0],[1,0]
        let b12 = h[1][2].0;
        let b02 = h[0][2].0;
        let b01 = h[0][1].0;
        // normal equations: A^T A = [[3,1],[1,1]], A^T b = [b12+b02+b01, b12]
        let s1 = b12 + b02 + b01;
        let s2 = b12;
        let det = 3.0 * 1.0 - 1.0 * 1.0;
        let alpha = (1.0 * s1 - 1.0 * s2) / det;
        let beta = (-1.0 * s1 + 3.0 * s2) / det;
        let pred12 = alpha + beta;
        let pred02 = alpha;
        let pred01 = alpha;
        let res2 = (b12 - pred12).powi(2) + (b02 - pred02).powi(2) + (b01 - pred01).powi(2);
        let off_u = h[1][2].0.powi(2) + h[0][2].0.powi(2) + h[0][1].0.powi(2) + h[1][2].1.powi(2) + h[0][2].1.powi(2) + h[0][1].1.powi(2);
        // reconstructed model: off-diag real templates + second-order diagonal
        let mut model = add_m(&scale_m(&r_a1, alpha), &scale_m(&r_e1, beta));
        let mut diag2 = [0.0; 3];
        for i in 0..3 {
            diag2[i] = (0..3)
                .filter(|&j| j != i)
                .map(|j| -abs(model[i][j]).powi(2) / (d[i] - d[j]))
                .sum();
            model[i][i] = (diag2[i], 0.0);
        }
        let (vus, vub, vcb, j, drift) = ckm_metrics(nm, d, &model);
        println!(
            "realtmpl,{nm},alpha,{alpha:.9},beta,{beta:.9},resid_frac,{:.9},offdiag_frac,{:.9},Vus,{vus:.6},Vub,{vub:.6},Vcb,{vcb:.6},J,{j:.6e},drift,{drift:.6e}",
            res2 / frob2(&h),
            (res2 / off_u).sqrt()
        );
    }

    // (d) irrep-split shared-shape fit: the up shapes are the templates; each sector fits
    // its own scalar on the unit A1 and E shapes; residual relative to ||H||^2.
    let fit_shared = |target_a: &[f64], target_e: &[f64], c: &[f64; 9]| -> f64 {
        let ca = cosine(&ua, target_a);
        let ce = cosine(&ue, target_e);
        let na: f64 = target_a.iter().map(|x| x * x).sum::<f64>();
        let ne: f64 = target_e.iter().map(|x| x * x).sum::<f64>();
        let ra = na * (1.0 - ca * ca).max(0.0);
        let re = ne * (1.0 - ce * ce).max(0.0);
        (ra + re) / frob2(&diag([c[1], c[1], c[1]]))
    };
    let _ = fit_shared;
    // residual = sum over sectors of (||A1||^2 (1 - cos_A1^2) + ||E||^2 (1 - cos_E^2)) / ||H||^2
    let n_a_u: f64 = vua.iter().map(|x| x * x).sum();
    let n_e_u: f64 = vue.iter().map(|x| x * x).sum();
    let n_a_d: f64 = vda.iter().map(|x| x * x).sum();
    let n_e_d: f64 = vde.iter().map(|x| x * x).sum();
    let res_u = (n_a_u * (1.0 - cos_a1 * cos_a1) + n_e_u * (1.0 - cos_e * cos_e)) / frob2(&hu);
    let res_d = (n_a_d * (1.0 - cos_a1 * cos_a1) + n_e_d * (1.0 - cos_e * cos_e)) / frob2(&hd);
    println!("shared_shape_res2,up,{res_u:.9},down,{res_d:.9}");
    let _ = frob;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shape_cosines_and_scale_ratio() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        let b = basis();
        let cu = coefficients(&hu, &b);
        let cd = coefficients(&hd, &b);
        let vua: Vec<f64> = [1, 2].iter().map(|&k| cu[k]).collect();
        let vda: Vec<f64> = [1, 2].iter().map(|&k| cd[k]).collect();
        let vue: Vec<f64> = [3, 4, 5, 6, 7, 8].iter().map(|&k| cu[k]).collect();
        let vde: Vec<f64> = [3, 4, 5, 6, 7, 8].iter().map(|&k| cd[k]).collect();
        let ca = cosine(&vua, &vda);
        let ce = cosine(&vue, &vde);
        assert!((ca + 0.999201).abs() < 2e-4, "A1 cosine {ca}");
        assert!((ce + 0.988681).abs() < 2e-4, "E cosine {ce}");
        let (ca1, _, _) = fit_scale(&vua, &vda);
        let (ce_scale, _, _) = fit_scale(&vue, &vde);
        let ratio = ca1 / ce_scale;
        assert!((ratio - 1.590734).abs() < 1e-3, "ratio {ratio}");
        // real two-template model has J = 0 by construction (real matrices)
        let r_a1 = sym_pairs(1.0, 1.0, 1.0);
        let r_e1 = sym_pairs(0.0, 0.0, 1.0);
        let model = add_m(&scale_m(&r_a1, 0.564416), &scale_m(&r_e1, -7.513819));
        let mut m = model;
        for i in 0..3 {
            m[i][i] = (-0.071496284, 0.0);
        }
        let (_, _, _, j, _) = ckm_metrics("up", up, &m);
        assert!(j < 1e-15);
        let _ = (hu, hd);
    }
}
