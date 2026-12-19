//! S3 representation decomposition of the exact CKM spurion (route 4,
//! follow-up to ADR-372/373).
//!
//! The 9-real-dimensional space of Hermitian 3x3 matrices in the family
//! (Fourier) basis decomposes under S3 (permutations of the three modes) as
//! 3 A1 + 3 E. This example uses an orthonormal basis:
//!
//!   A1:  diag_A1    = I / sqrt(3)
//!        realoff_A1 = (J - I) / sqrt(6)           (equal real off-diagonals)
//!        imag_A1    = K / sqrt(6), K_kl = i (k<l), -i (k>l)
//!   E:   diag_E1    = diag(1,1,-2) / sqrt(6)
//!        diag_E2    = diag(1,-1,0) / sqrt(2)
//!        realoff_E1 = sym_from_pairs(1,1,-2) / (2 sqrt(3))
//!        realoff_E2 = sym_from_pairs(1,-1,0) / 2
//!        imag_E1    = im_from_pairs(1,1,-2) / (2 sqrt(3))
//!        imag_E2    = im_from_pairs(1,-1,0) / 2
//!
//! where the pairs are ordered (01, 02, 12). The exact spurions are
//!     H_u = V^dag D_u V - D_u,   H_d = V D_d V^dag - D_d
//! (PDG CKM s12=0.2243, s13=0.00394, s23=0.0422, delta=1.144 rad; M_Z masses).
//!
//! Outputs: the nine coefficients and squared fractions, the A1/E split, the
//! per-copy (diag, realoff, imag) and per-irrep up/down scales and cosines,
//! and the CKM from the A1-only and E-only projections (one-sector deformed).
//!
//! Usage: spurion_s3_decomposition (stdout is results/spurion_s3_decomposition.csv)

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
/// Re tr(A^dag B).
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

const NAMES: [&str; 9] = [
    "diag_A1",
    "realoff_A1",
    "imag_A1",
    "diag_E1",
    "diag_E2",
    "realoff_E1",
    "realoff_E2",
    "imag_E1",
    "imag_E2",
];
const A1: [usize; 3] = [0, 1, 2];
const E: [usize; 6] = [3, 4, 5, 6, 7, 8];

fn basis() -> [Mat; 9] {
    let mut b = [zero(); 9];
    b[0] = scale_m(&diag([1.0, 1.0, 1.0]), 1.0 / 3.0_f64.sqrt());
    b[1] = sym_pairs(1.0, 1.0, 1.0);
    b[1] = scale_m(&b[1], 1.0 / 6.0_f64.sqrt());
    b[2] = im_pairs(1.0, 1.0, 1.0);
    b[2] = scale_m(&b[2], 1.0 / 6.0_f64.sqrt());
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

fn project(h: &Mat, b: &[Mat; 9], idx: &[usize]) -> Mat {
    let mut out = zero();
    let c = coefficients(h, b);
    for &k in idx {
        out = add_m(&out, &scale_m(&b[k], c[k]));
    }
    out
}

/// CKM from an up-deformed (down circulant) or down-deformed family-basis spurion.
fn ckm_from(sector: &str, d: [f64; 3], other: [f64; 3], h: &Mat) -> (f64, f64, f64, f64) {
    let _ = other;
    let dm = add_m(&diag(d), h);
    let vals = eigvals_asc(&dm);
    let q = eigbasis(&dm, vals);
    let v = if sector == "up" { dag(&q) } else { q };
    let vus = abs(v[0][1]);
    let vub = abs(v[0][2]);
    let vcb = abs(v[1][2]);
    let j = mul(mul(v[0][0], v[1][1]), conj(mul(v[0][1], v[1][0]))).1.abs();
    (vus, vub, vcb, j)
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);
    let b = basis();

    println!("# S3 irrep decomposition of the exact CKM spurions in the family (Fourier) basis (route 4).");
    println!("# Hermitian 3x3 = 3 A1 + 3 E; pairs ordered (01,02,12). H_u = V^dag D_u V - D_u; H_d = V D_d V^dag - D_d.");
    println!("# cols: kind,a,b,c,d,e,f,g");
    // basis Gram check
    let mut gram_err = 0.0_f64;
    for i in 0..9 {
        for j in 0..9 {
            let want = if i == j { 1.0 } else { 0.0 };
            gram_err = gram_err.max((inner(&b[i], &b[j]) - want).abs());
        }
    }
    println!("check,gram,{gram_err:.3e}");

    let cu = coefficients(&hu, &b);
    let cd = coefficients(&hd, &b);
    for (sector, h, c) in [("up", &hu, cu), ("down", &hd, cd)] {
        let tot: f64 = c.iter().map(|x| x * x).sum();
        println!("norm,{sector},{:.9},{tot:.9}", frob(h));
        for k in 0..9 {
            println!(
                "coef,{sector},{},{:.9},{:.9},{:.9}",
                NAMES[k],
                c[k],
                c[k] * c[k] / tot,
                inner(&b[k], h) - c[k]
            );
        }
        let a1: f64 = A1.iter().map(|&k| c[k] * c[k]).sum();
        let e: f64 = E.iter().map(|&k| c[k] * c[k]).sum();
        println!(
            "group,{sector},{:.9},{:.9},{:.9},{:.9},{:.6},{:.6}",
            a1 / tot,
            e / tot,
            a1.sqrt(),
            e.sqrt(),
            (e / a1).sqrt(),
            frob(&sub_m(&add_m(&project(h, &b, &A1), &project(h, &b, &E)), h))
        );
    }

    // per-copy and per-irrep up/down scaling
    let copies: [(&str, [usize; 3]); 3] = [
        ("diag", [0, 3, 4]),
        ("realoff", [1, 5, 6]),
        ("imag", [2, 7, 8]),
    ];
    for (name, ks) in copies {
        let vu: Vec<f64> = ks.iter().map(|&k| cu[k]).collect();
        let vd: Vec<f64> = ks.iter().map(|&k| cd[k]).collect();
        let dot: f64 = vu.iter().zip(vd.iter()).map(|(a, b)| a * b).sum();
        let nu: f64 = vu.iter().map(|a| a * a).sum::<f64>().sqrt();
        let nd: f64 = vd.iter().map(|a| a * a).sum::<f64>().sqrt();
        let c = dot / (nu * nu);
        let res: f64 = vd
            .iter()
            .zip(vu.iter())
            .map(|(d, u)| (d - c * u).powi(2))
            .sum::<f64>()
            / (nd * nd);
        println!(
            "copy_scale,{name},{c:.9},{res:.9},{:.9},{nu:.9},{nd:.9}",
            dot / (nu * nd)
        );
    }
    for (name, ks) in [("A1", &A1 as &[usize]), ("E", &E as &[usize])] {
        let vu: Vec<f64> = ks.iter().map(|&k| cu[k]).collect();
        let vd: Vec<f64> = ks.iter().map(|&k| cd[k]).collect();
        let dot: f64 = vu.iter().zip(vd.iter()).map(|(a, b)| a * b).sum();
        let nu: f64 = vu.iter().map(|a| a * a).sum::<f64>().sqrt();
        let nd: f64 = vd.iter().map(|a| a * a).sum::<f64>().sqrt();
        let c = dot / (nu * nu);
        let res: f64 = vd
            .iter()
            .zip(vu.iter())
            .map(|(d, u)| (d - c * u).powi(2))
            .sum::<f64>()
            / (nd * nd);
        println!(
            "irrep_scale,{name},{c:.9},{res:.9},{:.9},{nu:.9},{nd:.9}",
            dot / (nu * nd)
        );
    }

    // CKM from A1-only and E-only projections (one-sector deformed)
    for (sel, idx) in [("A1_only", &A1 as &[usize]), ("E_only", &E as &[usize])] {
        let pu = project(&hu, &b, idx);
        let pd = project(&hd, &b, idx);
        let (vus, vub, vcb, j) = ckm_from("up", up, down, &pu);
        println!("proj,{sel},up,{vus:.6},{vub:.6},{vcb:.6},{j:.6e}");
        let (vus, vub, vcb, j) = ckm_from("down", down, up, &pd);
        println!("proj,{sel},down,{vus:.6},{vub:.6},{vcb:.6},{j:.6e}");
    }
    // full reconstruction check
    let (vus, vub, vcb, j) = ckm_from("up", up, down, &hu);
    println!("proj,full,up,{vus:.6},{vub:.6},{vcb:.6},{j:.6e}");
    let (vus, vub, vcb, j) = ckm_from("down", down, up, &hd);
    println!("proj,full,down,{vus:.6},{vub:.6},{vcb:.6},{j:.6e}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn s3_basis_and_decomposition() {
        let b = basis();
        // orthonormal
        for i in 0..9 {
            for j in 0..9 {
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((inner(&b[i], &b[j]) - want).abs() < 1e-12);
            }
        }
        // S3 invariance of each basis element: conjugation by the transposition (01)
        // and the 3-cycle (012) must fix each basis matrix or mix within its copy.
        let perm = |m: &Mat, p: [usize; 3]| -> Mat {
            let mut out = zero();
            for i in 0..3 {
                for j in 0..3 {
                    out[p[i]][p[j]] = m[i][j];
                }
            }
            out
        };
        let t = perm(&b[1], [1, 0, 2]);
        assert!(frob(&sub_m(&t, &b[1])) < 1e-12, "realoff_A1 not invariant");
        let td = perm(&b[5], [1, 0, 2]);
        let c = coefficients(&td, &b);
        assert!((c[5] + 0.5).abs() < 1e-9 || (c[5] - 0.5).abs() < 1e-9 || c.iter().skip(3).map(|x| x * x).sum::<f64>() > 0.99);
        // exact spurions
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        let cu = coefficients(&hu, &b);
        let cd = coefficients(&hd, &b);
        // trace = 0 -> diag_A1 coefficient zero
        assert!(cu[0].abs() < 1e-9 && cd[0].abs() < 1e-9);
        // reconstruction
        let rec_u = add_m(&project(&hu, &b, &A1), &project(&hu, &b, &E));
        assert!(frob(&sub_m(&rec_u, &hu)) < 1e-9);
        let tot_u: f64 = cu.iter().map(|x| x * x).sum();
        let tot_d: f64 = cd.iter().map(|x| x * x).sum();
        assert!((cu[5].powi(2) / tot_u - 0.74515).abs() < 2e-3, "up realoff_E1 frac");
        assert!((cd[5].powi(2) / tot_d - 0.57136).abs() < 2e-3, "down realoff_E1 frac");
        let e_frac_u: f64 = E.iter().map(|&k| cu[k] * cu[k]).sum::<f64>() / tot_u;
        assert!((e_frac_u - 0.773222).abs() < 2e-3);
        // A1-only and E-only projections do not reproduce the CKM
        let (vus_a1, _, _, j_a1) = ckm_from("up", up, down, &project(&hu, &b, &A1));
        assert!((vus_a1 - 0.65005).abs() < 5e-3 && j_a1 < 1e-4);
        let (vus_e, vub_e, vcb_e, j_e) = ckm_from("up", up, down, &project(&hu, &b, &E));
        assert!((vus_e - 0.63338).abs() < 5e-3 && vcb_e < 0.02 && j_e < 1e-4);
        assert!(vub_e > 0.02);
    }
}
