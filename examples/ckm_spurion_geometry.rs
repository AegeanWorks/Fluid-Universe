//! Exact mass-preserving non-circulant spurion for the measured CKM (route 4).
//!
//! The unbroken family sector is a Hermitian circulant `N_s = F D_s F^dag`,
//! where `D_s` holds the recorded M_Z quark masses and `F` is the Fourier
//! matrix (the circulant eigenbasis). Any pair of Hermitian matrices with the
//! same eigenvalues `D_u, D_d` and eigenvector bases `U_s = F R_s` has
//! CKM matrix `V = U_u^dag U_d = R_u^dag R_d`.
//!
//! Fixing one sector to stay circulant gives the unique exact spurion that
//! reproduces the physical CKM while keeping the spectra exactly:
//!   up-only   (down circulant): U_d = F, U_u = F V^dag => G_u = V^dag D_u V - D_u
//!   down-only (up circulant):   U_u = F, U_d = F V     => G_d = V D_d V^dag - D_d
//! Both `G_s` are Hermitian and traceless; the entries' magnitudes and the
//! Frobenius norm are independent of the PDG row/column phase convention
//! (a row phase leaves G_u unchanged and conjugates G_d by a diagonal phase,
//! and vice versa).
//!
//! The example also evaluates the two-angle real model `R12(theta12) R23(theta23)`
//! (two structures, no theta13, no phase) and the delta sensitivity.
//!
//! Usage: ckm_spurion_geometry (deterministic; stdout is results/ckm_spurion_geometry.csv)

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};
use std::f64::consts::{PI, SQRT_2};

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
fn c(re: f64, im: f64) -> C {
    (re, im)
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
fn msub(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sub(a[i][j], b[i][j]);
        }
    }
    out
}
fn frob(a: &Mat) -> f64 {
    let mut s = 0.0;
    for row in a {
        for v in row {
            s += v.0 * v.0 + v.1 * v.1;
        }
    }
    s.sqrt()
}
fn max_abs(a: &Mat) -> f64 {
    let mut m = 0.0_f64;
    for row in a {
        for v in row {
            m = m.max(abs(*v));
        }
    }
    m
}
fn det3(a: &Mat) -> C {
    let mut d = (0.0, 0.0);
    let perms: [([usize; 3], f64); 6] = [
        ([0, 1, 2], 1.0),
        ([1, 2, 0], 1.0),
        ([2, 0, 1], 1.0),
        ([0, 2, 1], -1.0),
        ([2, 1, 0], -1.0),
        ([1, 0, 2], -1.0),
    ];
    for (p, sign) in perms {
        let term = mul(mul(a[0][p[0]], a[1][p[1]]), a[2][p[2]]);
        d = add(d, (sign * term.0, sign * term.1));
    }
    d
}

/// Eigenvalues of a 3x3 Hermitian matrix via the trigonometric closed form.
fn herm_eig(a: &Mat) -> [f64; 3] {
    let tr = a[0][0].0 + a[1][1].0 + a[2][2].0;
    let q = tr / 3.0;
    let mut b = zero();
    for i in 0..3 {
        for j in 0..3 {
            b[i][j] = a[i][j];
        }
        b[i][i] = sub(b[i][i], (q, 0.0));
    }
    let trb2: f64 = frob(&b).powi(2);
    let p = (trb2 / 6.0).sqrt();
    if p < 1e-15 {
        return [q, q, q];
    }
    let db = det3(&b).0 / 2.0;
    let r = (db / (p * p * p)).clamp(-1.0, 1.0);
    let phi = r.acos() / 3.0;
    let mut e = [
        q + 2.0 * p * (phi).cos(),
        q + 2.0 * p * (phi + 2.0 * PI / 3.0).cos(),
        q + 2.0 * p * (phi - 2.0 * PI / 3.0).cos(),
    ];
    e.sort_by(|x, y| y.partial_cmp(x).unwrap_or(std::cmp::Ordering::Equal));
    e
}

/// Fourier matrix F[j][k] = exp(2 pi i j k / 3) / sqrt(3); columns are the
/// circulant eigenvectors.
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

/// Standard PDG CKM matrix.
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

fn jarlskog(v: &Mat) -> f64 {
    let product = mul(mul(v[0][0], v[1][1]), conj(mul(v[0][1], v[1][0])));
    product.1
}

fn spurion_up(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    msub(&mm(&mm(&dag(v), &dd), v), &dd)
}
fn spurion_down(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    msub(&mm(&mm(v, &dd), &dag(v)), &dd)
}

fn print_entries(base: &str, basis: &str, m: &Mat) {
    for i in 0..3 {
        for j in 0..3 {
            let v = m[i][j];
            println!(
                "entry,{base},{basis},{i},{j},{:.9},{:.9},{:.9}",
                v.0,
                v.1,
                abs(v)
            );
        }
    }
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let f = fourier();
    let norm_up: f64 = up.iter().map(|v| v * v).sum::<f64>().sqrt();
    let norm_down: f64 = down.iter().map(|v| v * v).sum::<f64>().sqrt();

    println!("# Exact mass-preserving non-circulant spurion for the measured CKM (route 4).");
    println!("# PDG parameterisation: s12={S12}, s13={S13}, s23={S23}, delta={DELTA} rad.");
    println!("# M_Z masses (mass_convention.rs): up {:?}, down {:?} GeV.", up, down);
    println!("# up-only: G_u = V^dag D_u V - D_u (down circulant); down-only: G_d = V D_d V^dag - D_d (up circulant).");
    println!("# relative norm = ||G||_F / ||D||_F; cost_ratio = (||G_u||/||G_d||)^2; split_up_share = 1/(1+cost_ratio).");
    println!("# columns: delta,J,up_frob,up_max,up_rel,up_sv1,up_sv2,up_sv3,down_frob,down_max,down_rel,down_sv1,down_sv2,down_sv3,cost_ratio,split_up_share");

    for delta in [0.0, 1.015, DELTA, PI / 2.0] {
        let v = ckm(S12, S13, S23, delta);
        let gu = spurion_up(&v, up);
        let gd = spurion_down(&v, down);
        let su = herm_eig(&mm(&dag(&gu), &gu));
        let sd = herm_eig(&mm(&dag(&gd), &gd));
        let fu = frob(&gu);
        let fd = frob(&gd);
        let ratio = (fu / fd).powi(2);
        println!(
            "{delta:.6},{:.6e},{fu:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{fd:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{ratio:.2},{:.8}",
            jarlskog(&v),
            max_abs(&gu),
            fu / norm_up,
            su[0].sqrt(),
            su[1].sqrt(),
            su[2].sqrt(),
            max_abs(&gd),
            fd / norm_down,
            sd[0].sqrt(),
            sd[1].sqrt(),
            sd[2].sqrt(),
            1.0 / (1.0 + ratio)
        );
    }

    let v = ckm(S12, S13, S23, DELTA);
    let gu = spurion_up(&v, up);
    let gd = spurion_down(&v, down);
    let analytic_up = SQRT_2 * S23 * (up[2] - up[1]);
    let analytic_down = SQRT_2 * S23 * (down[2] - down[1]);
    println!("# analytic small-angle estimate sqrt(2) s23 (m3 - m2)");
    println!("analytic,up,{analytic_up:.6},{:.6}", frob(&gu) / analytic_up - 1.0);
    println!(
        "analytic,down,{analytic_down:.6},{:.6}",
        frob(&gd) / analytic_down - 1.0
    );
    println!(
        "cost,ratio,{:.2},share_up,{:.8},share_down,{:.8}",
        (frob(&gu) / frob(&gd)).powi(2),
        frob(&gd).powi(2) / (frob(&gu).powi(2) + frob(&gd).powi(2)),
        frob(&gu).powi(2) / (frob(&gu).powi(2) + frob(&gd).powi(2))
    );

    // two-structure real model: V_two = R12(theta12) R23(theta23), no theta13, no phase.
    let c12 = (1.0 - S12 * S12).sqrt();
    println!("# two-structure real model R12(theta12) R23(theta23): V_us=s12, V_cb=c12*s23, V_ub=s12*s23, J=0");
    println!(
        "two_angle,V_us,{S12:.6},target,{S12:.6},ratio,{:.6}",
        S12 / S12
    );
    println!(
        "two_angle,V_cb,{:.6},target,{S23:.6},ratio,{:.6}",
        c12 * S23,
        (c12 * S23) / S23
    );
    println!(
        "two_angle,V_ub,{:.6},target,{:.6},ratio,{:.6}",
        S12 * S23,
        S13,
        (S12 * S23) / S13
    );
    println!(
        "two_angle,J,0,target,{:.6e}",
        jarlskog(&ckm(S12, S13, S23, DELTA))
    );

    // entries in the mass basis and in the generation basis (E = F G F^dag)
    let dd = diag(down);
    let n_up = mm(&mm(&f, &diag(up)), &dag(&f));
    let n_down = mm(&mm(&f, &dd), &dag(&f));
    let e_u = mm(&mm(&f, &gu), &dag(&f));
    let e_d = mm(&mm(&f, &gd), &dag(&f));
    println!("# entries: base,basis,row,col,re,im,abs");
    print_entries("up", "mass_basis", &gu);
    print_entries("down", "mass_basis", &gd);
    print_entries("up", "generation_basis", &e_u);
    print_entries("down", "generation_basis", &e_d);

    // checks
    let h_u = mm(&mm(&mm(&f, &dag(&v)), &diag(up)), &mm(&v, &dag(&f)));
    let eig_u = herm_eig(&h_u);
    let mut up_sorted = up;
    up_sorted.sort_by(|x, y| y.partial_cmp(x).unwrap());
    let eig_err = (0..3)
        .map(|i| (eig_u[i] - up_sorted[i]).abs())
        .fold(0.0_f64, f64::max);
    // pulling V back out of (U_u = F V^dag, U_d = F) must return V.
    let u_u = mm(&f, &dag(&v));
    let v_back = mm(&dag(&u_u), &f);
    let mut ckm_err = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            ckm_err = ckm_err.max(abs(sub(v_back[i][j], v[i][j])));
        }
    }
    // spectral reconstruction: H_u - N_u must equal F G_u F^dag
    let recon_err = frob(&msub(&msub(&h_u, &n_up), &e_u));
    let _ = n_down;
    println!("# checks: name,value");
    println!("check,eigenvalue_reconstruction_max_err,{eig_err:.3e}");
    println!("check,ckm_back_max_err,{ckm_err:.3e}");
    println!("check,generation_basis_reconstruction_err,{recon_err:.3e}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fourier_is_unitary_and_circulant() {
        let f = fourier();
        let id = mm(&dag(&f), &f);
        for i in 0..3 {
            for j in 0..3 {
                let want = if i == j { (1.0, 0.0) } else { (0.0, 0.0) };
                assert!(abs(sub(id[i][j], want)) < 1e-12);
            }
        }
        let d = [1.23e-3, 0.620, 168.26];
        let n = mm(&mm(&f, &diag(d)), &dag(&f));
        // circulant: N[i][j] depends only on (j - i) mod 3
        for i in 0..3 {
            for j in 0..3 {
                let a = (j + 3 - i) % 3;
                assert!(abs(sub(n[i][j], n[0][a])) < 1e-9);
            }
        }
    }

    #[test]
    fn exact_spurion_reproduces_ckm_and_spectra() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let c13 = (1.0 - S13 * S13).sqrt();
        assert!((abs(v[0][1]) - S12 * c13).abs() < 1e-12);
        assert!((abs(v[0][2]) - S13).abs() < 1e-12);
        assert!((abs(v[1][2]) - S23 * c13).abs() < 1e-12);
        let gu = spurion_up(&v, up);
        let h_u = mm(&mm(&mm(&fourier(), &dag(&v)), &diag(up)), &mm(&v, &dag(&fourier())));
        let eig = herm_eig(&h_u);
        let mut sorted = up;
        sorted.sort_by(|x, y| y.partial_cmp(x).unwrap());
        for i in 0..3 {
            assert!((eig[i] - sorted[i]).abs() < 1e-9);
        }
        let trace: C = add(add(gu[0][0], gu[1][1]), gu[2][2]);
        assert!(abs(trace) < 1e-10);
        // G_d eigenvalues must equal the differences of a rotation; its norm is
        // invariant under row/column phases.
        let mut row = v;
        let phase = (0.7_f64.cos(), 0.7_f64.sin());
        for j in 0..3 {
            row[0][j] = mul(row[0][j], phase);
        }
        let gd = spurion_down(&v, down);
        let gd_row = spurion_down(&row, down);
        assert!((frob(&gd) - frob(&gd_row)).abs() < 1e-12);
        let gu_row = spurion_up(&v, up);
        let gu_row2 = spurion_up(&row, up);
        assert!(frob(&msub(&gu_row, &gu_row2)) < 1e-12);
    }

    #[test]
    fn two_angle_model_misses_vub_and_cp() {
        let vub = S12 * S23;
        assert!(vub > 2.0 * S13 && vub < 2.6 * S13);
        assert!(jarlskog(&ckm(S12, S13, S23, 0.0)).abs() < 1e-15);
        assert!(jarlskog(&ckm(S12, S13, S23, DELTA)).abs() > 1e-5);
    }
}
