//! Family-basis structure of the exact CKM spurion and the DH-4 operator
//! obstruction (route 4, follow-up to ADR-370).
//!
//! In the circulant family model the generation-space mass matrix is
//! N_s = F D_s F^dag, where D_s = diag(m_k) in the family (Fourier-eigenmode)
//! basis and F[j][k] = exp(2 pi i j k / 3) / sqrt(3). Writing the perturbed
//! mass matrix as N_s = U_s D_s U_s^dag with U_u = F V^dag (up only) or
//! U_d = F V (down only) gives the exact mass-preserving spurion in the family
//! basis H_s = F^dag (N_s - F D_s F^dag) F:
//!     up only  : H_u = V^dag D_u V - D_u
//!     down only: H_d = V D_d V^dag - D_d
//! The DH-4 texture operators are diagonal in the family basis (they couple to
//! individual lambda_k^2: op1 = l1^2+l2^2-2 l0^2, op2 = l0^2+l1^2+l2^2), so
//! they can only produce diagonal H_s, i.e. circulant perturbations of N_s,
//! which leave the CKM matrix equal to the identity. This example quantifies
//! the obstruction:
//!
//!  * ||diag H_s||, ||offdiag H_s|| and their fractions for the exact spurion;
//!  * a k-diagonal-only spurion (diag H_s) leaves the eigenbases at the
//!    standard basis, so the CKM matrix stays identity (checked numerically);
//!  * the DH-4 operator templates Q1 = diag(-2,1,1), Q2 = I have zero
//!    off-diagonal projection and explain ~0% of H_s;
//!  * reconstruction checks (D + H_s eigenbasis gives V up to external phases).
//!
//! Usage: spurion_family_basis (stdout is results/spurion_family_basis.csv)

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
fn frob(a: &Mat) -> f64 {
    let mut s = 0.0;
    for row in a {
        for v in row {
            s += v.0 * v.0 + v.1 * v.1;
        }
    }
    s.sqrt()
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
fn scale(m: &Mat, s: f64) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = (m[i][j].0 * s, m[i][j].1 * s);
        }
    }
    out
}
fn div_diag(h: &Mat) -> Mat {
    let mut d = zero();
    for i in 0..3 {
        d[i][i] = h[i][i];
    }
    d
}

/// Eigenvector of a Hermitian matrix `a` for eigenvalue `lam` as the null
/// vector of `a - lam I` (cross product of the row pair with largest norm).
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

/// Matrix Q with column k the eigenvector of `a` for eigenvalue `want[k]`.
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

fn eigen_residual(a: &Mat, want: [f64; 3], q: &Mat) -> f64 {
    let mut max = 0.0_f64;
    for k in 0..3 {
        let col = [q[0][k], q[1][k], q[2][k]];
        let aq = mv(a, col);
        for i in 0..3 {
            let r = sub(aq[i], (want[k] * col[i].0, want[k] * col[i].1));
            max = max.max(abs(r));
        }
    }
    max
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

/// Family-basis exact spurion, up only: H_u = V^dag D_u V - D_u.
fn spurion_up(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(&dag(v), &dd), v), &dd)
}
/// Family-basis exact spurion, down only: H_d = V D_d V^dag - D_d.
fn spurion_down(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(v, &dd), &dag(v)), &dd)
}

fn max_mag_dev_from_identity(v: &Mat) -> f64 {
    let mut m = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let want = if i == j { 1.0 } else { 0.0 };
            m = m.max((abs(v[i][j]) - want).abs());
        }
    }
    m
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let f = fourier();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);

    println!("# Family-basis structure of the exact CKM spurion and the DH-4 operator obstruction (route 4).");
    println!("# Generation-space mass matrix N = F diag(m) F^dag; family basis k: H_s = F^dag(N_s - F diag(m) F^dag)F.");
    println!("# up only: H_u = V^dag D_u V - D_u; down only: H_d = V D_d V^dag - D_d (exact, mass-preserving).");
    println!("# DH-4 operators: op1 quadratic form Q1 = diag(-2,1,1) (l1^2+l2^2-2 l0^2); op2 Q2 = I (sum l_k^2): both k-diagonal.");
    println!("# columns: kind,sector,x1,x2,x3,x4,x5,x6");

    for (name, h, d) in [("up", &hu, up), ("down", &hd, down)] {
        let dd = div_diag(h);
        let off = sub_m(h, &dd);
        let total = frob(h);
        let fdiag = frob(&dd);
        let foff = frob(&off);
        println!(
            "norm,{name},{total:.9},{fdiag:.9},{foff:.9},{:.9},{:.9},{:.9}",
            fdiag / total,
            foff / total,
            (foff * foff) / (total * total)
        );
        let mut max_off = 0.0_f64;
        let mut max_i = 0usize;
        let mut max_j = 0usize;
        for i in 0..3 {
            for j in 0..3 {
                if i != j && abs(off[i][j]) > max_off {
                    max_off = abs(off[i][j]);
                    max_i = i;
                    max_j = j;
                }
            }
        }
        println!(
            "largest_offdiag,{name},{max_i},{max_j},{max_off:.9},{:.9},{:.9},{:.9}",
            off[max_i][max_j].0,
            off[max_i][max_j].1,
            abs(off[max_i][max_j])
        );
        println!(
            "diag_entries,{name},{:.9},{:.9},{:.9},{:+.9},{:+.9},{:+.9}",
            h[0][0].0, h[1][1].0, h[2][2].0, h[0][0].1, h[1][1].1, h[2][2].1
        );
        for i in 0..3 {
            for j in 0..3 {
                println!(
                    "h_entry,{name},{i},{j},{:.9},{:.9},{:.9}",
                    h[i][j].0,
                    h[i][j].1,
                    abs(h[i][j])
                );
            }
        }
        let generation = mm(&mm(&f, h), &dag(&f));
        let mut gen_max = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                gen_max = gen_max.max(abs(generation[i][j]));
            }
        }
        println!(
            "generation_basis,{name},frob,{:.9},max_abs,{gen_max:.9},diag_max,{:.9}",
            frob(&generation),
            (0..3).map(|i| abs(generation[i][i])).fold(0.0_f64, f64::max)
        );

        // Check: eigenvectors of D + H give V back (Q = V^dag for up, Q = V for down, up to external phases).
        let dh = add_m(&diag(d), h);
        let q = eigbasis(&dh, d);
        let res = eigen_residual(&dh, d, &q);
        let v_check = if name == "up" { dag(&q) } else { q };
        let mut verr = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                verr = verr.max((abs(v_check[i][j]) - abs(v[i][j])).abs());
            }
        }
        println!("check,{name},eigen_residual,{res:.3e},ckm_magnitude_err,{verr:.3e}");

        // k-diagonal-only spurion: D + diag(H) is diagonal -> eigenbasis = standard basis -> CKM = I.
        let mut diag_want = d;
        for k in 0..3 {
            diag_want[k] += dd[k][k].0;
        }
        let dhd = diag(diag_want);
        let qd = eigbasis(&dhd, diag_want);
        println!(
            "diag_only_ckm,{name},max_mag_dev_from_identity,{:.3e},eigen_residual,{:.3e},diag_shift_mags,{:.9},{:.9},{:.9}",
            max_mag_dev_from_identity(&qd),
            eigen_residual(&dhd, diag_want, &qd),
            dd[0][0].0.abs(),
            dd[1][1].0.abs(),
            dd[2][2].0.abs()
        );

        // DH-4 operator templates.
        let q1 = diag([-2.0, 1.0, 1.0]);
        let q2 = diag([1.0, 1.0, 1.0]);
        let alpha1 = inner(&q1, h) / inner(&q1, &q1);
        let res1 = sub_m(h, &scale(&q1, alpha1));
        let alpha2 = inner(&q2, h) / inner(&q2, &q2);
        let res2 = sub_m(h, &scale(&q2, alpha2));
        println!(
            "dh4_projection,{name},q1_alpha,{alpha1:.9},q1_residual_frac,{:.9},q2_alpha,{alpha2:.9},q2_residual_frac,{:.9}",
            frob(&res1) / total,
            frob(&res2) / total
        );
        println!(
            "dh4_projection,{name},q1_offdiag_proj,{:.3e},q2_offdiag_proj,{:.3e},diag_space_reaches_fraction,{:.9},offdiag_fraction_sq,{:.9}",
            inner(&q1, &off),
            inner(&q2, &off),
            (fdiag * fdiag) / (total * total),
            (foff * foff) / (total * total)
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offdiag_fractions_and_diagonal_only_ckm() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        for (h, want) in [(&hu, 0.999213_f64), (&hd, 0.999332_f64)] {
            let dd = div_diag(h);
            let off = sub_m(h, &dd);
            let frac = frob(&off) / frob(h);
            assert!((frac - want).abs() < 2e-5, "off-diagonal fraction {frac}");
        }
        // diag-only spurion -> eigenbasis = standard basis -> CKM = I
        let dd = div_diag(&hd);
        let mut want = down;
        for k in 0..3 {
            want[k] += dd[k][k].0;
        }
        let dhd = diag(want);
        let qd = eigbasis(&dhd, want);
        assert!(eigen_residual(&dhd, want, &qd) < 1e-12);
        assert!(max_mag_dev_from_identity(&qd) < 1e-12);
        let q1 = diag([-2.0, 1.0, 1.0]);
        let off = sub_m(&hd, &dd);
        assert!(inner(&q1, &off).abs() < 1e-12);
        // full spurion: eigenvectors give |V| back (Q = V for down-only)
        let dh = add_m(&diag(down), &hd);
        let q = eigbasis(&dh, down);
        assert!(eigen_residual(&dh, down, &q) < 1e-9);
        let mut err = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                err = err.max((abs(q[i][j]) - abs(v[i][j])).abs());
            }
        }
        assert!(err < 1e-8, "CKM magnitude error {err}");
        // up-only: Q = V^dag
        let dhu = add_m(&diag(up), &hu);
        let qu = eigbasis(&dhu, up);
        assert!(eigen_residual(&dhu, up, &qu) < 1e-6);
        let mut erru = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                erru = erru.max((abs(qu[i][j]) - abs(v[j][i])).abs());
            }
        }
        assert!(erru < 1e-6, "CKM magnitude error up {erru}");
    }
}
