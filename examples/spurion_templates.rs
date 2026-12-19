//! Family-basis template decomposition of the exact CKM spurion (route 4,
//! follow-up to ADR-371).
//!
//! The exact mass-preserving spurions in the circulant family basis are
//!     H_u = V^dag D_u V - D_u,      H_d = V D_d V^dag - D_d.
//! This example classifies them against the minimal family-off-diagonal
//! templates and the family-diagonal compensations:
//!
//!  * the six Hermitian pair templates R_kl (1 in (k,l) and (l,k)) and
//!    I_kl (i in (k,l), -i in (l,k)), their coefficients Re/Im H_kl, phases and
//!    explained fractions (single pair, pairs of pairs, all pairs);
//!  * the split of ||H||^2 into family-diagonal, real-symmetric off-diagonal
//!    and imaginary-antisymmetric off-diagonal parts;
//!  * the rank-1 / rank-2 Frobenius fractions (eigenvalues of H);
//!  * the up/down alignment: the exact Frobenius overlap <H_u, H_d> is real by
//!    a trace identity, and the best real scale c in H_d ~ c H_u;
//!  * mass compensation: eigenvalues of diag(m) + offdiag(H) show that a pure
//!    off-diagonal (cross-term) template shifts the light masses by almost the
//!    full size of the diagonal part; the family-diagonal entries are the
//!    second-order compensation of the mixing;
//!  * the single-site template span P_j = F^dag e_j e_j^T F (uniform-magnitude
//!    rank-1 matrices) equals the generation-diagonal subspace; its best
//!    capture is the generation-basis diagonal fraction.
//!
//! Template-to-potential dictionary: for a quadratic family coupling
//! V_c = sum_{k<l} c_kl lambda_k lambda_l T(x) + h.c., the Hessian in family
//! space is R_kl (Re c_kl) plus I_kl (Im c_kl): real-symmetric pair templates
//! come from real cross terms, imaginary-antisymmetric ones need a phase.
//!
//! Usage: spurion_templates (stdout is results/spurion_templates.csv)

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
fn scale_c(a: C, s: f64) -> C {
    (a.0 * s, a.1 * s)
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
fn inner_im(a: &Mat, b: &Mat) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            s += mul(conj(a[i][j]), b[i][j]).1;
        }
    }
    s
}
fn div_diag(h: &Mat) -> Mat {
    let mut d = zero();
    for i in 0..3 {
        d[i][i] = h[i][i];
    }
    d
}
fn off_diag(h: &Mat) -> Mat {
    sub_m(h, &div_diag(h))
}
/// Real-symmetric and imaginary-antisymmetric off-diagonal parts.
fn real_sym_off(h: &Mat) -> Mat {
    let mut m = zero();
    for i in 0..3 {
        for j in 0..3 {
            if i != j {
                m[i][j] = (h[i][j].0, 0.0);
            }
        }
    }
    m
}
fn imag_off(h: &Mat) -> Mat {
    let mut m = zero();
    for i in 0..3 {
        for j in 0..3 {
            if i != j {
                m[i][j] = (0.0, h[i][j].1);
            }
        }
    }
    m
}

/// Eigenvalues (descending) of a 3x3 Hermitian matrix via the trigonometric form.
fn eigvals(a: &Mat) -> [f64; 3] {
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
        // det(b): closed form for 3x3
        let det = mul(
            b[0][0],
            sub(mul(b[1][1], b[2][2]), mul(b[1][2], b[2][1])),
        );
        let det2 = mul(
            b[0][1],
            sub(mul(b[1][0], b[2][2]), mul(b[1][2], b[2][0])),
        );
        let det3 = mul(
            b[0][2],
            sub(mul(b[1][0], b[2][1]), mul(b[1][1], b[2][0])),
        );
        let d = add(sub(det, det2), det3).0;
        let r = (d / (2.0 * p * p * p)).clamp(-1.0, 1.0);
        let phi = r.acos() / 3.0;
        [
            q + 2.0 * p * phi.cos(),
            q + 2.0 * p * (phi + 2.0 * PI / 3.0).cos(),
            q + 2.0 * p * (phi - 2.0 * PI / 3.0).cos(),
        ]
    };
    vals.sort_by(|x, y| y.partial_cmp(x).unwrap_or(std::cmp::Ordering::Equal));
    vals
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

fn pair_template(k: usize, l: usize, imag: bool) -> Mat {
    let mut m = zero();
    if imag {
        m[k][l] = (0.0, 1.0);
        m[l][k] = (0.0, -1.0);
    } else {
        m[k][l] = (1.0, 0.0);
        m[l][k] = (1.0, 0.0);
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

    println!("# Family-basis template decomposition of the exact CKM spurion (route 4, follow-up to ADR-371).");
    println!("# H_u = V^dag D_u V - D_u, H_d = V D_d V^dag - D_d in the circulant family basis k = 0,1,2 (masses ascending).");
    println!("# Pair templates: R_kl = 1 in (k,l),(l,k); I_kl = i in (k,l), -i in (l,k); coefficients = Re H_kl, Im H_kl.");
    println!("# columns: kind,sector,x1,x2,x3,x4,x5,x6");

    let pairs = [(0usize, 1usize), (0, 2), (1, 2)];
    for (name, h, d) in [("up", &hu, up), ("down", &hd, down)] {
        let total2 = frob2(h);
        let total = total2.sqrt();
        let dd = div_diag(h);
        let off = off_diag(h);
        let rs = real_sym_off(h);
        let im = imag_off(h);
        println!(
            "split,{name},{total:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",
            frob2(&dd) / total2,
            frob2(&rs) / total2,
            frob2(&im) / total2,
            frob2(&dd),
            frob2(&rs),
            frob2(&im)
        );
        // pair coefficients and single-pair explained fractions
        for &(k, l) in &pairs {
            let c = h[k][l];
            let single = 2.0 * (c.0 * c.0 + c.1 * c.1) / total2;
            // explained fraction of the best coefficient on R_kl alone and I_kl alone
            let r = pair_template(k, l, false);
            let i = pair_template(k, l, true);
            let fr = inner(&r, h).powi(2) / (frob2(&r) * total2);
            let fi = inner(&i, h).powi(2) / (frob2(&i) * total2);
            println!(
                "pair,{name},{k},{l},{:.9},{:.9},{:.9},{single:.9},{fr:.9},{fi:.9}",
                c.0,
                c.1,
                abs(c),
            );
        }
        // pair combinations
        let e01 = 2.0 * abs(h[0][1]).powi(2) / total2;
        let e02 = 2.0 * abs(h[0][2]).powi(2) / total2;
        let e12 = 2.0 * abs(h[1][2]).powi(2) / total2;
        println!(
            "pairs,{name},{e01:.9},{e02:.9},{e12:.9},{:.9},{:.9},{:.9}",
            e01 + e02,
            e01 + e12,
            e02 + e12
        );
        // rank fractions from the eigenvalues sorted by magnitude
        let mut ev = eigvals(h);
        ev.sort_by(|a, b| b.abs().partial_cmp(&a.abs()).unwrap_or(std::cmp::Ordering::Equal));
        let s2 = ev[0] * ev[0] + ev[1] * ev[1] + ev[2] * ev[2];
        println!(
            "rank,{name},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",
            ev[0], ev[1], ev[2], ev[0] * ev[0] / s2, (ev[0] * ev[0] + ev[1] * ev[1]) / s2, ev[2] * ev[2] / s2
        );
        // off-diagonal-only mass shifts
        let dm_plus_off = add_m(&diag(d), &off);
        let shifts = eigvals(&dm_plus_off);
        let mut sorted = d;
        sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
        println!(
            "offdiag_only,{name},{:.9},{:.9},{:.9},{:.6},{:.6},{:.6}",
            shifts[0] - sorted[0],
            shifts[1] - sorted[1],
            shifts[2] - sorted[2],
            (shifts[0] - sorted[0]) / sorted[0],
            (shifts[1] - sorted[1]) / sorted[1],
            (shifts[2] - sorted[2]) / sorted[2]
        );
        // second-order compensation estimate
        let so: [f64; 3] = std::array::from_fn(|i| {
            (0..3)
                .filter(|&j| j != i)
                .map(|j| abs(h[i][j]).powi(2) / (d[i] - d[j]))
                .sum()
        });
        println!(
            "compensation,{name},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",
            dd[0][0].0, dd[1][1].0, dd[2][2].0, so[0], so[1], so[2]
        );
        // full eigen check: D + H has the masses (sorted ascending)
        let dh = add_m(&diag(d), h);
        let evd = eigvals(&dh);
        let mut ds = d;
        ds.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let mut max_err = 0.0_f64;
        for i in 0..3 {
            max_err = max_err.max((evd[2 - i] - ds[i]).abs());
        }
        println!("eig_check,{name},max_err,{max_err:.3e},trace_h,{:.3e}", (h[0][0].0 + h[1][1].0 + h[2][2].0));
    }

    // up/down alignment (the overlap is real by the trace identity)
    let ou = hu;
    let od = hd;
    let ip = inner(&ou, &od);
    let ip_im = inner_im(&ou, &od);
    let norm = frob(&ou) * frob(&od);
    let c_best = ip / frob2(&ou);
    let resid = sub_m(&od, &{
        let mut m = zero();
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] = scale_c(ou[i][j], c_best);
            }
        }
        m
    });
    println!(
        "alignment,up_down,overlap,{:.9},overlap_im,{:.3e},corr,{:.9},best_c,{:.9},residual_frac2,{:.9},norm_ratio,{:.9}",
        ip / norm,
        ip_im,
        ip / norm,
        c_best,
        frob2(&resid) / frob2(&od),
        frob(&od) / frob(&ou)
    );

    // single-site template span = generation-diagonal subspace
    let mut p: [Mat; 3] = [zero(), zero(), zero()];
    for (j, pj) in p.iter_mut().enumerate() {
        for k in 0..3 {
            for l in 0..3 {
                // (F^dag e_j e_j^T F)[k][l] = conj(F[j][k]) F[j][l]
                pj[k][l] = mul(conj(f[j][k]), f[j][l]);
            }
        }
    }
    for (name, h) in [("up", &hu), ("down", &hd)] {
        // best real coefficients c_j: normal equations G c = b with G[j][l] = inner(p_j, p_l), b[j] = inner(p_j, h)
        let mut g = [[0.0_f64; 3]; 3];
        let mut b = [0.0_f64; 3];
        for j in 0..3 {
            b[j] = inner(&p[j], h);
            for l in 0..3 {
                g[j][l] = inner(&p[j], &p[l]);
            }
        }
        // solve 3x3 (G is identity-like: P_j orthogonal projectors, tr(P_j P_l) = delta_jl / 3)
        // P_j are rank-1 projectors so inner(p_j,p_l)=delta_jl/3; c_j = 3 b_j = diagonal entry of H in the site basis.
        let cj = [b[0], b[1], b[2]];
        let mut proj = zero();
        for j in 0..3 {
            for k in 0..3 {
                for l in 0..3 {
                    proj[k][l] = add(proj[k][l], scale_c(p[j][k][l], cj[j]));
                }
            }
        }
        let _ = g;
        let frac = frob2(&proj) / frob2(h);
        // residual must equal the generation-basis off-diagonal part
        let e = mm(&mm(&f, h), &dag(&f));
        let e_off = sub_m(&e, &div_diag(&e));
        println!(
            "site_span,{name},{:.9},{:.9},{:.9},{:.9},{:.9},{:.3e}",
            cj[0], cj[1], cj[2],
            frac,
            frob2(&sub_m(h, &proj)) / frob2(h),
            frob2(&e_off) / frob2(h)
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn template_decomposition_and_alignment() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        for (h, single12, real_frac) in [(&hu, 0.956468, 0.991230), (&hd, 0.981162, 0.991328)] {
            let total2 = frob2(h);
            let e12 = 2.0 * abs(h[1][2]).powi(2) / total2;
            assert!((e12 - single12).abs() < 2e-4, "pair 12 frac {e12}");
            let rf = frob2(&real_sym_off(h)) / total2;
            assert!((rf - real_frac).abs() < 2e-4, "real frac {rf}");
            // diagonal + real off + imag off = total
            let parts = frob2(&div_diag(h)) + frob2(&real_sym_off(h)) + frob2(&imag_off(h));
            assert!((parts / total2 - 1.0).abs() < 1e-12);
        }
        // overlap of the exact up and down spurions is real
        assert!(inner_im(&hu, &hd).abs() < 1e-12);
        assert!((inner(&hu, &hd) / (frob(&hu) * frob(&hd)) + 0.970303).abs() < 2e-4);
        // off-diagonal-only shifts of the down sector are almost exactly minus the diagonal entries
        let off = off_diag(&hd);
        let shifts = eigvals(&add_m(&diag(down), &off));
        let mut ds = down;
        ds.sort_by(|a, b| b.partial_cmp(a).unwrap());
        assert!((shifts[2] - ds[2] + 0.0025756).abs() < 2e-5);
        assert!((shifts[1] - ds[1] + 0.0024192).abs() < 2e-5);
        // diagonal entries compensate the second-order mixing shift
        let so1: f64 = (1..3).map(|j| abs(hd[0][j]).powi(2) / (down[0] - down[j])).sum();
        assert!((hd[0][0].0 + so1).abs() < 1e-4);
    }
}
