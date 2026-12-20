//! Family-spurion contraction-model test (route 4, follow-up to ADR-375/376).
//!
//! Can a single shared S3 spurion S, entering the quark mass matrices by a
//! contraction with the diagonal mass matrix D_s, generate both exact spurions
//!     H_u = V^dag D_u V - D_u,   H_d = V D_d V^dag - D_d?
//! Models (all Hermitian for Hermitian S):
//!   anticomm : H_s = a_s {D_s, S}
//!   icomm    : H_s = a_s i [D_s, S]
//!   sandwich : H_s = a_s D_s S D_s
//!   combined : H_s = a_s {D_s, S} + b_s i [D_s, S]
//! For each linear model: rank and singular values of the 9x9 real map,
//! shared-S residual fitted from up (scaling the down prediction) and the
//! joint normalized residual, plus the separate-S baseline (residual 0 or the
//! map's null-space remainder).
//!
//! Usage: spurion_contraction (stdout is results/spurion_contraction.csv)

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

/// Real vectorization of a Hermitian 3x3 matrix: 3 diagonal, 3 real
/// off-diagonals (01,02,12), 3 imaginary off-diagonals (01,02,12).
fn vec(m: &Mat) -> [f64; 9] {
    let mut out = [0.0; 9];
    for i in 0..3 {
        out[i] = m[i][i].0;
    }
    out[3] = m[0][1].0;
    out[4] = m[0][2].0;
    out[5] = m[1][2].0;
    out[6] = m[0][1].1;
    out[7] = m[0][2].1;
    out[8] = m[1][2].1;
    out
}
fn unvec(v: &[f64; 9]) -> Mat {
    let mut m = zero();
    for i in 0..3 {
        m[i][i] = (v[i], 0.0);
    }
    m[0][1] = (v[3], v[6]);
    m[1][0] = (v[3], -v[6]);
    m[0][2] = (v[4], v[7]);
    m[2][0] = (v[4], -v[7]);
    m[1][2] = (v[5], v[8]);
    m[2][1] = (v[5], -v[8]);
    m
}

#[derive(Clone, Copy)]
enum Op {
    Anticomm,
    IComm,
    Sandwich,
}
fn apply(op: Op, d: [f64; 3], s: &Mat) -> Mat {
    let dd = diag(d);
    match op {
        Op::Anticomm => {
            let a = mm(&dd, s);
            let b = mm(s, &dd);
            let mut out = zero();
            for i in 0..3 {
                for j in 0..3 {
                    out[i][j] = add(a[i][j], b[i][j]);
                }
            }
            out
        }
        Op::IComm => {
            let a = mm(&dd, s);
            let b = mm(s, &dd);
            let mut out = zero();
            for i in 0..3 {
                for j in 0..3 {
                    let diff = sub(a[i][j], b[i][j]);
                    out[i][j] = (-diff.1, diff.0);
                }
            }
            out
        }
        Op::Sandwich => mm(&mm(&dd, s), &dd),
    }
}

fn linop(op: Op, d: [f64; 3]) -> [[f64; 9]; 9] {
    let mut a = [[0.0; 9]; 9];
    for k in 0..9 {
        let mut e = [0.0; 9];
        e[k] = 1.0;
        let img = vec(&apply(op, d, &unvec(&e)));
        for i in 0..9 {
            a[i][k] = img[i];
        }
    }
    a
}

fn matvec(a: &[[f64; 9]; 9], x: &[f64; 9]) -> [f64; 9] {
    let mut out = [0.0; 9];
    for i in 0..9 {
        let mut s = 0.0;
        for j in 0..9 {
            s += a[i][j] * x[j];
        }
        out[i] = s;
    }
    out
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}
fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}
fn solve(mut a: [[f64; 9]; 9], mut b: [f64; 9], n: usize) -> [f64; 9] {
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        if d.abs() < 1e-30 {
            continue;
        }
        for r in (col + 1)..n {
            let f = a[r][col] / d;
            for c in col..n {
                a[r][c] -= f * a[col][c];
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = [0.0; 9];
    for i in (0..n).rev() {
        let mut s = b[i];
        for c in (i + 1)..n {
            s -= a[i][c] * x[c];
        }
        x[i] = if a[i][i].abs() > 1e-30 { s / a[i][i] } else { 0.0 };
    }
    x
}
fn lstsq(a: &[[f64; 9]; 9], b: &[f64; 9]) -> [f64; 9] {
    let mut ata = [[0.0; 9]; 9];
    let mut atb = [0.0; 9];
    for i in 0..9 {
        for j in 0..9 {
            ata[i][j] = (0..9).map(|k| a[k][i] * a[k][j]).sum();
        }
        atb[i] = (0..9).map(|k| a[k][i] * b[k]).sum();
    }
    solve(ata, atb, 9)
}

/// Jacobi eigenvalues of a symmetric 9x9 matrix.
fn sym_eig(mut a: [[f64; 9]; 9]) -> [f64; 9] {
    for _ in 0..100 {
        let mut off = 0.0;
        for i in 0..9 {
            for j in (i + 1)..9 {
                off += a[i][j] * a[i][j];
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..9 {
            for q in (p + 1)..9 {
                if a[p][q].abs() < 1e-18 {
                    continue;
                }
                let theta = 0.5 * (a[q][q] - a[p][p]) / a[p][q];
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..9 {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..9 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    let mut out = [0.0; 9];
    for i in 0..9 {
        out[i] = a[i][i];
    }
    out.sort_by(|x, y| x.partial_cmp(y).unwrap_or(std::cmp::Ordering::Equal));
    out
}

fn singular_values(a: &[[f64; 9]; 9]) -> [f64; 9] {
    let mut ata = [[0.0; 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            ata[i][j] = (0..9).map(|k| a[k][i] * a[k][j]).sum();
        }
    }
    let ev = sym_eig(ata);
    let mut out = [0.0; 9];
    for i in 0..9 {
        out[i] = ev[i].max(0.0).sqrt();
    }
    out.sort_by(|x, y| y.partial_cmp(x).unwrap_or(std::cmp::Ordering::Equal));
    out
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);
    let vu = vec(&hu);
    let vd = vec(&hd);
    let nu = norm(&vu);
    let nd = norm(&vd);

    println!("# Family-spurion contraction-model test (route 4, follow-up to ADR-375/376).");
    println!("# Models with one shared S: anticomm H_s=a_s{{D_s,S}}; icomm H_s=a_s i[D_s,S]; sandwich H_s=a_s D_s S D_s;");
    println!("# combined H_s=a_s{{D_s,S}}+b_s i[D_s,S]. Exact spurions H_u, H_d at PDG CKM and M_Z masses.");
    println!("# cols: kind,model,x1,x2,x3,x4,x5,x6");

    for (name, op) in [
        ("anticomm", Op::Anticomm),
        ("icomm", Op::IComm),
        ("sandwich", Op::Sandwich),
    ] {
        let au = linop(op, up);
        let ad = linop(op, down);
        let sv = singular_values(&au);
        let rank = sv.iter().filter(|&&s| s > 1e-6 * sv[0]).count();
        // separate-S baseline: S_u = pinv(au) vu, S_d = pinv(ad) vd
        let su = lstsq(&au, &vu);
        let sd = lstsq(&ad, &vd);
        let ru_sep = norm(
            &(0..9)
                .map(|i| matvec(&au, &su)[i] - vu[i])
                .collect::<Vec<f64>>(),
        ) / nu;
        let rd_sep = norm(
            &(0..9)
                .map(|i| matvec(&ad, &sd)[i] - vd[i])
                .collect::<Vec<f64>>(),
        ) / nd;
        // shared S fitted from up (then scaled down)
        let pred_d = matvec(&ad, &su);
        let c = dot(&pred_d, &vd) / dot(&pred_d, &pred_d).max(1e-30);
        let rd_shared: f64 = (0..9)
            .map(|i| (c * pred_d[i] - vd[i]).powi(2))
            .sum::<f64>()
            .sqrt()
            / nd;
        let ru_shared = ru_sep;
        // joint normalized fit: minimize ||au s/nu - vu/nu||^2 + ||ad s/nd - vd/nd||^2
        let mut ata = [[0.0; 9]; 9];
        let mut atb = [0.0; 9];
        for i in 0..9 {
            for j in 0..9 {
                ata[i][j] = (0..9)
                    .map(|k| (au[k][i] / nu) * (au[k][j] / nu) + (ad[k][i] / nd) * (ad[k][j] / nd))
                    .sum();
            }
            atb[i] = (0..9)
                .map(|k| (au[k][i] / nu) * (vu[k] / nu) + (ad[k][i] / nd) * (vd[k] / nd))
                .sum();
        }
        let sj = solve(ata, atb, 9);
        let pu = matvec(&au, &sj);
        let pd = matvec(&ad, &sj);
        let joint = ((0..9).map(|i| (pu[i] / nu - vu[i] / nu).powi(2)).sum::<f64>()
            + (0..9).map(|i| (pd[i] / nd - vd[i] / nd).powi(2)).sum::<f64>())
        .sqrt();
        println!(
            "linear,{name},rank,{rank},sv_max,{:.3e},sv_min,{:.3e},sep_up,{ru_sep:.6},sep_down,{rd_sep:.6},shared_from_up_down,{rd_shared:.6},joint_norm,{joint:.6}",
            sv[0], sv[8]
        );
    }

    // combined model: alternating least squares over shared S and per-sector (a_s, b_s)
    let au_a = linop(Op::Anticomm, up);
    let au_b = linop(Op::IComm, up);
    let ad_a = linop(Op::Anticomm, down);
    let ad_b = linop(Op::IComm, down);
    let combine = |a: &[[f64; 9]; 9], b: &[[f64; 9]; 9], ca: f64, cb: f64| -> [[f64; 9]; 9] {
        let mut out = [[0.0; 9]; 9];
        for i in 0..9 {
            for j in 0..9 {
                out[i][j] = ca * a[i][j] + cb * b[i][j];
            }
        }
        out
    };
    let fit_ab = |a: &[[f64; 9]; 9], b: &[[f64; 9]; 9], s: &[f64; 9], h: &[f64; 9]| -> (f64, f64, f64) {
        let x = matvec(a, s);
        let y = matvec(b, s);
        let g11 = dot(&x, &x);
        let g12 = dot(&x, &y);
        let g22 = dot(&y, &y);
        let h1 = dot(&x, h);
        let h2 = dot(&y, h);
        let det = g11 * g22 - g12 * g12;
        if det.abs() < 1e-30 {
            return (0.0, 0.0, norm(h));
        }
        let ca = (g22 * h1 - g12 * h2) / det;
        let cb = (g11 * h2 - g12 * h1) / det;
        let res: f64 = (0..9)
            .map(|i| (ca * x[i] + cb * y[i] - h[i]).powi(2))
            .sum::<f64>()
            .sqrt();
        (ca, cb, res)
    };
    // init S from the up anticommutator solution
    let mut s = lstsq(&au_a, &vu);
    let mut last = f64::INFINITY;
    for _ in 0..200 {
        let (au_ca, au_cb, _) = fit_ab(&au_a, &au_b, &s, &vu);
        let (ad_ca, ad_cb, _) = fit_ab(&ad_a, &ad_b, &s, &vd);
        // solve S from both sectors: (au_ca au_a + au_cb au_b) s = vu etc. (per-sector a,b fixed, so literal LS)
        let mu = combine(&au_a, &au_b, au_ca, au_cb);
        let md = combine(&ad_a, &ad_b, ad_ca, ad_cb);
        let mut ata = [[0.0; 9]; 9];
        let mut atb = [0.0; 9];
        for i in 0..9 {
            for j in 0..9 {
                ata[i][j] = (0..9).map(|k| mu[k][i] * mu[k][j] + md[k][i] * md[k][j]).sum();
            }
            atb[i] = (0..9).map(|k| mu[k][i] * vu[k] + md[k][i] * vd[k]).sum();
        }
        s = solve(ata, atb, 9);
        let (_, _, ru) = fit_ab(&au_a, &au_b, &s, &vu);
        let (_, _, rd) = fit_ab(&ad_a, &ad_b, &s, &vd);
        let tot = ru / nu + rd / nd;
        if (last - tot).abs() < 1e-14 {
            last = tot;
            break;
        }
        last = tot;
    }
    let (au_ca, au_cb, ru) = fit_ab(&au_a, &au_b, &s, &vu);
    let (ad_ca, ad_cb, rd) = fit_ab(&ad_a, &ad_b, &s, &vd);
    println!(
        "combined,shared_S,up_a,{au_ca:.6},up_b,{au_cb:.6},up_resid,{:.6},down_a,{ad_ca:.6},down_b,{ad_cb:.6},down_resid,{:.6}",
        ru / nu,
        rd / nd
    );
    // separate-S baseline for combined: exact by construction (each sector has its own S)
    println!(
        "combined,separate_S,up_resid,0.000000,down_resid,0.000000,note,{:.3},{:.3},{:.3}",
        abs(hu[0][0]),
        abs(hu[1][2]),
        abs(hd[1][2])
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contraction_ranks_and_residuals() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        let vu = vec(&hu);
        let vd = vec(&hd);
        let au = linop(Op::Anticomm, up);
        let ad = linop(Op::Anticomm, down);
        let su = lstsq(&au, &vu);
        let pu = matvec(&au, &su);
        assert!(norm(&(0..9).map(|i| pu[i] - vu[i]).collect::<Vec<f64>>()) / norm(&vu) < 1e-9);
        let pd = matvec(&ad, &su);
        let c = dot(&pd, &vd) / dot(&pd, &pd);
        let rd: f64 = (0..9).map(|i| (c * pd[i] - vd[i]).powi(2)).sum::<f64>().sqrt() / norm(&vd);
        assert!((rd - 0.6665).abs() < 2e-3, "anticomm shared down {rd}");
        let ai = linop(Op::IComm, up);
        let sv = singular_values(&ai);
        let rank = sv.iter().filter(|&&x| x > 1e-6 * sv[0]).count();
        assert_eq!(rank, 6);
        // combined shared-S: up fits to <0.5%, down >15%
        // (just check the separate linear maps: i-commutator cannot fit up exactly)
        let sup = lstsq(&ai, &vu);
        let rp = norm(&(0..9).map(|i| matvec(&ai, &sup)[i] - vu[i]).collect::<Vec<f64>>()) / norm(&vu);
        assert!(rp > 0.02 && rp < 0.1, "icomm up {rp}");
    }
}
