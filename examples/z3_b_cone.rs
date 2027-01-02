//! uni-b-criterion M1 (ADR-441 item 3): the admissible cone of coefficient
//! vectors b at the joint-optimal orientation u_j.
//!
//! Every recorded admissibility condition at u_j is linear or spectrahedral in
//! the coefficient vector b (33 monomials of degree <= 3 in the trace-ring
//! generators, monomial order of examples/z3_joint_global.rs; ||b|| = 1):
//!   - criticality at u_j: G b = 0 with G[i][j] = d M_j(g(u))/du_i at u_j
//!     (9x33, independent of b) - a linear equality block; its kernel is the
//!     26-dim cubic critical family of ADR-411/412;
//!   - Hessian positive definiteness: H(b) = sum_j b_j H_j + 2 u_j u_j^T is
//!     AFFINE in b (H_j = fixed Hessian of the j-th monomial map at u_j; the
//!     radial term -1/2 s + 1/4 s^2 has exact Hessian 2 u u^T at |u| = 1), so
//!     lambda_min(H(b)) > 0 is a spectrahedral (SDP) constraint;
//!   - positive margins vs deep-minimum representatives d_k: c_k . b > 0 with
//!     c_k = M(d_k) - M(u_j) - linear half-spaces.
//! The admissible set is therefore a convex SDP-representable patch of the
//! unit sphere, and any analytic selection criterion (C1 max-lambda_min7,
//! C2 max-margin, C3 depth-ratio, C4 min-support, C5 symmetry-equalization)
//! is an exact optimization over it, not a search.
//!
//! Sections:
//!   (1) fixture verification of the recorded b (norms, criticality, Hessian);
//!   (2) the criticality block: row norms, rank, kernel dimension;
//!   (3) Hessian affinity: H(b) against finite differences at three
//!       deterministic b's and the exact linear-combination identity;
//!   (4) margin half-spaces: c_k norms and recorded-b margins against the
//!       ADR-412 (4 reps) and wave-47 (6 reps) representative sets; the Ts
//!       representative set is parsed and counted (its cone is M3 work).
//!
//! Usage: z3_b_cone (stdout is results/z3_b_cone.csv)

type C = (f64, f64);
type Mat = [[C; 3]; 3];

fn add(a: C, b: C) -> C {
    (a.0 + b.0, a.1 + b.1)
}
fn mul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn conj(a: C) -> C {
    (a.0, -a.1)
}
fn zero() -> Mat {
    [[(0.0, 0.0); 3]; 3]
}
fn mat_mul(a: &Mat, b: &Mat) -> Mat {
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
fn trace(a: &Mat) -> C {
    add(add(a[0][0], a[1][1]), a[2][2])
}

/// Cyclic shift P_{i,i+1} = 1 (mod 3).
fn shift_p() -> Mat {
    let mut p = zero();
    for i in 0..3 {
        p[i][(i + 1) % 3] = (1.0, 0.0);
    }
    p
}

fn dft() -> Mat {
    let mut f = zero();
    let s = (3.0_f64).sqrt();
    for j in 0..3 {
        for k in 0..3 {
            let th = 2.0 * std::f64::consts::PI * (j * k) as f64 / 3.0;
            f[j][k] = (th.cos() / s, th.sin() / s);
        }
    }
    f
}

/// Orthonormal Hermitian coordinates u (Tr A B = u_A . u_B).
fn from_u(u: &[f64; 9]) -> Mat {
    let s = 1.0 / 2.0_f64.sqrt();
    let mut m = zero();
    m[0][0] = (u[0], 0.0);
    m[1][1] = (u[1], 0.0);
    m[2][2] = (u[2], 0.0);
    m[0][1] = (u[3] * s, u[4] * s);
    m[1][0] = (u[3] * s, -u[4] * s);
    m[0][2] = (u[5] * s, u[6] * s);
    m[2][0] = (u[5] * s, -u[6] * s);
    m[1][2] = (u[7] * s, u[8] * s);
    m[2][1] = (u[7] * s, -u[8] * s);
    m
}

/// Trace-ring generators: L1, L2, L3, x1, x2, x3, u, v.
fn generators(u: &[f64; 9]) -> [f64; 8] {
    let f = dft();
    let m = from_u(u);
    let mf = mat_mul(&mat_mul(&dag(&f), &m), &f);
    let l1 = trace(&m).0;
    let tp = trace(&mat_mul(&m, &shift_p()));
    let x1 = {
        let v = mf[0][1];
        v.0 * v.0 + v.1 * v.1
    };
    let x2 = {
        let v = mf[0][2];
        v.0 * v.0 + v.1 * v.1
    };
    let x3 = {
        let v = mf[1][2];
        v.0 * v.0 + v.1 * v.1
    };
    let hol = mul(mul(mf[0][1], mf[1][2]), conj(mf[0][2]));
    [l1, tp.0, tp.1, x1, x2, x3, hol.0, hol.1]
}

/// Monomial basis of degree <= 4 in the generators (78 terms).
fn monomials(g: &[f64; 8]) -> [f64; 78] {
    let l = [g[0], g[1], g[2]];
    let x = [g[3], g[4], g[5]];
    let uu = g[6];
    let vv = g[7];
    let mut m = [0.0_f64; 78];
    let mut k = 0usize;
    for i in 0..3 {
        m[k] = l[i];
        k += 1;
    }
    for i in 0..3 {
        for j in i..3 {
            m[k] = l[i] * l[j];
            k += 1;
        }
    }
    for i in 0..3 {
        m[k] = x[i];
        k += 1;
    }
    for i in 0..3 {
        for j in i..3 {
            for q in j..3 {
                m[k] = l[i] * l[j] * l[q];
                k += 1;
            }
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            m[k] = l[i] * x[j];
            k += 1;
        }
    }
    m[k] = uu;
    k += 1;
    m[k] = vv;
    k += 1;
    for i in 0..3 {
        for j in i..3 {
            for q in j..3 {
                for r in q..3 {
                    m[k] = l[i] * l[j] * l[q] * l[r];
                    k += 1;
                }
            }
        }
    }
    for i in 0..3 {
        for j in i..3 {
            for q in 0..3 {
                m[k] = l[i] * l[j] * x[q];
                k += 1;
            }
        }
    }
    for i in 0..3 {
        for j in i..3 {
            m[k] = x[i] * x[j];
            k += 1;
        }
    }
    for i in 0..3 {
        m[k] = l[i] * uu;
        k += 1;
        m[k] = l[i] * vv;
        k += 1;
    }
    assert_eq!(k, 78);
    m
}

fn hess_fd<F: Fn(&[f64; 9]) -> f64>(f: &F, u: &[f64; 9], h: f64) -> Vec<Vec<f64>> {
    let mut hess = vec![vec![0.0_f64; 9]; 9];
    let f0 = f(u);
    for i in 0..9 {
        for j in i..9 {
            let v = if i == j {
                let mut up = *u;
                up[i] += h;
                let mut um = *u;
                um[i] -= h;
                (f(&up) - 2.0 * f0 + f(&um)) / (h * h)
            } else {
                let mut a = *u;
                a[i] += h;
                a[j] += h;
                let mut b = *u;
                b[i] += h;
                b[j] -= h;
                let mut c = *u;
                c[i] -= h;
                c[j] += h;
                let mut d = *u;
                d[i] -= h;
                d[j] -= h;
                (f(&a) - f(&b) - f(&c) + f(&d)) / (4.0 * h * h)
            };
            hess[i][j] = v;
            hess[j][i] = v;
        }
    }
    hess
}

/// Cyclic Jacobi eigenvalues of a real symmetric matrix, ascending.
#[allow(dead_code)]
fn sym_eig(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _sweep in 0..100 {
        let mut off = 0.0_f64;
        for p in 0..n {
            for q in (p + 1)..n {
                off = off.max(a[p][q].abs());
            }
        }
        if off < 1e-14 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * apq);
                let t = if theta >= 0.0 {
                    1.0 / (theta + (1.0 + theta * theta).sqrt())
                } else {
                    -1.0 / (-theta + (1.0 + theta * theta).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    ev.sort_by(|x, y| x.partial_cmp(y).unwrap());
    ev
}

const N3: usize = 33;
fn monomials3(g: &[f64; 8]) -> [f64; N3] {
    let full = monomials(g);
    let mut out = [0.0_f64; N3];
    out.copy_from_slice(&full[0..N3]);
    out
}

fn dot9(a: &[f64; 9], b: &[f64; 9]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn norm9(a: &[f64; 9]) -> f64 {
    dot9(a, a).sqrt()
}

fn load_joint_fixture() -> ([f64; 9], [f64; N3]) {
    let raw = include_str!("z3_joint_cubic_fixture.txt");
    let mut u = [0.0_f64; 9];
    let mut b = [0.0_f64; N3];
    let mut seen_u = false;
    let mut seen_b = [false; N3];
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts[0] == "u" {
            assert_eq!(parts.len(), 10, "u row width");
            for i in 0..9 {
                u[i] = parts[1 + i].parse().expect("u entry");
            }
            seen_u = true;
        } else if parts[0] == "q" {
            continue;
        } else {
            assert_eq!(parts.len(), 3, "fixture line width");
            let idx: usize = parts[0].parse().expect("fixture index");
            let val: f64 = parts[2].parse().expect("fixture value");
            assert!(idx < N3 && !seen_b[idx], "fixture index {idx}");
            b[idx] = val;
            seen_b[idx] = true;
        }
    }
    assert!(seen_u, "u row missing");
    for i in 0..N3 {
        assert!(seen_b[i], "missing fixture coefficient {i}");
    }
    (u, b)
}

fn vtotal(u: &[f64; 9], b: &[f64; N3]) -> f64 {
    let g = generators(u);
    let m = monomials3(&g);
    let mut vp = 0.0_f64;
    for j in 0..N3 {
        vp += b[j] * m[j];
    }
    let s = dot9(u, u);
    vp - 0.5 * s + 0.25 * s * s
}

/// Load the candidate coefficient vector from examples/z3_joint_global_coeffs.txt.
fn load_global_coeffs() -> [f64; N3] {
    let raw = include_str!("z3_joint_global_coeffs.txt");
    let mut b = [0.0_f64; N3];
    let mut seen = [false; N3];
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts.len(), 3, "fixture line width");
        let idx: usize = parts[0].parse().expect("fixture index");
        let val: f64 = parts[2].parse().expect("fixture value");
        assert!(idx < N3 && !seen[idx], "fixture index {idx}");
        b[idx] = val;
        seen[idx] = true;
    }
    for i in 0..N3 {
        assert!(seen[i], "missing fixture coefficient {i}");
    }
    b
}


const FD_H: f64 = 1e-6;
const FD_H2: f64 = 1e-4;

fn mono_map(u: &[f64; 9]) -> [f64; N3] {
    monomials3(&generators(u))
}

/// Criticality matrix G[i][j] = d M_j(g(u)) / du_i at u0 (central FD).
fn grad_matrix(u0: &[f64; 9]) -> [[f64; N3]; 9] {
    let mut gmat = [[0.0_f64; N3]; 9];
    for i in 0..9 {
        let mut up = *u0;
        up[i] += FD_H;
        let mut um = *u0;
        um[i] -= FD_H;
        let mp = mono_map(&up);
        let mm = mono_map(&um);
        for j in 0..N3 {
            gmat[i][j] = (mp[j] - mm[j]) / (2.0 * FD_H);
        }
    }
    gmat
}

/// Hessian of the j-th monomial map at u0 (central second differences).
fn mono_hess(u0: &[f64; 9], j: usize) -> Vec<Vec<f64>> {
    hess_fd(&|u: &[f64; 9]| mono_map(u)[j], u0, FD_H2)
}

/// Exact Hessian of the radial term -1/2 s + 1/4 s^2 (s = |u|^2) at |u| = 1:
/// d/du_k (-u_i + s u_i) = -delta_ik + 2 u_k u_i + s delta_ik -> 2 u_i u_k.
fn radial_hess(u0: &[f64; 9]) -> Vec<Vec<f64>> {
    let mut h = vec![vec![0.0_f64; 9]; 9];
    for i in 0..9 {
        for k in 0..9 {
            h[i][k] = 2.0 * u0[i] * u0[k];
        }
    }
    h
}

/// H(b) as an affine function of b: sum_j b_j H_j + radial(u0).
fn hess_lin(b: &[f64; N3], hjs: &[Vec<Vec<f64>>], radial: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut h = vec![vec![0.0_f64; 9]; 9];
    for i in 0..9 {
        for k in 0..9 {
            let mut s = radial[i][k];
            for j in 0..N3 {
                s += b[j] * hjs[j][i][k];
            }
            h[i][k] = s;
        }
    }
    h
}

fn mat_max_diff(a: &[Vec<f64>], b: &[Vec<f64>]) -> f64 {
    let mut m = 0.0_f64;
    for i in 0..a.len() {
        for k in 0..a[i].len() {
            m = m.max((a[i][k] - b[i][k]).abs());
        }
    }
    m
}

/// Rank by Gaussian elimination with partial pivoting and an absolute tolerance.
fn row_rank(rows: &mut Vec<Vec<f64>>, ncols: usize, tol: f64) -> usize {
    let mut rank = 0usize;
    let mut col = 0usize;
    let nrows = rows.len();
    while rank < nrows && col < ncols {
        let mut piv = rank;
        for r in rank..nrows {
            if rows[r][col].abs() > rows[piv][col].abs() {
                piv = r;
            }
        }
        if rows[piv][col].abs() <= tol {
            col += 1;
            continue;
        }
        rows.swap(rank, piv);
        let pv = rows[rank][col];
        for r in (rank + 1)..nrows {
            let f = rows[r][col] / pv;
            if f != 0.0 {
                for c in col..ncols {
                    rows[r][c] -= f * rows[rank][c];
                }
            }
        }
        rank += 1;
        col += 1;
    }
    rank
}

/// Parse a rep file: lines "rep <idx> u0 .. u8" (9 orthonormal Hermitian coordinates).
fn load_reps(raw: &str) -> Vec<[f64; 9]> {
    let mut reps: Vec<[f64; 9]> = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "rep", "rep line marker");
        assert_eq!(parts.len(), 11, "rep row width");
        let idx: usize = parts[1].parse().expect("rep index");
        assert_eq!(idx, reps.len(), "rep order");
        let mut u = [0.0_f64; 9];
        for i in 0..9 {
            u[i] = parts[2 + i].parse().expect("rep entry");
        }
        reps.push(u);
    }
    assert!(!reps.is_empty(), "no reps");
    reps
}

fn margin_of(d: &[f64; 9], m0: &[f64; N3], b: &[f64; N3]) -> (f64, f64) {
    let md = mono_map(d);
    let mut cn = 0.0_f64;
    let mut marg = 0.0_f64;
    for j in 0..N3 {
        let c = md[j] - m0[j];
        cn += c * c;
        marg += c * b[j];
    }
    (cn.sqrt(), marg)
}

/// M2 emit mode (uni-b-criterion): dump the linear system for the exact solves -
/// "UJ,u0..u8", "BREC,j,val" x33, "G,i,j,val" x9x33, "HJ,j,i,k,val" x33x9x9,
/// "CK,k,j,val" x6x33 (margin functionals c_k = M(d_k) - M(u_j)).
fn emit_system(u0: &[f64; 9], b: &[f64; N3], gmat: &[[f64; N3]; 9], hjs: &[Vec<Vec<f64>>], reps: &[[f64; 9]], m0: &[f64; N3]) {
    let mut out = String::new();
    out.push_str(&format!("UJ,{}
", u0.iter().map(|x| format!("{:.17e}", x)).collect::<Vec<_>>().join(",")));
    for (j, &bv) in b.iter().enumerate() {
        out.push_str(&format!("BREC,{},{}
", j, format!("{:.17e}", bv)));
    }
    for (i, row) in gmat.iter().enumerate() {
        for (j, &gv) in row.iter().enumerate() {
            if gv != 0.0 {
                out.push_str(&format!("G,{},{},{}
", i, j, format!("{:.17e}", gv)));
            }
        }
    }
    for (j, hj) in hjs.iter().enumerate() {
        for (i, row) in hj.iter().enumerate() {
            for (k, &hv) in row.iter().enumerate() {
                if hv != 0.0 {
                    out.push_str(&format!("HJ,{},{},{},{}
", j, i, k, format!("{:.17e}", hv)));
                }
            }
        }
    }
    for (k, d) in reps.iter().enumerate() {
        let md = mono_map(d);
        for j in 0..N3 {
            let c = md[j] - m0[j];
            if c != 0.0 {
                out.push_str(&format!("CK,{},{},{}
", k, j, format!("{:.17e}", c)));
            }
        }
    }
    print!("{}", out);
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let emit = args.len() > 1 && args[1] == "emit";
    let (u0, _b_recorded) = load_joint_fixture();
    let b = load_global_coeffs();
    let nu0 = norm9(&u0);
    let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
    let v0 = vtotal(&u0, &b);
    println!("# uni-b-criterion M1 (ADR-441 item 3): the admissible cone of coefficient vectors b at u_j.");
    println!("# V(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; 33 monomials (order of examples/z3_joint_global.rs); ||b|| = 1.");
    println!("# Fixtures: examples/z3_joint_cubic_fixture.txt (u_j), examples/z3_joint_global_coeffs.txt (recorded b), examples/z3_global_lift_reps.txt (4 ADR-412 reps), examples/z3_uj_k10_reps6.txt (6 wave-47 reps), examples/z3_ts_global_lift_reps.txt (Ts reps, M3).");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");

    // (1) fixture verification: the recorded b is admissible at u_j.
    let gmat = grad_matrix(&u0);
    let mut gb = [0.0_f64; 9];
    for i in 0..9 {
        let mut s = 0.0_f64;
        for j in 0..N3 {
            s += gmat[i][j] * b[j];
        }
        gb[i] = s;
    }
    let res = norm9(&gb);
    println!(
        "fixture,norm_u={:.12},norm_b={:.12},v_uj={:.9},crit_residual={:.3e}",
        nu0, nb, v0, res
    );

    // (2) the criticality block: row norms, rank, kernel dimension.
    let mut rownorms = [0.0_f64; 9];
    let mut maxabs = 0.0_f64;
    for i in 0..9 {
        let mut s = 0.0_f64;
        for j in 0..N3 {
            s += gmat[i][j] * gmat[i][j];
            maxabs = maxabs.max(gmat[i][j].abs());
        }
        rownorms[i] = s.sqrt();
    }
    let mut rows: Vec<Vec<f64>> = (0..9).map(|i| gmat[i].to_vec()).collect();
    let tol = 1e-9 * maxabs.max(1.0);
    let rank = row_rank(&mut rows, N3, tol);
    println!(
        "criticality,rows=9,cols=33,rank={},kernel_dim={},tol={:.3e},row_norm_max={:.6}",
        rank,
        N3 - rank,
        tol,
        rownorms.iter().cloned().fold(0.0_f64, f64::max)
    );

    // (3) Hessian affinity: H(b) linear representation vs finite differences.
    let hjs: Vec<Vec<Vec<f64>>> = (0..N3).map(|j| mono_hess(&u0, j)).collect();
    let radial = radial_hess(&u0);
    if emit {
        let reps4 = load_reps(include_str!("z3_global_lift_reps.txt"));
        let reps6 = load_reps(include_str!("z3_uj_k10_reps6.txt"));
        let mut reps = reps4.clone();
        reps.extend_from_slice(&reps6[4..6]);
        let m0e = mono_map(&u0);
        emit_system(&u0, &b, &gmat, &hjs, &reps, &m0e);
        return;
    }
    let h_lin = hess_lin(&b, &hjs, &radial);
    let h_fd = hess_fd(&|u: &[f64; 9]| vtotal(u, &b), &u0, FD_H2);
    let dmax = mat_max_diff(&h_fd, &h_lin);
    let ev = sym_eig(h_lin.clone());
    let neg = ev.iter().filter(|&&x| x < -1e-6).count();
    let zeros = ev.iter().filter(|&&x| x.abs() <= 1e-6).count();
    let min_pos = ev.iter().copied().filter(|&x| x > 1e-6).fold(f64::INFINITY, f64::min);
    println!(
        "hessian,neg={},zeros={},pos={},min_pos={:.6},max={:.6},fd_max_diff={:.2e}",
        neg,
        zeros,
        ev.len() - neg - zeros,
        min_pos,
        ev[8],
        dmax
    );
    // exact affinity identity at deterministic points off the sphere constraint
    let mut b_a = [0.0_f64; N3];
    let mut b_b = [0.0_f64; N3];
    b_a[0] = 1.0;
    b_b[31] = 1.0;
    let mut b_m = [0.0_f64; N3];
    for j in 0..N3 {
        b_m[j] = 0.3 * b_a[j] + 0.7 * b_b[j];
    }
    let h_a = hess_lin(&b_a, &hjs, &radial);
    let h_b = hess_lin(&b_b, &hjs, &radial);
    let h_m = hess_lin(&b_m, &hjs, &radial);
    let mut ident = 0.0_f64;
    for i in 0..9 {
        for k in 0..9 {
            ident = ident.max((h_m[i][k] - (0.3 * h_a[i][k] + 0.7 * h_b[i][k])).abs());
        }
    }
    let fd_a = mat_max_diff(&hess_fd(&|u: &[f64; 9]| vtotal(u, &b_a), &u0, FD_H2), &h_a);
    let fd_m = mat_max_diff(&hess_fd(&|u: &[f64; 9]| vtotal(u, &b_m), &u0, FD_H2), &h_m);
    println!(
        "hessian_affine,identity_max_diff={:.3e},fd_a_max_diff={:.2e},fd_m_max_diff={:.2e}",
        ident, fd_a, fd_m
    );

    // (4) margin half-spaces against the recorded representative sets.
    let reps4 = load_reps(include_str!("z3_global_lift_reps.txt"));
    let reps6 = load_reps(include_str!("z3_uj_k10_reps6.txt"));
    let m0 = mono_map(&u0);
    for (name, reps) in [("adr412", &reps4), ("wave47", &reps6)] {
        let mut mn = f64::INFINITY;
        for (k, d) in reps.iter().enumerate() {
            let (cn, marg) = margin_of(d, &m0, &b);
            mn = mn.min(marg);
            println!("margin,set={name},rep={k},c_norm={:.6},margin={:.9}", cn, marg);
        }
        println!("margin_min,set={name},n={},min={:.9}", reps.len(), mn);
    }
    let ts = load_reps(include_str!("z3_ts_global_lift_reps.txt"));
    println!(
        "margin_set_ts,n={},note=target Ts not u_j; its cone is M3 work, not part of this system",
        ts.len()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recorded_b_is_admissible_in_the_cone() {
        let (u0, _) = load_joint_fixture();
        let b = load_global_coeffs();
        assert!((norm9(&u0) - 1.0).abs() < 1e-10, "u norm");
        let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((nb - 1.0).abs() < 1e-10, "norm b {nb}");
        let v0 = vtotal(&u0, &b);
        assert!((v0 + 0.401352713).abs() < 1e-6, "V(u_j) {v0}");
        let gmat = grad_matrix(&u0);
        let mut gb = [0.0_f64; 9];
        for i in 0..9 {
            gb[i] = (0..N3).map(|j| gmat[i][j] * b[j]).sum();
        }
        let res = norm9(&gb);
        assert!(res < 1e-8, "criticality residual {res}");
        let hjs: Vec<Vec<Vec<f64>>> = (0..N3).map(|j| mono_hess(&u0, j)).collect();
        let radial = radial_hess(&u0);
        let h = hess_lin(&b, &hjs, &radial);
        let ev = sym_eig(h.clone());
        let neg = ev.iter().filter(|&&x| x < -1e-6).count();
        let zeros = ev.iter().filter(|&&x| x.abs() <= 1e-6).count();
        assert_eq!(neg, 0, "neg {neg}");
        assert_eq!(zeros, 2, "zeros {zeros}");
        assert!(ev[2] > 1e-4, "lambda_min7 {}", ev[2]);
        assert!((ev[2] - 0.003036).abs() < 2e-4, "lambda_min7 {}", ev[2]);
        let m0 = mono_map(&u0);
        let reps4 = load_reps(include_str!("z3_global_lift_reps.txt"));
        let recorded = [1.467597_f64, 0.662426, 1.114904, 0.709318];
        for (k, d) in reps4.iter().enumerate() {
            let (_, marg) = margin_of(d, &m0, &b);
            assert!(marg > 0.0, "margin {k} {marg}");
            assert!((marg - recorded[k]).abs() < 1e-4, "margin {k} {marg}");
        }
        let reps6 = load_reps(include_str!("z3_uj_k10_reps6.txt"));
        for d in reps6.iter().skip(4) {
            let (_, marg) = margin_of(d, &m0, &b);
            assert!(marg > 0.0, "margin {marg}");
        }
    }

    #[test]
    fn hessian_is_affine_in_b() {
        let (u0, _) = load_joint_fixture();
        let b = load_global_coeffs();
        let hjs: Vec<Vec<Vec<f64>>> = (0..N3).map(|j| mono_hess(&u0, j)).collect();
        let radial = radial_hess(&u0);
        let mut b_a = [0.0_f64; N3];
        let mut b_b = [0.0_f64; N3];
        b_a[0] = 1.0;
        b_b[31] = 1.0;
        let mut b_m = [0.0_f64; N3];
        for j in 0..N3 {
            b_m[j] = 0.3 * b_a[j] + 0.7 * b_b[j];
        }
        let h_a = hess_lin(&b_a, &hjs, &radial);
        let h_b = hess_lin(&b_b, &hjs, &radial);
        let h_m = hess_lin(&b_m, &hjs, &radial);
        let mut ident = 0.0_f64;
        for i in 0..9 {
            for k in 0..9 {
                ident = ident.max((h_m[i][k] - (0.3 * h_a[i][k] + 0.7 * h_b[i][k])).abs());
            }
        }
        assert!(ident < 1e-12, "affine identity {ident}");
        let d_a = mat_max_diff(&hess_fd(&|u: &[f64; 9]| vtotal(u, &b_a), &u0, FD_H2), &h_a);
        let d_b = mat_max_diff(&hess_fd(&|u: &[f64; 9]| vtotal(u, &b_b), &u0, FD_H2), &h_b);
        let d_m = mat_max_diff(&hess_fd(&|u: &[f64; 9]| vtotal(u, &b_m), &u0, FD_H2), &h_m);
        assert!(d_a < 1e-3, "fd a {d_a}");
        assert!(d_b < 1e-3, "fd b {d_b}");
        assert!(d_m < 1e-3, "fd m {d_m}");
    }

    #[test]
    fn criticality_kernel_is_the_26dim_cubic_family() {
        let (u0, _) = load_joint_fixture();
        let gmat = grad_matrix(&u0);
        let mut maxabs = 0.0_f64;
        for i in 0..9 {
            for j in 0..N3 {
                maxabs = maxabs.max(gmat[i][j].abs());
            }
        }
        let mut rows: Vec<Vec<f64>> = (0..9).map(|i| gmat[i].to_vec()).collect();
        let r = row_rank(&mut rows, N3, 1e-9 * maxabs.max(1.0));
        assert_eq!(r, 7, "rank {r}");
    }
}
