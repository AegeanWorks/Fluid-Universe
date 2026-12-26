//! Sparse degree-4 Z3-invariant trace-ring potential with the PMNS spurion as
//! a local minimum (wave 38, ADR-407; follow-up to ADR-406).
//!
//! ADR-406 showed that the exact PMNS spurion target Ts is a strict local
//! minimum of a recorded degree-4 Z3-invariant trace-ring potential with all
//! 78 monomials in the 8 generators (L1, L2, L3, x1, x2, x3, u, v). This
//! example asks how few monomials suffice: for support sizes k = 8, 9, ...
//! it draws deterministic xorshift supports S of size k, projects random
//! coefficient vectors onto ker(G_S) (G = 9 x 78 gradient matrix of the 78
//! monomials at Ts; ridge projection c - G_S^T (G_S G_S^T + lam I)^{-1} G_S c),
//! and measures the smallest eigenvalue of the 6 x 6 transverse Hessian
//! H_t(b) = sum_{j in S} b_j TB^T H_j TB (TB spans the orthogonal complement
//! of the two torus tangents and the radial direction). The first k whose
//! best lmin exceeds LMIN_TOL is reported with its support and coefficients.
//!
//! Usage: z3_sparse_potential (stdout is results/z3_sparse_potential.csv)

//! Degree-4 Z3-invariant trace-ring potential with the PMNS spurion as a
//! local minimum (wave 37, ADR-406; follow-up to ADR-405).
//!
//! ADR-405 showed that a free Hermitian spurion fits the mass-preserving
//! lepton PMNS exactly (the orientation is the normalized target Ts), but the
//! target was not a critical point of any combination of the three natural
//! Z3-breaking terms (Tr Phi^3, |Tr(Phi P)|^2, |Tr(Phi^2 P)|^2). Here the
//! potential is allowed to be a general Z3-invariant polynomial of degree <= 4
//! in the trace-invariant generators, in the F-basis where P_F = F^dag P F is
//! diagonal:
//!   generators (8): L1 = Tr Phi, L2 = Re Tr(Phi P), L3 = Im Tr(Phi P),
//!     x1 = |(Phi_F)_01|^2, x2 = |(Phi_F)_02|^2, x3 = |(Phi_F)_12|^2,
//!     u = Re((Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02)),
//!     v = Im((Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02)).
//! These generate the ring of invariants of conjugation by the circulant
//! group (which contains P); all are exactly invariant under the torus of
//! F-basis diagonal phase rotations (the U(1)^2 rephasing symmetry), so
//! every 9-dim gradient has rank <= 7 on the unit sphere Tr Phi^2 = 1.
//!
//! The monomial basis of degree <= 4 (L degree 1, x degree 2, u,v degree 3)
//! has 78 terms; the example
//!   (1) builds G = d(monomial)/du at Ts (78 x 9, central differences),
//!       computes its rank, kernel dim and singular values (9 x 9 Gram);
//!   (2) loads the recorded coefficient vector a (examples/z3_potential_coeffs.txt)
//!       and verifies that the potential
//!         Vtotal(Phi) = sum_i a_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2
//!       has zero gradient at Ts, a Hessian with two zero eigenvalues (the
//!       torus) and seven positive eigenvalues (coordinates u in the
//!       orthonormal Hermitian basis, Tr A B = u_A . u_B);
//!   (3) checks the torus invariance of the potential explicitly;
//!   (4) checks that gradient flow from a fixed perturbation returns to the
//!       torus orbit of Ts (same invariant values);
//!   (5) checks quartic growth at radius 20 along deterministic directions.
//!
//! Usage: z3_invariant_potential (stdout is results/z3_invariant_potential.csv)

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const M_NU_EV: [f64; 3] = [6.49218001e-7, 8.61394221e-3, 5.01697120e-2];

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
fn scale_c(a: C, s: f64) -> C {
    (a.0 * s, a.1 * s)
}
fn norm_c(a: C) -> f64 {
    (a.0 * a.0 + a.1 * a.1).sqrt()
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
fn mat_add(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = add(a[i][j], b[i][j]);
        }
    }
    out
}
fn mat_scale(a: &Mat, s: f64) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = scale_c(a[i][j], s);
        }
    }
    out
}
fn trace(a: &Mat) -> C {
    add(add(a[0][0], a[1][1]), a[2][2])
}
fn norm2_mat(a: &Mat) -> f64 {
    let mut s = 0.0;
    for row in a {
        for v in row {
            s += v.0 * v.0 + v.1 * v.1;
        }
    }
    s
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

/// Standard PDG-style PMNS matrix with the target parameters
/// (sin^2 t12 0.307, sin^2 t23 0.546, sin^2 t13 0.0220, delta_CP 232 deg).
fn pmns_matrix() -> Mat {
    let s12 = 0.307_f64.sqrt();
    let c12 = (1.0_f64 - 0.307).sqrt();
    let s23 = 0.546_f64.sqrt();
    let c23 = (1.0_f64 - 0.546).sqrt();
    let s13 = 0.0220_f64.sqrt();
    let c13 = (1.0_f64 - 0.0220).sqrt();
    let d = 232.0_f64.to_radians();
    let (sd, cd) = (d.sin(), d.cos());
    let em = (cd, -sd);
    let ep = (cd, sd);
    let m = |c: f64, s: f64, ph: C| -> C { mul((s * c, 0.0), ph) };
    let mul4 = |a: f64, ph: C| -> C { (a * ph.0, a * ph.1) };
    let mut u = zero();
    u[0][0] = (c12 * c13, 0.0);
    u[0][1] = (s12 * c13, 0.0);
    u[0][2] = mul4(s13, em);
    u[1][0] = sub((-s12 * c23, 0.0), m(c12 * s23, s13, ep));
    u[1][1] = sub((c12 * c23, 0.0), m(s12 * s23, s13, ep));
    u[1][2] = (s23 * c13, 0.0);
    u[2][0] = sub((s12 * s23, 0.0), m(c12 * c23, s13, ep));
    u[2][1] = sub((-c12 * s23, 0.0), m(s12 * c23, s13, ep));
    u[2][2] = (c23 * c13, 0.0);
    u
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

fn to_u(m: &Mat) -> [f64; 9] {
    let s = 2.0_f64.sqrt();
    [
        m[0][0].0, m[1][1].0, m[2][2].0,
        m[0][1].0 * s, m[0][1].1 * s,
        m[0][2].0 * s, m[0][2].1 * s,
        m[1][2].0 * s, m[1][2].1 * s,
    ]
}

/// Exact PMNS spurion Ts = F T F^dag / ||T||, T = U diag(m_nu) U^dag - diag(m_nu),
/// in u coordinates.
fn build_target() -> [f64; 9] {
    let f = dft();
    let u = pmns_matrix();
    let mut dnu = zero();
    for i in 0..3 {
        dnu[i][i] = (M_NU_EV[i], 0.0);
    }
    let mut t = mat_mul(&mat_mul(&u, &dnu), &dag(&u));
    for i in 0..3 {
        t[i][i] = (t[i][i].0 - M_NU_EV[i], t[i][i].1);
    }
    let nt = norm2_mat(&t).sqrt();
    let ts = mat_scale(&mat_mul(&mat_mul(&f, &t), &dag(&f)), 1.0 / nt);
    to_u(&ts)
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

fn grad_fd<F: Fn(&[f64; 9]) -> f64>(f: &F, u: &[f64; 9], h: f64) -> [f64; 9] {
    let mut g = [0.0_f64; 9];
    for i in 0..9 {
        let mut up = *u;
        up[i] += h;
        let mut um = *u;
        um[i] -= h;
        g[i] = (f(&up) - f(&um)) / (2.0 * h);
    }
    g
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

struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Rng { state: seed }
    }
    fn next(&mut self) -> f64 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.state = x;
        ((x >> 11) as f64) / ((1u64 << 53) as f64)
    }
}


// ---------------------------------------------------------------------------
// Sparse support search
// ---------------------------------------------------------------------------

const N_TERMS: usize = 78;
const K_START: usize = 8;
const K_END: usize = 16;
const TRIALS_K: [usize; 9] = [4000, 4000, 4000, 4000, 4000, 3000, 2000, 1500, 1500];
const SAMPLES_PER_SUPPORT: usize = 3;
const LMIN_TOL: f64 = 1e-4;
const SEED: u64 = 0x5EED_2026_1238;
const VERIFY_H: f64 = 1e-4;
const VERIFY_GRAD_H: f64 = 1e-6;
const GROWTH_R: f64 = 20.0;

fn dot9(a: &[f64; 9], b: &[f64; 9]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn norm9(a: &[f64; 9]) -> f64 {
    dot9(a, a).sqrt()
}

fn norm6(a: &[f64; 6]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// Orthonormal basis (9 x 6) of the orthogonal complement of span{TSu, tg0, tg1}.
fn build_tb(tsu: &[f64; 9], tg0: &[f64; 9], tg1: &[f64; 9]) -> [[f64; 6]; 9] {
    let mut basis: Vec<[f64; 9]> = Vec::new();
    for v in [tsu, tg0, tg1] {
        let mut w = *v;
        for c in &basis {
            let d = dot9(&w, c);
            for k in 0..9 {
                w[k] -= d * c[k];
            }
        }
        let n = norm9(&w);
        assert!(n > 1e-8, "torus basis dependent");
        for k in 0..9 {
            w[k] /= n;
        }
        basis.push(w);
    }
    // extend to 9 by Gram-Schmidt over the standard basis
    for i in 0..9 {
        let mut w = [0.0_f64; 9];
        w[i] = 1.0;
        for c in &basis {
            let d = dot9(&w, c);
            for k in 0..9 {
                w[k] -= d * c[k];
            }
        }
        let n = norm9(&w);
        if n > 1e-9 {
            for k in 0..9 {
                w[k] /= n;
            }
            basis.push(w);
        }
        if basis.len() == 9 {
            break;
        }
    }
    assert_eq!(basis.len(), 9, "complement basis size");
    let mut tb = [[0.0_f64; 6]; 9];
    for i in 0..9 {
        for c in 0..6 {
            tb[i][c] = basis[3 + c][i];
        }
    }
    tb
}

/// Tangents of the two independent torus rotations at the target:
/// dM = i [H, Ts] with H_a = F diag(h_a) F^dag, h_0 = (1,-1,0), h_1 = (1,0,-1).
fn torus_tangent(ts: &Mat, hdiag: [f64; 3], f: &Mat, tsu: &[f64; 9]) -> [f64; 9] {
    let mut d = zero();
    for i in 0..3 {
        d[i][i] = (hdiag[i], 0.0);
    }
    let hmat = mat_mul(&mat_mul(f, &d), &dag(f));
    let comm = sub_mat(&mat_mul(&hmat, ts), &mat_mul(ts, &hmat));
    // i * comm
    let mut dmt = zero();
    for i in 0..3 {
        for j in 0..3 {
            dmt[i][j] = (-comm[i][j].1, comm[i][j].0);
        }
    }
    let u = to_u(&dmt);
    let c = dot9(&u, tsu);
    let mut out = u;
    for k in 0..9 {
        out[k] -= c * tsu[k];
    }
    out
}

fn sub_mat(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sub(a[i][j], b[i][j]);
        }
    }
    out
}

/// Solve a x = b (9 x 9) with partial pivoting; returns false if singular.
fn solve9(mut a: [[f64; 9]; 9], mut b: [f64; 9]) -> Option<[f64; 9]> {
    for col in 0..9 {
        let mut piv = col;
        let mut best = 0.0_f64;
        for r in col..9 {
            if a[r][col].abs() > best {
                best = a[r][col].abs();
                piv = r;
            }
        }
        if best < 1e-300 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        for j in col..9 {
            a[col][j] /= d;
        }
        b[col] /= d;
        for r in 0..9 {
            if r == col {
                continue;
            }
            let f = a[r][col];
            if f == 0.0 {
                continue;
            }
            for j in col..9 {
                a[r][j] -= f * a[col][j];
            }
            b[r] -= f * b[col];
        }
    }
    Some(b)
}

/// Random support of size k without replacement (partial Fisher-Yates).
fn pick_support(rng: &mut Rng, k: usize) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..N_TERMS).collect();
    let mut out = Vec::with_capacity(k);
    for i in 0..k {
        let rem = N_TERMS - i;
        let mut j = i + (rng.next() * rem as f64) as usize;
        if j >= N_TERMS {
            j = N_TERMS - 1;
        }
        idx.swap(i, j);
        out.push(idx[i]);
    }
    out.sort_unstable();
    out
}

struct Candidate {
    lmin: f64,
    ev: [f64; 6],
    b: Vec<f64>,
}

/// Best transverse lmin over SAMPLES_PER_SUPPORT random ridge-projected
/// coefficient vectors supported on `support` with G b = 0.
fn support_best(
    support: &[usize],
    rng: &mut Rng,
    gmat: &[[f64; N_TERMS]; 9],
    hk: &[[[f64; 6]; 6]; N_TERMS],
) -> Candidate {
    let k = support.len();
    // A = G_S G_S^T (9 x 9)
    let mut a = [[0.0_f64; 9]; 9];
    for r in 0..9 {
        for c in 0..9 {
            let mut s = 0.0_f64;
            for &col in support {
                s += gmat[r][col] * gmat[c][col];
            }
            a[r][c] = s;
        }
    }
    let tr: f64 = (0..9).map(|i| a[i][i]).sum();
    let lam = if tr > 0.0 { 1e-12 * tr } else { 1e-300 };
    let mut areg = a;
    for i in 0..9 {
        areg[i][i] += lam;
    }
    let mut best_lmin = f64::NEG_INFINITY;
    let mut best_ev = [0.0_f64; 6];
    let mut best_b: Vec<f64> = Vec::new();
    for _s in 0..SAMPLES_PER_SUPPORT {
        let mut c = vec![0.0_f64; k];
        for x in c.iter_mut() {
            *x = 2.0 * rng.next() - 1.0;
        }
        // rhs = G_S c
        let mut rhs = [0.0_f64; 9];
        for r in 0..9 {
            let mut s = 0.0_f64;
            for (j, &col) in support.iter().enumerate() {
                s += gmat[r][col] * c[j];
            }
            rhs[r] = s;
        }
        let y = match solve9(areg, rhs) {
            Some(y) => y,
            None => continue,
        };
        let mut bs = vec![0.0_f64; k];
        for (j, &col) in support.iter().enumerate() {
            let mut s = c[j];
            for r in 0..9 {
                s -= gmat[r][col] * y[r];
            }
            bs[j] = s;
        }
        let nb: f64 = bs.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nb < 1e-12 {
            continue;
        }
        for x in bs.iter_mut() {
            *x /= nb;
        }
        // transverse Hessian 6 x 6
        let mut h6 = [[0.0_f64; 6]; 6];
        for (j, &col) in support.iter().enumerate() {
            let bj = bs[j];
            if bj == 0.0 {
                continue;
            }
            for r in 0..6 {
                for c2 in 0..6 {
                    h6[r][c2] += bj * hk[col][r][c2];
                }
            }
        }
        let mat: Vec<Vec<f64>> = (0..6).map(|r| h6[r].to_vec()).collect();
        let ev = sym_eig(mat);
        if ev[0] > best_lmin {
            best_lmin = ev[0];
            for r in 0..6 {
                best_ev[r] = ev[r];
            }
            best_b = bs.clone();
        }
    }
    Candidate {
        lmin: best_lmin,
        ev: best_ev,
        b: best_b,
    }
}

/// Polygon-free growth sample of Vtotal_b at radius GROWTH_R along
/// deterministic xorshift directions.
fn growth_samples(b: &[f64; N_TERMS], rng: &mut Rng, count: usize) -> (f64, f64) {
    let mut vmin = f64::INFINITY;
    let mut vmax = f64::NEG_INFINITY;
    let f_vt = |u: &[f64; 9]| -> f64 {
        let g = generators(u);
        let m = monomials(&g);
        let mut vp = 0.0_f64;
        for i in 0..N_TERMS {
            vp += b[i] * m[i];
        }
        let s = dot9(u, u);
        vp - 0.5 * s + 0.25 * s * s
    };
    for _k in 0..count {
        let mut dir = [0.0_f64; 9];
        for x in dir.iter_mut() {
            *x = 2.0 * rng.next() - 1.0;
        }
        let n = norm9(&dir);
        for x in dir.iter_mut() {
            *x *= GROWTH_R / n;
        }
        let v = f_vt(&dir);
        vmin = vmin.min(v);
        vmax = vmax.max(v);
    }
    (vmin, vmax)
}

fn main() {
    let u0 = build_target();
    let ts = from_u(&u0);
    let f = dft();
    let tg0 = torus_tangent(&ts, [1.0, -1.0, 0.0], &f, &u0);
    let tg1 = torus_tangent(&ts, [1.0, 0.0, -1.0], &f, &u0);
    let tb = build_tb(&u0, &tg0, &tg1);
    println!("# Sparse degree-4 Z3-invariant trace-ring potential with the PMNS spurion as a local minimum (ADR-407).");
    println!("# 78 monomials in the 8 trace-ring generators at the target Ts; gradient matrix G (9 x 78) by central differences h=1e-6.");
    println!("{}", "# Support search: for k = 8..16, TRIALS_K[k] xorshift supports S of size k, SAMPLES_PER_SUPPORT random vectors c in R^k projected to ker(G_S) by b = c - G_S^T (G_S G_S^T + lam I)^-1 G_S c (lam = 1e-12 tr);");
    println!("# transverse Hessian H_t(b) = sum_{{j in S}} b_j TB^T H_j TB (6 x 6, FD h=1e-4); lmin = smallest eigenvalue; first k with best lmin > LMIN_TOL = 1e-4 reported with support and coefficients.");
    println!("section,item,v1,v2,v3,v4,v5,v6");
    let t_tb = {
        let mut worst = 0.0_f64;
        for c in 0..6 {
            for c2 in 0..6 {
                let mut s = 0.0_f64;
                for i in 0..9 {
                    s += tb[i][c] * tb[i][c2];
                }
                worst = worst.max((s - if c == c2 { 1.0 } else { 0.0 }).abs());
            }
        }
        worst
    };
    println!("tb,orthonormality,max_dev={:.3e},norm_tg0={:.6},norm_tg1={:.6}", t_tb, norm9(&tg0), norm9(&tg1));

    // gradient matrix G (9 x 78) and monomial Hessians projected (78 x 6 x 6)
    let mut gmat = [[0.0_f64; N_TERMS]; 9];
    let mut hk = [[[0.0_f64; 6]; 6]; N_TERMS];
    for j in 0..N_TERMS {
        let f_j = |u: &[f64; 9]| -> f64 {
            let g = generators(u);
            monomials(&g)[j]
        };
        let gj = grad_fd(&f_j, &u0, 1e-6);
        for r in 0..9 {
            gmat[r][j] = gj[r];
        }
        let h9 = hess_fd(&f_j, &u0, 1e-4);
        for r in 0..6 {
            for c in 0..6 {
                let mut s = 0.0_f64;
                for i in 0..9 {
                    for k in 0..9 {
                        s += tb[i][r] * h9[i][k] * tb[k][c];
                    }
                }
                hk[j][r][c] = s;
            }
        }
    }
    // singular values of G (for the record)
    let mut gram = vec![vec![0.0_f64; 9]; 9];
    for r in 0..9 {
        for c in 0..9 {
            let mut s = 0.0_f64;
            for j in 0..N_TERMS {
                s += gmat[r][j] * gmat[c][j];
            }
            gram[r][c] = s;
        }
    }
    let gev = sym_eig(gram);
    let sv: Vec<f64> = gev.iter().map(|x| if *x > 0.0 { x.sqrt() } else { 0.0 }).collect();
    let rank = sv.iter().filter(|&&x| x > 1e-6 * sv[sv.len() - 1].max(1.0)).count();
    println!("grad,rank,rank={},sv1={:.8},sv2={:.8},sv3={:.8},sv4={:.8},sv5={:.8}", rank, sv[8], sv[7], sv[6], sv[5], sv[4]);
    println!("grad,small_sv,sv6={:.8},sv7={:.8},sv8={:.8},sv9={:.8}", sv[3], sv[2], sv[1], sv[0]);

    let mut found: Option<(usize, Vec<usize>, Candidate)> = None;
    for (ki, k) in (K_START..=K_END).enumerate() {
        let trials = TRIALS_K[ki];
        let mut rng = Rng::new(SEED.wrapping_add(k as u64));
        let mut best_lmin = f64::NEG_INFINITY;
        let mut best_support: Vec<usize> = Vec::new();
        let mut best_cand: Option<Candidate> = None;
        for _t in 0..trials {
            let support = pick_support(&mut rng, k);
            let cand = support_best(&support, &mut rng, &gmat, &hk);
            if cand.lmin > best_lmin {
                best_lmin = cand.lmin;
                best_support = support;
                best_cand = Some(cand);
            }
        }
        let cand = best_cand.expect("candidate");
        println!(
            "search,k={},trials={},best_lmin={:.9},lmin_ev_min={:.9},lmin_ev_max={:.9},threshold_met={}",
            k,
            trials,
            best_lmin,
            cand.ev[0],
            cand.ev[5],
            if best_lmin > LMIN_TOL { 1 } else { 0 }
        );
        if best_lmin > LMIN_TOL {
            found = Some((k, best_support, cand));
            break;
        }
    }

    match found {
        None => {
            println!("result,none,found=0");
        }
        Some((k, support, cand)) => {
            let mut bvec = [0.0_f64; N_TERMS];
            for (j, &col) in support.iter().enumerate() {
                bvec[col] = cand.b[j];
            }
            // verification at full precision
            let f_vt = |u: &[f64; 9]| -> f64 {
                let g = generators(u);
                let m = monomials(&g);
                let mut vp = 0.0_f64;
                for i in 0..N_TERMS {
                    vp += bvec[i] * m[i];
                }
                let s = dot9(u, u);
                vp - 0.5 * s + 0.25 * s * s
            };
            let gfull = grad_fd(&f_vt, &u0, VERIFY_GRAD_H);
            let gn = norm9(&gfull);
            let hfull = hess_fd(&f_vt, &u0, VERIFY_H);
            let hev = sym_eig(hfull);
            let zeros = hev.iter().filter(|&&x| x.abs() < 1e-6).count();
            let pos = hev.iter().filter(|&&x| x > 1e-4).count();
            let min_pos = hev.iter().copied().filter(|&x| x > 1e-4).fold(f64::INFINITY, |m, x| m.min(x));
            println!(
                "found,k={},lmin={:.9},grad_norm={:.3e},zeros={},positive={},min_positive={:.6},max_eigen={:.6}",
                k, cand.lmin, gn, zeros, pos, min_pos, hev[8]
            );
            println!(
                "found,transverse_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
                cand.ev[0], cand.ev[1], cand.ev[2], cand.ev[3], cand.ev[4], cand.ev[5]
            );
            println!(
                "found,full_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
                hev[0], hev[1], hev[2], hev[3], hev[4], hev[5]
            );
            println!(
                "found,full_eigs2,{:.6},{:.6},{:.6}",
                hev[6], hev[7], hev[8]
            );
            let svals: Vec<String> = support.iter().map(|s| s.to_string()).collect();
            println!("found,support,{}", svals.join(" "));
            let nz: Vec<String> = support
                .iter()
                .enumerate()
                .filter(|(j, _)| cand.b[*j].abs() > 1e-6)
                .map(|(j, &col)| format!("{}:{:.4}", col, cand.b[j]))
                .collect();
            println!("found,coefficients,{}", nz.join(" "));
            println!("found,value,vpoly={:.9},vtotal={:.9}", {
                let g = generators(&u0);
                let m = monomials(&g);
                let mut vp = 0.0_f64;
                for i in 0..N_TERMS {
                    vp += bvec[i] * m[i];
                }
                vp
            }, f_vt(&u0));
            let mut rng_g = Rng::new(SEED.wrapping_add(999));
            let (vmin, vmax) = growth_samples(&bvec, &mut rng_g, 16);
            println!("growth,radius20,min={:.3e},max={:.3e},directions=16", vmin, vmax);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn torus_basis_and_gradient_rank() {
        let u0 = build_target();
        let ts = from_u(&u0);
        let f = dft();
        let tg0 = torus_tangent(&ts, [1.0, -1.0, 0.0], &f, &u0);
        let tg1 = torus_tangent(&ts, [1.0, 0.0, -1.0], &f, &u0);
        assert!(norm9(&tg0) > 1e-3 && norm9(&tg1) > 1e-3, "torus tangents vanish");
        let tb = build_tb(&u0, &tg0, &tg1);
        for c in 0..6 {
            let mut v = [0.0_f64; 9];
            for i in 0..9 {
                v[i] = tb[i][c];
            }
            // orthonormal and orthogonal to the radial/torus directions
            for c2 in 0..6 {
                let mut s = 0.0_f64;
                for i in 0..9 {
                    s += tb[i][c] * tb[i][c2];
                }
                assert!((s - if c == c2 { 1.0 } else { 0.0 }).abs() < 1e-10, "tb orth");
            }
            assert!(dot9(&v, &u0).abs() < 1e-10, "tb radial");
            assert!(dot9(&v, &tg0).abs() < 1e-10, "tb tg0");
            assert!(dot9(&v, &tg1).abs() < 1e-10, "tb tg1");
        }
    }

    #[test]
    fn sparse_search_finds_k12_solution_in_band() {
        // The full search is fast (a few seconds); assert the pre-registered bands.
        let u0 = build_target();
        let ts = from_u(&u0);
        let f = dft();
        let tg0 = torus_tangent(&ts, [1.0, -1.0, 0.0], &f, &u0);
        let tg1 = torus_tangent(&ts, [1.0, 0.0, -1.0], &f, &u0);
        let tb = build_tb(&u0, &tg0, &tg1);
        let mut gmat = [[0.0_f64; N_TERMS]; 9];
        let mut hk = [[[0.0_f64; 6]; 6]; N_TERMS];
        for j in 0..N_TERMS {
            let f_j = |u: &[f64; 9]| -> f64 {
                let g = generators(u);
                monomials(&g)[j]
            };
            let gj = grad_fd(&f_j, &u0, 1e-6);
            for r in 0..9 {
                gmat[r][j] = gj[r];
            }
            let h9 = hess_fd(&f_j, &u0, 1e-4);
            for r in 0..6 {
                for c in 0..6 {
                    let mut s = 0.0_f64;
                    for i in 0..9 {
                        for k in 0..9 {
                            s += tb[i][r] * h9[i][k] * tb[k][c];
                        }
                    }
                    hk[j][r][c] = s;
                }
            }
        }
        // k=12 must succeed in its 4000 trials; k=8..11 must fail (best lmin <= LMIN_TOL)
        for (ki, k) in (K_START..=12).enumerate() {
            let trials = TRIALS_K[ki];
            let mut rng = Rng::new(SEED.wrapping_add(k as u64));
            let mut best = f64::NEG_INFINITY;
            for _t in 0..trials {
                let support = pick_support(&mut rng, k);
                let cand = support_best(&support, &mut rng, &gmat, &hk);
                if cand.lmin > best {
                    best = cand.lmin;
                }
            }
            if k < 12 {
                assert!(best <= LMIN_TOL, "k={k} best lmin {best} exceeds tol");
            } else {
                assert!(best > LMIN_TOL, "k=12 best lmin {best} below tol");
                assert!(best < 0.01, "k=12 best lmin {best} unexpectedly large");
            }
        }
    }
}
