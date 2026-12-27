//! Sparse cubic (degree <= 3) Z3-invariant trace-ring potential with the
//! JOINT-OPTIMAL spurion orientation u_j as a strict local minimum: search,
//! then reduction to 10 terms (wave 41, ADR-410).
//!
//! ADR-409 showed that the joint CKM+lepton optimal orientation u_j is a
//! strict local minimum of a 33-monomial cubic trace-ring potential (full 9x9
//! Hessian 2 torus zeros + 7 positive, min 0.027320). This example repeats
//! the sparse search/reduction of ADR-409 at u_j instead of Ts:
//!
//!   (1) search: for support sizes k = 5..16, draw deterministic xorshift
//!       supports S of size k, project random coefficient vectors onto
//!       ker(G_S) (G = 9 x 33 gradient matrix at u_j; ridge projection
//!       b = c - G_S^T (G_S G_S^T + lam I)^-1 G_S c, lam = 1e-12 tr), and
//!       measure the smallest eigenvalue of H7(b) + diag(2,0..0) where H7 is
//!       the 7-dim (radial u_j, 6 transverse) TB7-projected Hessian and
//!       diag(2,0..0) is the radial term Hessian 2 u u^T. The first k whose
//!       best lmin7 exceeds 1e-4 is reported.
//!   (2) reduction: deterministic hill-climb from the found support. Drop
//!       pass: try removing each term (in support order); maximise lmin7 over
//!       ker(G_S) by eigenvector ascent (lr 0.1, 3000 iterations, starts =
//!       current b plus 3 xorshift starts) and accept a drop with lmin7 >
//!       1e-4. Swap pass (after the drop pass fails): try replacing every
//!       term with every monomial not in the support; accept a swap with
//!       lmin7 > current + 1e-5. At most 12 rounds.
//!   (3) verification: full 9x9 Hessian of Vtotal (FD), Vpoly/Vtotal values
//!       and quartic growth at radius 20.
//!
//! Usage: z3_joint_cubic_sparse (stdout is results/z3_joint_cubic_sparse.csv)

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

/// The joint-optimal orientation u_j from examples/z3_joint_cubic_fixture.txt
/// (the `u` line, 9 orthonormal Hermitian coordinates).
fn load_uj() -> [f64; 9] {
    let raw = include_str!("z3_joint_cubic_fixture.txt");
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts[0] == "u" {
            assert_eq!(parts.len(), 10, "u row width");
            let mut u = [0.0_f64; 9];
            for i in 0..9 {
                u[i] = parts[1 + i].parse().expect("u entry");
            }
            return u;
        }
    }
    panic!("u row missing in z3_joint_cubic_fixture.txt");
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


const N3: usize = 33;
const K_SEARCH_START: usize = 5;
const K_SEARCH_END: usize = 16;
const TRIALS_K: [usize; 12] = [4000, 4000, 4000, 4000, 4000, 4000, 4000, 4000, 3000, 2000, 1500, 1500];
const SAMPLES_PER_SUPPORT: usize = 3;
const SEARCH_TOL: f64 = 1e-4;
const SWAP_TOL: f64 = 1e-5;
const MAX_ROUNDS: usize = 12;
const EXTRA_STARTS: usize = 3;
const LR: f64 = 0.1;
const DROP_ITERS: usize = 3000;
const SWAP_ITERS: usize = 1500;
const SEED: u64 = 0x5EED_2026_1241;
const SEED_CTR0: u64 = 4242;
const GROWTH_R: f64 = 20.0;
const FD_GRAD_H: f64 = 1e-6;
const FD_HESS_H: f64 = 1e-4;
const FINAL_SEED_GROWTH: u64 = 0x5EED_2026_1243;

/// The degree <= 3 monomials (first 33 of `monomials`).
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


/// Cyclic Jacobi diagonalisation of a real symmetric n x n matrix with
/// eigenvectors: returns (ev ascending, V) with m = V diag(ev) V^T.
fn sym_eig_vecs(m: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = m.len();
    let mut a = m.to_vec();
    let mut v = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        v[i][i] = 1.0;
    }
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
                for k in 0..n {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut ev: Vec<(f64, usize)> = (0..n).map(|i| (a[i][i], i)).collect();
    ev.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    let evals: Vec<f64> = ev.iter().map(|x| x.0).collect();
    let mut vecs = vec![vec![0.0_f64; n]; n];
    for (newc, &(_, oldc)) in ev.iter().enumerate() {
        for r in 0..n {
            vecs[r][newc] = v[r][oldc];
        }
    }
    (evals, vecs)
}

/// Random support of size k without replacement (partial Fisher-Yates).
fn pick_support(rng: &mut Rng, k: usize) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..N3).collect();
    let mut out = Vec::with_capacity(k);
    for i in 0..k {
        let rem = N3 - i;
        let mut j = i + (rng.next() * rem as f64) as usize;
        if j >= N3 {
            j = N3 - 1;
        }
        idx.swap(i, j);
        out.push(idx[i]);
    }
    out.sort_unstable();
    out
}

/// k x m matrix whose m columns form an orthonormal basis of ker(G_S).
fn kernel_basis(gmat: &[[f64; 78]; 9], support: &[usize]) -> Vec<Vec<f64>> {
    let k = support.len();
    if k == 0 {
        return Vec::new();
    }
    let mut gram = vec![vec![0.0_f64; k]; k];
    for i in 0..k {
        for j in 0..k {
            let mut s = 0.0_f64;
            for r in 0..9 {
                s += gmat[r][support[i]] * gmat[r][support[j]];
            }
            gram[i][j] = s;
        }
    }
    let (ev, vecs) = sym_eig_vecs(&gram);
    let wmax = ev.iter().cloned().fold(0.0_f64, f64::max).max(1e-300);
    let keep: Vec<usize> = (0..k).filter(|&c| ev[c] < 1e-12 * wmax).collect();
    let m = keep.len();
    let mut v = vec![vec![0.0_f64; m]; k];
    for r in 0..k {
        for (nc, &c) in keep.iter().enumerate() {
            v[r][nc] = vecs[r][c];
        }
    }
    v
}

/// Smallest total 7-dim eigenvalue for a full-length coefficient vector
/// restricted to `support` (normalised).
fn lmin7_of_bfull(bf: &[f64; N3], hk7: &[[[f64; 7]; 7]; N3], support: &[usize]) -> f64 {
    let mut n2 = 0.0_f64;
    for &col in support {
        n2 += bf[col] * bf[col];
    }
    let n = n2.sqrt();
    if n < 1e-12 {
        return f64::NEG_INFINITY;
    }
    let mut h = [[0.0_f64; 7]; 7];
    for &col in support {
        let bj = bf[col] / n;
        if bj == 0.0 {
            continue;
        }
        for r in 0..7 {
            for c in 0..7 {
                h[r][c] += bj * hk7[col][r][c];
            }
        }
    }
    h[0][0] += 2.0;
    sym_eig((0..7).map(|r| h[r].to_vec()).collect())[0]
}

struct AscentResult {
    lmin: f64,
    bfull: [f64; N3],
}

/// Eigenvector ascent on lambda_min(H7(b) + RAD) over b in ker(G_S), ||b||=1.
fn opt_ascent(
    gmat: &[[f64; 78]; 9],
    hk7: &[[[f64; 7]; 7]; N3],
    support: &[usize],
    starts: &[[f64; N3]],
    lr: f64,
    iters: usize,
) -> Option<AscentResult> {
    let k = support.len();
    let vb = kernel_basis(gmat, support);
    if vb.is_empty() || vb[0].is_empty() {
        return None;
    }
    let m = vb[0].len();
    let mut best = f64::NEG_INFINITY;
    let mut best_bfull = [0.0_f64; N3];
    for start in starts {
        // c = V^T b_S
        let mut c = vec![0.0_f64; m];
        for (j, &col) in support.iter().enumerate() {
            let bs = start[col];
            if bs != 0.0 {
                for a in 0..m {
                    c[a] += vb[j][a] * bs;
                }
            }
        }
        let n0 = c.iter().map(|x| x * x).sum::<f64>().sqrt();
        if n0 < 1e-12 {
            continue;
        }
        for x in c.iter_mut() {
            *x /= n0;
        }
        for _it in 0..iters {
            // b = V c
            let mut b = vec![0.0_f64; k];
            for j in 0..k {
                let mut s = 0.0_f64;
                for a in 0..m {
                    s += vb[j][a] * c[a];
                }
                b[j] = s;
            }
            // H7 = sum_j b_j hk7[support[j]] + RAD
            let mut h = [[0.0_f64; 7]; 7];
            for (j, &col) in support.iter().enumerate() {
                let bj = b[j];
                if bj == 0.0 {
                    continue;
                }
                for r in 0..7 {
                    for q in 0..7 {
                        h[r][q] += bj * hk7[col][r][q];
                    }
                }
            }
            h[0][0] += 2.0;
            let (_ev, vecs) = sym_eig_vecs(&(0..7).map(|r| h[r].to_vec()).collect::<Vec<_>>());
            // gb_j = v^T hk7[support[j]] v with v = min eigenvector
            let mut gb = vec![0.0_f64; k];
            for (j, &col) in support.iter().enumerate() {
                let mut s = 0.0_f64;
                for r in 0..7 {
                    for q in 0..7 {
                        s += vecs[r][0] * hk7[col][r][q] * vecs[q][0];
                    }
                }
                gb[j] = s;
            }
            // gc = V^T gb
            let mut gc = vec![0.0_f64; m];
            for a in 0..m {
                let mut s = 0.0_f64;
                for j in 0..k {
                    s += vb[j][a] * gb[j];
                }
                gc[a] = s;
            }
            let dot: f64 = (0..m).map(|a| gc[a] * c[a]).sum();
            for a in 0..m {
                gc[a] -= dot * c[a];
            }
            let gn = gc.iter().map(|x| x * x).sum::<f64>().sqrt();
            if gn < 1e-13 {
                break;
            }
            for a in 0..m {
                c[a] += lr * gc[a] / gn;
            }
            let nc = c.iter().map(|x| x * x).sum::<f64>().sqrt();
            for x in c.iter_mut() {
                *x /= nc;
            }
        }
        // final evaluation
        let mut b = vec![0.0_f64; k];
        for j in 0..k {
            let mut s = 0.0_f64;
            for a in 0..m {
                s += vb[j][a] * c[a];
            }
            b[j] = s;
        }
        let mut h = [[0.0_f64; 7]; 7];
        for (j, &col) in support.iter().enumerate() {
            let bj = b[j];
            if bj == 0.0 {
                continue;
            }
            for r in 0..7 {
                for q in 0..7 {
                    h[r][q] += bj * hk7[col][r][q];
                }
            }
        }
        h[0][0] += 2.0;
        let l = sym_eig((0..7).map(|r| h[r].to_vec()).collect())[0];
        if l > best {
            best = l;
            let mut bfull = [0.0_f64; N3];
            for (j, &col) in support.iter().enumerate() {
                bfull[col] = b[j];
            }
            best_bfull = bfull;
        }
    }
    if best == f64::NEG_INFINITY {
        None
    } else {
        Some(AscentResult {
            lmin: best,
            bfull: best_bfull,
        })
    }
}

fn make_starts(support: &[usize], cur_b: &[f64; N3], seed: u64) -> Vec<[f64; N3]> {
    let mut rng = Rng::new(seed);
    let mut out = vec![*cur_b];
    for _ in 0..EXTRA_STARTS {
        let mut bf = [0.0_f64; N3];
        for &i in support {
            bf[i] = 2.0 * rng.next() - 1.0;
        }
        out.push(bf);
    }
    out
}

fn support_str(s: &[usize]) -> String {
    s.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")
}

/// Best total lmin7 over SAMPLES_PER_SUPPORT ridge-projected samples on a
/// support (search phase).
fn support_best_search(
    support: &[usize],
    rng: &mut Rng,
    gmat: &[[f64; 78]; 9],
    hk7: &[[[f64; 7]; 7]; N3],
) -> (f64, [f64; N3]) {
    let k = support.len();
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
    let mut best = f64::NEG_INFINITY;
    let mut best_b = [0.0_f64; N3];
    for _s in 0..SAMPLES_PER_SUPPORT {
        let mut c = vec![0.0_f64; k];
        for x in c.iter_mut() {
            *x = 2.0 * rng.next() - 1.0;
        }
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
        let nb = bs.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nb < 1e-12 {
            continue;
        }
        for x in bs.iter_mut() {
            *x /= nb;
        }
        let mut h = [[0.0_f64; 7]; 7];
        for (j, &col) in support.iter().enumerate() {
            let bj = bs[j];
            if bj == 0.0 {
                continue;
            }
            for r in 0..7 {
                for c2 in 0..7 {
                    h[r][c2] += bj * hk7[col][r][c2];
                }
            }
        }
        h[0][0] += 2.0;
        let ev = sym_eig((0..7).map(|r| h[r].to_vec()).collect());
        if ev[0] > best {
            best = ev[0];
            let mut bfull = [0.0_f64; N3];
            for (j, &col) in support.iter().enumerate() {
                bfull[col] = bs[j];
            }
            best_b = bfull;
        }
    }
    (best, best_b)
}

fn reduce_support(
    gmat: &[[f64; 78]; 9],
    hk7: &[[[f64; 7]; 7]; N3],
    s0: Vec<usize>,
    b0: [f64; N3],
    l0: f64,
) -> (Vec<usize>, [f64; N3], f64, u64) {
    let mut cur_s = s0;
    let mut cur_b = b0;
    let mut cur_l = l0;
    let mut seed_ctr: u64 = SEED_CTR0;
    for outer in 0..MAX_ROUNDS {
        let mut changed = false;
        // drop pass
        for drop in cur_s.clone() {
            let s2: Vec<usize> = cur_s.iter().cloned().filter(|&x| x != drop).collect();
            if kernel_basis(gmat, &s2).first().map_or(true, |row| row.is_empty()) {
                continue;
            }
            seed_ctr = seed_ctr.wrapping_add(1);
            let starts = make_starts(&s2, &cur_b, seed_ctr);
            if let Some(res) = opt_ascent(gmat, hk7, &s2, &starts, LR, DROP_ITERS) {
                if res.lmin > SEARCH_TOL {
                    cur_s = s2;
                    cur_b = res.bfull;
                    cur_l = lmin7_of_bfull(&cur_b, hk7, &cur_s);
                    println!(
                        "drop,term={},k={},lmin={:.9},support={}",
                        drop,
                        cur_s.len(),
                        cur_l,
                        support_str(&cur_s)
                    );
                    changed = true;
                    break;
                }
            }
        }
        if changed {
            continue;
        }
        // swap pass
        'swap: for drop in cur_s.clone() {
            for add in 0..N3 {
                if cur_s.contains(&add) {
                    continue;
                }
                let mut s2: Vec<usize> = cur_s.iter().cloned().filter(|&x| x != drop).collect();
                s2.push(add);
                s2.sort_unstable();
                if kernel_basis(gmat, &s2).first().map_or(true, |row| row.is_empty()) {
                    continue;
                }
                seed_ctr = seed_ctr.wrapping_add(1);
                let starts = make_starts(&s2, &cur_b, seed_ctr);
                if let Some(res) = opt_ascent(gmat, hk7, &s2, &starts, LR, SWAP_ITERS) {
                    if res.lmin > cur_l + SWAP_TOL {
                        cur_s = s2;
                        cur_b = res.bfull;
                        cur_l = lmin7_of_bfull(&cur_b, hk7, &cur_s);
                        println!(
                            "swap,{}->{},k={},lmin={:.9},support={}",
                            drop,
                            add,
                            cur_s.len(),
                            cur_l,
                            support_str(&cur_s)
                        );
                        changed = true;
                        break 'swap;
                    }
                }
            }
        }
        if !changed {
            println!("converged,round={},seed_ctr={}", outer, seed_ctr);
            break;
        }
    }
    (cur_s, cur_b, cur_l, seed_ctr)
}

fn main() {
    let u0 = load_uj();
    let ts = from_u(&u0);
    let f = dft();
    let tg0 = torus_tangent(&ts, [1.0, -1.0, 0.0], &f, &u0);
    let tg1 = torus_tangent(&ts, [1.0, 0.0, -1.0], &f, &u0);
    let tb6 = build_tb(&u0, &tg0, &tg1);
    let mut tb7 = [[0.0_f64; 7]; 9];
    for i in 0..9 {
        tb7[i][0] = u0[i];
        for c in 0..6 {
            tb7[i][1 + c] = tb6[i][c];
        }
    }
    let mut gmat = [[0.0_f64; 78]; 9];
    let mut hk7 = [[[0.0_f64; 7]; 7]; N3];
    for j in 0..N3 {
        let f_j = |u: &[f64; 9]| -> f64 {
            let g = generators(u);
            monomials3(&g)[j]
        };
        let gj = grad_fd(&f_j, &u0, FD_GRAD_H);
        for r in 0..9 {
            gmat[r][j] = gj[r];
        }
        let h9 = hess_fd(&f_j, &u0, FD_HESS_H);
        for r in 0..7 {
            for c in 0..7 {
                let mut s = 0.0_f64;
                for i in 0..9 {
                    for k in 0..9 {
                        s += tb7[i][r] * h9[i][k] * tb7[k][c];
                    }
                }
                hk7[j][r][c] = s;
            }
        }
    }
    println!("# Sparse cubic (degree <= 3) Z3-invariant trace-ring potential with the JOINT-OPTIMAL spurion orientation u_j as a strict local minimum (ADR-410).");
    println!("# 33 monomials of degree <= 3 in the trace-ring generators (L, LL, x, LLL, Lx, u, v); G (9 x 33) and the 7-dim TB7-projected Hessians HK7 by central differences at u_j (h=1e-6 / 1e-4).");
    println!("# H7(b) = sum_j b_j HK7[j] + diag(2,0,0,0,0,0,0); lmin7 = smallest eigenvalue. Search: xorshift supports S of size k=5..16, 3 ridge-projected samples per support (lam = 1e-12 tr), first k with best lmin7 > 1e-4 wins.");
    println!("# Reduction: drop pass (remove each term; eigenvector ascent on lambda_min over ker(G_S), lr 0.1, 3000 iters, starts = current b + 3 xorshift starts; accept lmin7 > 1e-4); swap pass (replace term i by j not in S; 1500 iters; accept lmin7 > current + 1e-5); at most 12 rounds.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");
    let mut found: Option<(usize, Vec<usize>, [f64; N3], f64)> = None;
    for (ki, k) in (K_SEARCH_START..=K_SEARCH_END).enumerate() {
        let trials = TRIALS_K[ki];
        let mut rng = Rng::new(SEED.wrapping_add(k as u64));
        let mut best_l = f64::NEG_INFINITY;
        let mut best_s: Vec<usize> = Vec::new();
        let mut best_b = [0.0_f64; N3];
        for _t in 0..trials {
            let support = pick_support(&mut rng, k);
            let (l, b) = support_best_search(&support, &mut rng, &gmat, &hk7);
            if l > best_l {
                best_l = l;
                best_s = support;
                best_b = b;
            }
        }
        println!("search,k={},trials={},best_lmin={:.9}", k, trials, best_l);
        if best_l > SEARCH_TOL {
            found = Some((k, best_s, best_b, best_l));
            break;
        }
    }
    let (k0, s0, b0, l0) = found.expect("no sparse cubic support found");
    println!(
        "found,k={},lmin={:.9},support={}",
        k0,
        l0,
        support_str(&s0)
    );
    let (fs, fb, fl, seed_ctr_final) = reduce_support(&gmat, &hk7, s0, b0, l0);
    println!(
        "final,support,k={},lmin={:.9},support={},seed_ctr={}",
        fs.len(),
        fl,
        support_str(&fs),
        seed_ctr_final
    );
    let nz: Vec<String> = fs
        .iter()
        .filter(|&&col| fb[col].abs() > 1e-9)
        .map(|&col| format!("{}:{:.6}", col, fb[col]))
        .collect();
    println!("final,coeffs,{}", nz.join(" "));

    // verification: full 9x9 Hessian of Vtotal with the final coefficients
    let f_vt = |u: &[f64; 9]| -> f64 {
        let g = generators(u);
        let m = monomials3(&g);
        let mut vp = 0.0_f64;
        for j in 0..N3 {
            vp += fb[j] * m[j];
        }
        let s = dot9(u, u);
        vp - 0.5 * s + 0.25 * s * s
    };
    let gfull = grad_fd(&f_vt, &u0, FD_GRAD_H);
    let gn = norm9(&gfull);
    let hfull = hess_fd(&f_vt, &u0, FD_HESS_H);
    let hev = sym_eig(hfull);
    let negative = hev.iter().filter(|&&x| x < -1e-6).count();
    let zeros = hev.iter().filter(|&&x| x.abs() <= 1e-6).count();
    let positive = hev.iter().filter(|&&x| x > 1e-4).count();
    let min_pos = hev.iter().copied().filter(|&x| x > 1e-4).fold(f64::INFINITY, |m, x| m.min(x));
    let mut vp0 = 0.0_f64;
    {
        let g = generators(&u0);
        let m = monomials3(&g);
        for j in 0..N3 {
            vp0 += fb[j] * m[j];
        }
    }
    println!(
        "verify,summary,grad_norm={:.3e},neg={},zeros={},pos={},min_pos={:.6},max={:.6},vpoly={:.9},vtotal={:.9}",
        gn, negative, zeros, positive, min_pos, hev[8], vp0, f_vt(&u0)
    );
    println!(
        "verify,full_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        hev[0], hev[1], hev[2], hev[3], hev[4], hev[5], hev[6], hev[7], hev[8]
    );
    let mut rng_g = Rng::new(FINAL_SEED_GROWTH);
    let mut vmin = f64::INFINITY;
    let mut vmax = f64::NEG_INFINITY;
    for _k in 0..16 {
        let mut dir = [0.0_f64; 9];
        for x in dir.iter_mut() {
            *x = 2.0 * rng_g.next() - 1.0;
        }
        let n = norm9(&dir);
        for x in dir.iter_mut() {
            *x *= GROWTH_R / n;
        }
        let v = f_vt(&dir);
        vmin = vmin.min(v);
        vmax = vmax.max(v);
    }
    println!("growth,radius20,min={:.3e},max={:.3e},directions=16", vmin, vmax);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sym_eig_vecs_reconstructs_random_symmetric() {
        // deterministic pseudo-random symmetric 7x7
        let mut rng = Rng::new(0xBEEF);
        let n = 7;
        let mut a = vec![vec![0.0_f64; n]; n];
        for i in 0..n {
            for j in i..n {
                let v = 2.0 * rng.next() - 1.0;
                a[i][j] = v;
                a[j][i] = v;
            }
        }
        let (ev, v) = sym_eig_vecs(&a);
        for i in 1..n {
            assert!(ev[i - 1] <= ev[i] + 1e-12, "ev not ascending");
        }
        // V^T V = I
        for i in 0..n {
            for j in 0..n {
                let mut s = 0.0_f64;
                for r in 0..n {
                    s += v[r][i] * v[r][j];
                }
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((s - want).abs() < 1e-9, "V^T V ({i},{j}) {s}");
            }
        }
        // V diag(ev) V^T = a
        let mut worst = 0.0_f64;
        for i in 0..n {
            for j in 0..n {
                let mut s = 0.0_f64;
                for r in 0..n {
                    s += v[i][r] * ev[r] * v[j][r];
                }
                worst = worst.max((s - a[i][j]).abs());
            }
        }
        assert!(worst < 1e-9, "reconstruction error {worst}");
    }

    #[test]
    fn final_support_kernel_is_orthogonal_to_gradient() {
        let u0 = load_uj();
        let mut gmat = [[0.0_f64; 78]; 9];
        for j in 0..N3 {
            let f_j = |u: &[f64; 9]| -> f64 {
                let g = generators(u);
                monomials3(&g)[j]
            };
            let gj = grad_fd(&f_j, &u0, 1e-6);
            for r in 0..9 {
                gmat[r][j] = gj[r];
            }
        }
        let support = [4usize, 6, 7, 9, 10, 13, 20, 27, 31, 32];
        let vb = kernel_basis(&gmat, &support);
        assert!(!vb.is_empty() && !vb[0].is_empty(), "empty kernel basis");
        let m = vb[0].len();
        assert_eq!(support.len() - m, 7, "support rank should be 7 (kernel dim {} )", m);
        for a in 0..m {
            // b = V[:,a]; ||G_S b|| small
            let mut nrm = 0.0_f64;
            for r in 0..9 {
                let mut s = 0.0_f64;
                for (j, &col) in support.iter().enumerate() {
                    s += gmat[r][col] * vb[j][a];
                }
                nrm += s * s;
            }
            assert!(nrm.sqrt() < 1e-7, "G_S V col {a} norm {nrm}");
        }
    }
}
