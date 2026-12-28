//! Second-generation drop scan at the joint orientation u_j and the leptonic
//! orientation Ts (wave 49, ADR-418; follow-up to ADR-417).
//!
//! ADR-417 reduced the recorded sparse lifts by one term (41 first-generation
//! reductions, examples/z3_drop_candidates.txt) and showed the two smallest
//! recorded lifts (u_j k11, Ts ts10) to be one-term irreducible. This example
//! scans the next generation:
//!
//!   (1) setup: both targets (u_j fixture; Ts build_target), kernels, reps;
//!   (2) the six minimum-size first-generation reductions (u_j 11 terms:
//!       k12a_d18, k12b_d18, k12c_d25, k12c_d28; Ts 10 terms: ts11_d9,
//!       ts11_d28): one `min6drop` line per single-term drop support (dim,
//!       n_pd, best_lmin, best_pd_margin, n_ok, best_any_margin; DROP2_DIRS
//!       Gaussian directions, xorshift seed DROP2_SEED_BASE + 100 ci + di)
//!       and one `min6` summary line per reduction;
//!   (3) the 140 second-generation reductions found by the numpy/jax prototype
//!       (examples/z3_drop2_candidates.txt: 132 at u_j, 8 at Ts; effective
//!       sizes u_j 11 (16), 12 (28), 13 (29), 14 (59); Ts 10 (8)): fixture
//!       line, hessian line, margins line; seed-s1 flow test for all 140 and
//!       seeds s2, s3 plus cluster listings for the 24 that reach the minimum
//!       support sizes (u_j 11 terms, Ts 10 terms).
//!
//! Usage: z3_drop2 (stdout is results/z3_drop2.csv)

//! One-term (drop-one-term) support reductions of the recorded sparse cubic
//! Z3-invariant trace-ring potentials at the joint orientation u_j and the
//! leptonic orientation Ts (wave 48, ADR-417; follow-up to ADR-412..416).
//!
//! ADR-413..416 recorded sparse lifts at u_j (support sizes 11..16; nine lifts:
//! k11, k12a, k12b, k12c, k13a, k13b, k14, k15, k16) and at Ts (sizes 10..13;
//! four lifts: ts10..ts13). This example asks whether those lifts reduce by one
//! term: for every recorded lift and every monomial d in its support, take the
//! drop support S\{d}, build its critical family at the target (kernel of the
//! gradient matrix intersected with S\{d}), sample DROP_DIRS Gaussian
//! directions and count positive-definite ones (lambda_min7 > 1e-4), the best
//! lambda_min7, the best PD margin against the target's representatives (u_j:
//! 4 reps examples/z3_global_lift_reps.txt; Ts: 23 reps
//! examples/z3_ts_global_lift_reps.txt), the number of PD+margin directions
//! (n_ok) and the best unrestricted margin.
//!
//! Sections:
//!   (1) setup: both targets (u_j from examples/z3_joint_cubic_fixture.txt;
//!       Ts by build_target), rank, orthonormal kernel K (33x26) by
//!       Gram-Schmidt, orth_dev, representative counts and norm deviations;
//!       u_j global cubic (examples/z3_joint_global_coeffs.txt) V0, lmin7 and
//!       margins vs the 4 reps;
//!   (2) lifts: the 13 recorded sparse lifts loaded from
//!       examples/z3_min_support_coeffs.txt (u_j, 6), examples/
//!       z3_sparse_global_coeffs.txt (u_j, 3) and examples/
//!       z3_ts_sparse_lift_coeffs.txt (Ts, 4); per lift: target, k, ||b||,
//!       ||G b||, V0, lmin7;
//!   (3) drop scan: one `drop` line per drop support (target, lift, k, drop,
//!       dim, n_pd, best_lmin, best_pd_margin, n_ok, best_any_margin) and one
//!       `summary` line per lift (n_drops, n_pd_drops, n_ok_drops,
//!       best_pd_margin);
//!   (4) the 41 GLOBAL candidates found by the numpy/jax prototype drop search
//!       (examples/z3_drop_candidates.txt: 33 at u_j, 8 at Ts; targets and
//!       actual supports given per line): fixture line, hessian line, margins
//!       line, and flow lines. All 41 get the seed-0x5EED_2026_1244 flow test
//!       (200 starts, ITERS=3000, lr=0.05); the six minimum-size reductions
//!       (4 at u_j with 11 terms, 2 at Ts with 10 terms) also get seeds 0x1111
//!       and 0x2222 and their cluster listings.
//!
//! Usage: z3_drop_reduce (stdout is results/z3_drop_reduce.csv)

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
#[allow(dead_code)]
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
#[allow(dead_code)]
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


const N3: usize = 33;
const N_STARTS: usize = 200;
const ITERS: usize = 3000;
const LR: f64 = 0.05;
#[allow(dead_code)]
const SEED: u64 = 0x5EED_2026_1242;
const FD_H: f64 = 1e-6;
const FLAT_TOL: f64 = 1e-12;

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

#[allow(dead_code)]
fn norm6(a: &[f64; 6]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// Orthonormal basis (9 x 6) of the orthogonal complement of span{TSu, tg0, tg1}.

fn gauss(rng: &mut Rng) -> f64 {
    let u1 = rng.next().max(1e-300);
    let u2 = rng.next();
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

fn gram_schmidt_add(basis: &mut Vec<Vec<f64>>, v: &[f64]) -> bool {
    let mut w: Vec<f64> = v.to_vec();
    for _pass in 0..2 {
        for b in basis.iter() {
            let d: f64 = w.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
            for (x, y) in w.iter_mut().zip(b.iter()) {
                *x -= d * y;
            }
        }
    }
    let n: f64 = w.iter().map(|x| x * x).sum::<f64>().sqrt();
    if n > 1e-9 {
        for x in w.iter_mut() {
            *x /= n;
        }
        basis.push(w);
        true
    } else {
        false
    }
}

/// 9 rows of length 33: row i holds dM_j/du_i at u0 (FD h = 1e-6).
fn monomial_grads(u0: &[f64; 9]) -> Vec<Vec<f64>> {
    let mut g = vec![vec![0.0_f64; N3]; 9];
    for j in 0..N3 {
        let f = |x: &[f64; 9]| -> f64 {
            let gg = generators(x);
            monomials3(&gg)[j]
        };
        let gr = grad_fd(&f, u0, FD_H);
        for i in 0..9 {
            g[i][j] = gr[i];
        }
    }
    g
}

/// Orthonormal basis of ker(G) in R^33 (26 vectors of length 33).
fn kernel_basis(g: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for row in g.iter() {
        gram_schmidt_add(&mut basis, row);
    }
    let rank = basis.len();
    let mut comp: Vec<Vec<f64>> = Vec::new();
    for j in 0..N3 {
        if basis.len() == N3 {
            break;
        }
        let mut e = vec![0.0_f64; N3];
        e[j] = 1.0;
        if gram_schmidt_add(&mut basis, &e) {
            comp.push(basis[basis.len() - 1].clone());
        }
    }
    assert_eq!(rank, 7, "gradient rank");
    assert_eq!(comp.len(), N3 - rank, "kernel dim");
    comp
}

/// Orthonormal basis (in R^26) of {c : K[not in support] c = 0}, i.e. the
/// critical family at u_j supported on `support`.
fn support_family(kbasis: &[Vec<f64>], support: &[usize]) -> Vec<Vec<f64>> {
    let nk = kbasis.len();
    let mut in_s = vec![false; N3];
    for &s in support {
        in_s[s] = true;
    }
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for i in 0..N3 {
        if in_s[i] {
            continue;
        }
        let row: Vec<f64> = (0..nk).map(|k| kbasis[k][i]).collect();
        gram_schmidt_add(&mut basis, &row);
    }
    let mut comp: Vec<Vec<f64>> = Vec::new();
    for k in 0..nk {
        if basis.len() == nk {
            break;
        }
        let mut e = vec![0.0_f64; nk];
        e[k] = 1.0;
        if gram_schmidt_add(&mut basis, &e) {
            comp.push(basis[basis.len() - 1].clone());
        }
    }
    comp
}

fn sample_b(kbasis: &[Vec<f64>], c_basis: &[Vec<f64>], rng: &mut Rng) -> Vec<f64> {
    let nk = kbasis.len();
    let d = c_basis.len();
    let mut z = vec![0.0_f64; d];
    for x in z.iter_mut() {
        *x = gauss(rng);
    }
    let zn = z.iter().map(|x| x * x).sum::<f64>().sqrt();
    for x in z.iter_mut() {
        *x /= zn;
    }
    let mut c = vec![0.0_f64; nk];
    for (di, cb) in c_basis.iter().enumerate() {
        for k in 0..nk {
            c[k] += z[di] * cb[k];
        }
    }
    let mut b = vec![0.0_f64; N3];
    for k in 0..nk {
        for i in 0..N3 {
            b[i] += c[k] * kbasis[k][i];
        }
    }
    b
}

fn hess_monomials(u0: &[f64; 9]) -> Vec<Vec<Vec<f64>>> {
    let mut out = Vec::with_capacity(N3);
    for j in 0..N3 {
        let f = |x: &[f64; 9]| -> f64 {
            let gg = generators(x);
            monomials3(&gg)[j]
        };
        out.push(hess_fd(&f, u0, 1e-4));
    }
    out
}

fn sym_hess(b: &[f64], u0: &[f64; 9], h3: &[Vec<Vec<f64>>]) -> Vec<Vec<f64>> {
    let mut h = vec![vec![0.0_f64; 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            let mut s = 0.0_f64;
            for k in 0..N3 {
                s += b[k] * h3[k][i][j];
            }
            h[i][j] = s + 2.0 * u0[i] * u0[j];
        }
    }
    h
}

fn lmin7(b: &[f64], u0: &[f64; 9], h3: &[Vec<Vec<f64>>]) -> f64 {
    let ev = sym_eig(sym_hess(b, u0, h3));
    ev[2]
}

fn monos_at(x: &[f64; 9]) -> [f64; N3] {
    let g = generators(x);
    monomials3(&g)
}

fn vtotal_slice(u: &[f64; 9], b: &[f64]) -> f64 {
    let m = monos_at(u);
    let mut vp = 0.0_f64;
    for j in 0..N3 {
        vp += b[j] * m[j];
    }
    let s = dot9(u, u);
    vp - 0.5 * s + 0.25 * s * s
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

fn rand_start(rng: &mut Rng) -> [f64; 9] {
    let mut u = [0.0_f64; 9];
    for x in u.iter_mut() {
        *x = 2.0 * rng.next() - 1.0;
    }
    let n = norm9(&u);
    for x in u.iter_mut() {
        *x /= n;
    }
    u
}

fn flow_loop<F: Fn(&[f64; 9]) -> f64>(u: &mut [f64; 9], f: &F, iters: usize) -> f64 {
    let mut gap = 0.0_f64;
    for _it in 0..iters {
        let g = grad_fd(f, u, FD_H);
        let gu = dot9(&g, u);
        let mut gt = [0.0_f64; 9];
        for i in 0..9 {
            gt[i] = g[i] - gu * u[i];
        }
        gap = norm9(&gt);
        if gap < FLAT_TOL {
            break;
        }
        let step = LR / gap.max(1.0);
        for i in 0..9 {
            u[i] -= step * gt[i];
        }
        let un = norm9(u);
        for x in u.iter_mut() {
            *x /= un;
        }
    }
    gap
}

fn run_starts<F: Fn(&[f64; 9]) -> f64>(
    f: &F,
    seed: u64,
    iters: usize,
) -> Vec<([f64; 9], f64, f64)> {
    let mut rng = Rng::new(seed);
    let mut out = Vec::with_capacity(N_STARTS);
    for _s in 0..N_STARTS {
        let mut u = rand_start(&mut rng);
        let gap = flow_loop(&mut u, f, iters);
        let v = f(&u);
        out.push((u, v, gap));
    }
    out
}

fn report_clusters(prefix: &str, vals: &[f64], tol: f64) {
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut i = 0usize;
    while i < v.len() {
        let start = v[i];
        let mut j = i;
        let mut sum = 0.0_f64;
        while j < v.len() && (v[j] - start).abs() < tol {
            sum += v[j];
            j += 1;
        }
        let cnt = j - i;
        println!(
            "{prefix},cluster,v_mean={:.6},v_min={:.6},n={}",
            sum / cnt as f64,
            start,
            cnt
        );
        i = j;
    }
}



const CLUSTER_TOL: f64 = 5e-4;
const FLOW_SEED: u64 = 0x5EED_2026_1244;
const MIN_TERMS_UJ: usize = 11;
const MIN_TERMS_TS: usize = 10;

fn rep_deltas_vec(u0: &[f64; 9], reps: &[[f64; 9]]) -> Vec<Vec<f64>> {
    let m0 = monos_at(u0);
    reps.iter()
        .map(|r| {
            let mr = monos_at(r);
            (0..N3).map(|i| mr[i] - m0[i]).collect()
        })
        .collect()
}

fn load_reps_vec(raw: &str) -> Vec<[f64; 9]> {
    let mut reps: Vec<[f64; 9]> = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "rep", "rep line");
        let idx: usize = parts[1].parse().expect("rep index");
        assert_eq!(idx, reps.len(), "rep order");
        assert_eq!(parts.len(), 11, "rep width");
        let mut r = [0.0_f64; 9];
        for i in 0..9 {
            r[i] = parts[2 + i].parse().expect("rep entry");
        }
        reps.push(r);
    }
    assert!(!reps.is_empty(), "no reps");
    reps
}

struct Cand {
    name: String,
    target: usize,
    support: Vec<usize>,
    b: Vec<f64>,
}

/// Parse `cand <name> [target <uj|ts>] support <idx...>` / `... coeffs <33 values>`
/// lines. `default_target` is used when a line has no explicit target field.
fn load_cand_fixture(raw: &str, default_target: usize) -> Vec<Cand> {
    let mut cands: Vec<Cand> = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "cand", "cand prefix");
        let name = parts[1].to_string();
        let mut idx = 2usize;
        let mut target = default_target;
        if parts[idx] == "target" {
            target = match parts[idx + 1] {
                "uj" => 0usize,
                "ts" => 1usize,
                other => panic!("target {other}"),
            };
            idx += 2;
        }
        let pos = cands.iter().position(|c| c.name == name);
        if parts[idx] == "support" {
            let support: Vec<usize> = parts[idx + 1..]
                .iter()
                .map(|s| s.parse().expect("support index"))
                .collect();
            if let Some(i) = pos {
                cands[i].target = target;
                cands[i].support = support;
            } else {
                cands.push(Cand {
                    name,
                    target,
                    support,
                    b: vec![0.0; N3],
                });
            }
        } else {
            assert_eq!(parts[idx], "coeffs", "cand field");
            assert_eq!(parts.len(), idx + 1 + N3, "coeffs width");
            let b: Vec<f64> = parts[idx + 1..]
                .iter()
                .map(|s| s.parse().expect("coeff"))
                .collect();
            if let Some(i) = pos {
                cands[i].b = b;
            } else {
                cands.push(Cand {
                    name,
                    target,
                    support: Vec::new(),
                    b,
                });
            }
        }
    }
    for c in cands.iter() {
        assert!(
            !c.support.is_empty() && c.b.iter().any(|x| *x != 0.0),
            "candidate {}",
            c.name
        );
    }
    cands
}

struct Target {
    name: &'static str,
    u: [f64; 9],
    g: Vec<Vec<f64>>,
    k: Vec<Vec<f64>>,
    h3: Vec<Vec<Vec<f64>>>,
    reps: Vec<[f64; 9]>,
    deltas: Vec<Vec<f64>>,
}

fn build_ctx(name: &'static str, u: [f64; 9], reps: Vec<[f64; 9]>) -> Target {
    let g = monomial_grads(&u);
    let k = kernel_basis(&g);
    let h3 = hess_monomials(&u);
    let deltas = rep_deltas_vec(&u, &reps);
    Target {
        name,
        u,
        g,
        k,
        h3,
        reps,
        deltas,
    }
}

fn orth_dev(k: &[Vec<f64>]) -> f64 {
    let nkb = k.len();
    let mut dev = 0.0_f64;
    for a in 0..nkb {
        for c in 0..nkb {
            let d: f64 = (0..N3).map(|i| k[a][i] * k[c][i]).sum();
            let want = if a == c { 1.0 } else { 0.0 };
            dev = dev.max((d - want).abs());
        }
    }
    dev
}

fn margins_vec(b: &[f64], deltas: &[Vec<f64>]) -> Vec<f64> {
    deltas
        .iter()
        .map(|d| b.iter().zip(d.iter()).map(|(x, y)| x * y).sum::<f64>())
        .collect()
}

fn margin_of(b: &[f64], deltas: &[Vec<f64>]) -> f64 {
    margins_vec(b, deltas)
        .into_iter()
        .fold(f64::INFINITY, f64::min)
}


fn gb_norm(g: &[Vec<f64>], b: &[f64]) -> f64 {
    let mut s = 0.0_f64;
    for i in 0..9 {
        let mut d = 0.0_f64;
        for j in 0..N3 {
            d += g[i][j] * b[j];
        }
        s += d * d;
    }
    s.sqrt()
}




const DROP2_DIRS: usize = 8192;
const DROP2_SEED_BASE: u64 = 0x5EED_2026_4900;
const N_MIN6: usize = 6;
const N_CAND2: usize = 140;
const N_MIN2: usize = 24;
const N_MIN2_UJ: usize = 16;
const N_MIN2_TS: usize = 8;

fn main() {
    let (u_uj, b_fix) = load_joint_fixture();
    let b_global = load_global_coeffs();
    let u_ts = build_target();
    let t_uj = build_ctx("uj", u_uj, load_reps_vec(include_str!("z3_global_lift_reps.txt")));
    let t_ts = build_ctx("ts", u_ts, load_reps_vec(include_str!("z3_ts_global_lift_reps.txt")));
    let targets = [t_uj, t_ts];

    println!("# Second-generation drop scan of the reduced sparse cubic Z3-invariant trace-ring potentials at u_j and Ts (wave 49, ADR-418).");
    println!("# Fixtures: examples/z3_joint_cubic_fixture.txt (u_j), examples/z3_joint_global_coeffs.txt (u_j global cubic), examples/z3_global_lift_reps.txt (4 u_j reps), examples/z3_ts_global_lift_reps.txt (23 Ts reps); first-generation reductions examples/z3_drop_candidates.txt (41); second-generation reductions examples/z3_drop2_candidates.txt (140).");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; H(b) = sum_i b_i H3[i] + 2 u u^T (H3 = 9x9 FD Hessians of the 33 monomials at the target, h=1e-4); lambda_min7 = ev[2]; PD = lambda_min7 > 1e-4; margins b.(M(d)-M(u)) > 0 against the target reps; Gaussian family directions (Box-Muller xorshift); flows: N=200 xorshift starts, ITERS=3000, lr=0.05, FD tangential gradient h=1e-6, stop if |g_t|<1e-12, endpoint V clustered at 5e-4.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7,v8");
    for t in targets.iter() {
        let rep_dev = t
            .reps
            .iter()
            .map(|r| (norm9(r) - 1.0).abs())
            .fold(0.0_f64, f64::max);
        println!(
            "setup,{}_kernel,norm_u={:.12},rank={},kernel_dim={},orth_dev={:.3e},reps={},max_rep_norm_dev={:.3e}",
            t.name,
            norm9(&t.u),
            N3 - t.k.len(),
            t.k.len(),
            orth_dev(&t.k),
            t.reps.len(),
            rep_dev
        );
    }
    {
        let t = &targets[0];
        let v_fix = vtotal_slice(&t.u, &b_fix);
        let v_g = vtotal_slice(&t.u, &b_global);
        let mg = margins_vec(&b_global, &t.deltas);
        let mmin = mg.iter().cloned().fold(f64::INFINITY, f64::min);
        let mmax = mg.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        println!(
            "setup,uj_cubics,v_fix={:.9},v_global={:.9},lmin7_global={:.6},gb_global={:.3e},margins_min={:.6},margins_max={:.6}",
            v_fix,
            v_g,
            lmin7(&b_global, &t.u, &t.h3),
            gb_norm(&t.g, &b_global),
            mmin,
            mmax
        );
    }

    let first: Vec<Cand> = load_cand_fixture(include_str!("z3_drop_candidates.txt"), 99);
    println!("firstgen,loaded,n={}", first.len());
    let mut n_min6 = 0usize;
    let mut min6: Vec<(usize, usize)> = Vec::new();
    for (ci, c) in first.iter().enumerate() {
        let is_min = (c.target == 0 && c.support.len() == MIN_TERMS_UJ) || (c.target == 1 && c.support.len() == MIN_TERMS_TS);
        if is_min {
            n_min6 += 1;
            min6.push((ci, c.target));
        }
    }
    assert_eq!(n_min6, N_MIN6, "min-size first-gen reductions");
    let min6_names: Vec<String> = min6
        .iter()
        .map(|&(ci, ti)| format!("{}:{}", targets[ti].name, first[ci].name))
        .collect();
    println!("min6,loaded,n={}", N_MIN6);
    println!("min6,names,{}", min6_names.join("/"));

    println!("section,item,v1,v2,v3,v4,v5,v6,v7,v8");
    for &(ci, ti) in min6.iter() {
        let c = &first[ci];
        let t = &targets[ti];
        let kk = c.support.len();
        let mut n_pd_drops = 0usize;
        let mut n_ok_drops = 0usize;
        let mut best_pd_margin = f64::NEG_INFINITY;
        for (di, &drop) in c.support.iter().enumerate() {
            let sd: Vec<usize> = c.support.iter().cloned().filter(|&x| x != drop).collect();
            let fam = support_family(&t.k, &sd);
            let dim = fam.len();
            if dim == 0 {
                println!(
                    "min6drop,{},{}_d{},k={kk},drop={drop},dim=0,n_pd=0,best_lmin=none,best_pd_margin=none,n_ok=0,best_any_margin=none",
                    t.name, c.name, drop
                );
                continue;
            }
            let mut rng = Rng::new(DROP2_SEED_BASE + (ci as u64) * 100 + di as u64);
            let mut n_pd = 0usize;
            let mut n_ok = 0usize;
            let mut best_lmin = f64::NEG_INFINITY;
            let mut bpd = f64::NEG_INFINITY;
            let mut bany = f64::NEG_INFINITY;
            for _ in 0..DROP2_DIRS {
                let b = sample_b(&t.k, &fam, &mut rng);
                let lm = lmin7(&b, &t.u, &t.h3);
                if lm > best_lmin {
                    best_lmin = lm;
                }
                let m = margin_of(&b, &t.deltas);
                if m > bany {
                    bany = m;
                }
                if lm > 1e-4 {
                    n_pd += 1;
                    if m > bpd {
                        bpd = m;
                    }
                    if m > 0.0 {
                        n_ok += 1;
                    }
                }
            }
            if n_pd > 0 {
                n_pd_drops += 1;
            }
            if n_ok > 0 {
                n_ok_drops += 1;
                if bpd > best_pd_margin {
                    best_pd_margin = bpd;
                }
            }
            if n_pd == 0 {
                println!(
                    "min6drop,{},{}_d{},k={kk},drop={drop},dim={dim},n_pd=0,best_lmin={best_lmin:.6},best_pd_margin=none,n_ok=0,best_any_margin={bany:.6}",
                    t.name, c.name, drop
                );
            } else {
                println!(
                    "min6drop,{},{}_d{},k={kk},drop={drop},dim={dim},n_pd={n_pd},best_lmin={best_lmin:.6},best_pd_margin={bpd:.6},n_ok={n_ok},best_any_margin={bany:.6}",
                    t.name, c.name, drop
                );
            }
        }
        if n_ok_drops > 0 {
            println!(
                "min6,{},{}_drops,k={kk},n_drops={},n_pd_drops={n_pd_drops},n_ok_drops={n_ok_drops},best_pd_margin={best_pd_margin:.6}",
                t.name,
                c.name,
                kk
            );
        } else {
            println!(
                "min6,{},{}_drops,k={kk},n_drops={},n_pd_drops={n_pd_drops},n_ok_drops=0,best_pd_margin=none",
                t.name,
                c.name,
                kk
            );
        }
    }

    let cands2: Vec<Cand> = load_cand_fixture(include_str!("z3_drop2_candidates.txt"), 99);
    assert_eq!(cands2.len(), N_CAND2, "second-gen candidate count");
    let mut n_uj = 0usize;
    let mut n_ts = 0usize;
    for c in cands2.iter() {
        match c.target {
            0 => n_uj += 1,
            1 => n_ts += 1,
            other => panic!("bad target {other}"),
        }
    }
    println!("section,item,v1,v2,v3,v4,v5,v6,v7,v8");
    println!("candidates2,loaded,n={},uj={n_uj},ts={n_ts}", cands2.len());
    let mut seen_min2_uj = 0usize;
    let mut seen_min2_ts = 0usize;
    for c in cands2.iter() {
        assert!(c.target < targets.len(), "candidate target {}", c.name);
        let t = &targets[c.target];
        let nb = c.b.iter().map(|x| x * x).sum::<f64>().sqrt();
        let mut leak = 0.0_f64;
        for i in 0..N3 {
            if !c.support.contains(&i) {
                leak = leak.max(c.b[i].abs());
            }
        }
        let nzg = gb_norm(&t.g, &c.b);
        let v0 = vtotal_slice(&t.u, &c.b);
        let lm = lmin7(&c.b, &t.u, &t.h3);
        let ev = sym_eig(sym_hess(&c.b, &t.u, &t.h3));
        let neg = ev.iter().filter(|&&x| x < -1e-5).count();
        let zeros = ev.iter().filter(|&&x| x.abs() <= 1e-5).count();
        let pos = ev.iter().filter(|&&x| x > 1e-5).count();
        let min_pos = ev
            .iter()
            .copied()
            .filter(|&x| x > 1e-5)
            .fold(f64::INFINITY, |m, x| m.min(x));
        let mm = margins_vec(&c.b, &t.deltas);
        let mmin = mm.iter().cloned().fold(f64::INFINITY, f64::min);
        let mmax = mm.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let msum: f64 = mm.iter().sum();
        let min_size =
            (c.target == 0 && c.support.len() == MIN_TERMS_UJ) || (c.target == 1 && c.support.len() == MIN_TERMS_TS);
        if min_size {
            if c.target == 0 {
                seen_min2_uj += 1;
            } else {
                seen_min2_ts += 1;
            }
        }
        println!(
            "{},fixture,target={},terms={},norm_b={:.12},norm_gb={:.3e},v0={:.9},leak={:.3e}",
            c.name,
            t.name,
            c.support.len(),
            nb,
            nzg,
            v0,
            leak
        );
        println!(
            "{},hessian,neg={},zeros={},pos={},min_pos={:.6},max={:.6},lmin7={:.6}",
            c.name, neg, zeros, pos, min_pos, ev[8], lm
        );
        println!(
            "{},margins,min={:.6},mean={:.6},max={:.6}",
            c.name,
            mmin,
            msum / mm.len() as f64,
            mmax
        );
        let f = |x: &[f64; 9]| vtotal_slice(x, &c.b);
        let seeds: Vec<(&str, u64)> = if min_size {
            vec![("s1", FLOW_SEED), ("s2", 0x1111), ("s3", 0x2222)]
        } else {
            vec![("s1", FLOW_SEED)]
        };
        for (label, seed) in seeds {
            let res = run_starts(&f, seed, ITERS);
            let vs: Vec<f64> = res.iter().map(|r| r.1).collect();
            let n_lt_1e4 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-4).count();
            let n_lt_1e3 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-3).count();
            let n_deeper = vs.iter().filter(|&&v| v < v0 - 1e-4).count();
            let min_v = vs.iter().cloned().fold(f64::INFINITY, f64::min);
            let max_v = vs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "{},{label},seed=0x{seed:X},n_lt_1e4={n_lt_1e4},n_lt_1e3={n_lt_1e3},n_deeper={n_deeper},min_v={min_v:.9},max_v={max_v:.9}",
                c.name
            );
            if min_size {
                report_clusters(&format!("{},{}", c.name, label), &vs, CLUSTER_TOL);
            }
        }
    }
    println!(
        "summary,second_gen,n_candidates={},uj={n_uj},ts={n_ts},min_size={},min_uj={seen_min2_uj},min_ts={seen_min2_ts}",
        cands2.len(),
        seen_min2_uj + seen_min2_ts
    );
    assert_eq!(seen_min2_uj, N_MIN2_UJ, "min2 uj seen");
    assert_eq!(seen_min2_ts, N_MIN2_TS, "min2 ts seen");
    assert_eq!(seen_min2_uj + seen_min2_ts, N_MIN2, "min2 total");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn drop2_fixtures_and_candidates() {
        let (u_uj, _) = load_joint_fixture();
        let u_ts = build_target();
        let t_uj = build_ctx("uj", u_uj, load_reps_vec(include_str!("z3_global_lift_reps.txt")));
        let t_ts = build_ctx("ts", u_ts, load_reps_vec(include_str!("z3_ts_global_lift_reps.txt")));
        let targets = [t_uj, t_ts];
        for t in targets.iter() {
            assert!((norm9(&t.u) - 1.0).abs() < 1e-10, "u norm");
            assert_eq!(t.k.len(), 26, "kernel dim");
            assert!(orth_dev(&t.k) < 1e-12, "orth");
        }
        let first: Vec<Cand> = load_cand_fixture(include_str!("z3_drop_candidates.txt"), 99);
        assert_eq!(first.len(), 41, "first-gen count");
        let mut n_min6 = 0usize;
        let mut min6_targets = Vec::new();
        for c in first.iter() {
            if (c.target == 0 && c.support.len() == MIN_TERMS_UJ) || (c.target == 1 && c.support.len() == MIN_TERMS_TS) {
                n_min6 += 1;
                min6_targets.push((c.name.clone(), c.target));
            }
        }
        assert_eq!(n_min6, N_MIN6, "min6 count");
        let mut uj_min: Vec<String> = min6_targets.iter().filter(|x| x.1 == 0).map(|x| x.0.clone()).collect();
        let mut ts_min: Vec<String> = min6_targets.iter().filter(|x| x.1 == 1).map(|x| x.0.clone()).collect();
        uj_min.sort();
        ts_min.sort();
        assert_eq!(uj_min, vec!["k12a_d18", "k12b_d18", "k12c_d25", "k12c_d28"], "uj min6");
        assert_eq!(ts_min, vec!["ts11_d28", "ts11_d9"], "ts min6");

        let cands2: Vec<Cand> = load_cand_fixture(include_str!("z3_drop2_candidates.txt"), 99);
        assert_eq!(cands2.len(), N_CAND2, "second-gen count");
        let mut n_min2_uj = 0usize;
        let mut n_min2_ts = 0usize;
        for c in cands2.iter() {
            let t = &targets[c.target];
            let nb = c.b.iter().map(|x| x * x).sum::<f64>().sqrt();
            assert!((nb - 1.0).abs() < 1e-10, "norm {}", c.name);
            for i in 0..N3 {
                if !c.support.contains(&i) {
                    assert!(c.b[i].abs() < 1e-9, "leak {} {i}", c.name);
                }
            }
            assert!(gb_norm(&t.g, &c.b) < 1e-9, "kernel {}", c.name);
            let ev = sym_eig(sym_hess(&c.b, &t.u, &t.h3));
            let neg = ev.iter().filter(|&&x| x < -1e-5).count();
            let pos = ev.iter().filter(|&&x| x > 1e-5).count();
            assert_eq!(neg, 0, "{} neg {neg}", c.name);
            assert_eq!(pos, 7, "{} pos {pos}", c.name);
            assert!(margin_of(&c.b, &t.deltas) > 0.0, "{} margin", c.name);
            if c.target == 0 && c.support.len() == MIN_TERMS_UJ {
                n_min2_uj += 1;
            }
            if c.target == 1 && c.support.len() == MIN_TERMS_TS {
                n_min2_ts += 1;
            }
        }
        assert_eq!(n_min2_uj, N_MIN2_UJ, "min2 uj");
        assert_eq!(n_min2_ts, N_MIN2_TS, "min2 ts");
        let v_of = |name: &str| -> f64 {
            let c = cands2.iter().find(|c| c.name == name).expect("cand");
            vtotal_slice(&targets[c.target].u, &c.b)
        };
        assert!((v_of("k13a_d4_d9") + 0.590552753).abs() < 1e-6, "k13a_d4_d9 {}", v_of("k13a_d4_d9"));
        assert!((v_of("k13b_d12_d1") + 0.424766883).abs() < 1e-6, "k13b_d12_d1 {}", v_of("k13b_d12_d1"));
        assert!((v_of("ts12_d1_d13") + 0.491373688).abs() < 1e-6, "ts12_d1_d13 {}", v_of("ts12_d1_d13"));
        assert!((v_of("ts13_d23_d12") + 0.306757285).abs() < 1e-6, "ts13_d23_d12 {}", v_of("ts13_d23_d12"));
    }
}
