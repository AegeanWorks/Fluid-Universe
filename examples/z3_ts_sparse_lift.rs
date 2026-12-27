//! Sparse-support lift at the leptonic PMNS orientation Ts (wave 46, ADR-415;
//! follow-up to ADR-412..414, which did the same at the joint orientation u_j).
//!
//! ADR-412..414 established cubic Z3-invariant trace-ring potentials with the
//! joint CKM+lepton orientation u_j as sampled-flow global minimum: the 33-term
//! lift cubic and sparse lifts down to support size 11. At the leptonic
//! orientation Ts the recorded 33-term cubic (ADR-408/410, fixture
//! examples/z3_cubic_coeffs.txt) is already globally minimized in sampled flows,
//! while the recorded 9-term sparse cubic (results/z3_cubic_sparse.csv) has a
//! deeper minimum (V = -0.472347). This example asks whether sparse supports
//! can be lifted at Ts too.
//!
//! Sections:
//!   (1) Ts target (build_target, port of z3_cubic_landscape.rs): ||u||, G (9x33
//!       FD monomial gradients at Ts, h=1e-6), rank, orthonormal kernel K
//!       (33x26) by Gram-Schmidt, ||G b_ts|| (33-term cubic fixture
//!       examples/z3_cubic_coeffs.txt), ||G b_ts9|| (9-term sparse cubic,
//!       results/z3_cubic_sparse.csv final,coeffs row, renormalised),
//!       Vtotal(Ts) and 9x9 Hessian of both;
//!   (2) representatives: examples/z3_ts_global_lift_reps.txt (23 reps; rep 0
//!       is the ts9 deep minimum, V=-0.472347491 under b_ts9; reps 1..22 were
//!       added in rounds 0-1 of the k13b lift); unit norms and the margins
//!       b.(M(d)-M(Ts)) of the four candidates against all 23 reps;
//!   (3) survey: for k = 8..16 (3000 supports per k for k <= 13, 1000 for
//!       k >= 14, 512 Gaussian directions each; xorshift seed SURVEY_SEED_BASE+k)
//!       the critical family on each support (nullspace of K[not in support]);
//!       lambda_min7 = ev[2] of H(b) = sum b_i H3[i] + 2 Ts Ts^T (H3 = 9x9 FD
//!       Hessians of the 33 monomials at Ts, h=1e-4); PD = lambda_min7 > 1e-4;
//!       a PD support is DEGENERATE when some coordinate of the family is
//!       forced zero (effective support < k); report PD supports, PD
//!       directions, degenerate PD supports, min effective support size, best
//!       lmin7, best PD margin;
//!   (4) the degenerate 9-term family at Ts: nominal k=10 support
//!       S10 = [5,7,13,19,21,26,27,28,31,32] (family dim 3, effective support
//!       [7,13,19,21,26,27,28,31,32], forced zero at 5), 200000 directions:
//!       n_pd, best lmin7, best PD margin and best unrestricted margin;
//!   (5) the four recorded sparse lift candidates (examples/
//!       z3_ts_sparse_lift_coeffs.txt, effective supports of sizes 10, 11, 12,
//!       13): support, ||b||, ||G b||, Vtotal(Ts), 9x9 Hessian, margins against
//!       the 23 reps, and the 3-seed flow test (seeds 0x5EED_2026_1244, 0x1111,
//!       0x2222; 200 starts, ITERS=3000, lr=0.05, clustered at 5e-4).
//!
//! Usage: z3_ts_sparse_lift (stdout is results/z3_ts_sparse_lift.csv)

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
const N_REPS: usize = 23;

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

fn load_reps() -> [[f64; 9]; N_REPS] {
    let raw = include_str!("z3_ts_global_lift_reps.txt");
    let mut reps = [[0.0_f64; 9]; N_REPS];
    let mut seen = [false; N_REPS];
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "rep", "rep line");
        let idx: usize = parts[1].parse().expect("rep index");
        assert!(idx < N_REPS && !seen[idx], "rep index {idx}");
        assert_eq!(parts.len(), 11, "rep width");
        for i in 0..9 {
            reps[idx][i] = parts[2 + i].parse().expect("rep entry");
        }
        seen[idx] = true;
    }
    for i in 0..N_REPS {
        assert!(seen[i], "missing rep {i}");
    }
    reps
}

struct Candidate {
    name: String,
    support: Vec<usize>,
    b: Vec<f64>,
}

fn load_candidates() -> Vec<Candidate> {
    let raw = include_str!("z3_ts_sparse_lift_coeffs.txt");
    let mut cands: Vec<Candidate> = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "cand", "cand prefix");
        let name = parts[1].to_string();
        let pos = cands.iter().position(|c| c.name == name);
        if parts[2] == "support" {
            let support: Vec<usize> = parts[3..]
                .iter()
                .map(|s| s.parse().expect("support index"))
                .collect();
            if let Some(i) = pos {
                cands[i].support = support;
            } else {
                cands.push(Candidate {
                    name,
                    support,
                    b: vec![0.0; N3],
                });
            }
        } else {
            assert_eq!(parts[2], "coeffs", "cand field");
            assert_eq!(parts.len(), 3 + N3, "coeffs width");
            let b: Vec<f64> = parts[3..].iter().map(|s| s.parse().expect("coeff")).collect();
            if let Some(i) = pos {
                cands[i].b = b;
            } else {
                cands.push(Candidate {
                    name,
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

fn rep_deltas(u0: &[f64; 9], reps: &[[f64; 9]; N_REPS]) -> Vec<Vec<f64>> {
    let m0 = monos_at(u0);
    reps.iter()
        .map(|r| {
            let mr = monos_at(r);
            (0..N3).map(|i| mr[i] - m0[i]).collect()
        })
        .collect()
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
const SURVEY_K_MIN: usize = 8;
const SURVEY_K_MAX: usize = 16;
const SURVEY_SUPPORTS_MAIN: usize = 3000;
const SURVEY_SUPPORTS_TOP: usize = 1000;
const SURVEY_DIRS: usize = 512;
const SURVEY_SEED_BASE: u64 = 0x5EED_2026_4608;
const EFF9_SUPPORT: [usize; 10] = [5, 7, 13, 19, 21, 26, 27, 28, 31, 32];
const EFF9_SEED: u64 = 0x5EED_2026_4610;

fn load_ts_cubic() -> [f64; N3] {
    let raw = include_str!("z3_cubic_coeffs.txt");
    let mut b = [0.0_f64; N3];
    let mut seen = [false; N3];
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts.len(), 3, "cubic line width");
        let idx: usize = parts[0].parse().expect("cubic index");
        let val: f64 = parts[2].parse().expect("cubic value");
        assert!(idx < N3 && !seen[idx], "cubic index {idx}");
        b[idx] = val;
        seen[idx] = true;
    }
    for i in 0..N3 {
        assert!(seen[i], "missing cubic coefficient {i}");
    }
    b
}

/// Parse the final,coeffs row of results/z3_cubic_sparse.csv (9-term Ts sparse cubic).
fn load_ts9_sparse() -> ([f64; N3], usize) {
    let raw = include_str!("../results/z3_cubic_sparse.csv");
    let mut b = [0.0_f64; N3];
    let mut terms = 0usize;
    for line in raw.lines() {
        let line = line.trim();
        if !line.starts_with("final,coeffs,") {
            continue;
        }
        let body = line["final,coeffs,".len()..].trim();
        for item in body.split_whitespace() {
            let mut it = item.split(':');
            let idx: usize = it.next().expect("coeff index").parse().expect("idx");
            let val: f64 = it.next().expect("coeff value").parse().expect("val");
            assert!(idx < N3, "sparse coeff index {idx}");
            b[idx] = val;
            terms += 1;
        }
    }
    assert!(terms > 0, "no final,coeffs row");
    let n: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
    for x in b.iter_mut() {
        *x /= n;
    }
    (b, terms)
}

/// Effective supports of a family basis (c-basis in R^26 mapped to R^33): the
/// coordinates of `support` on which some basis vector is nonzero.
fn effective_support(
    kbasis: &[Vec<f64>],
    c_basis: &[Vec<f64>],
    support: &[usize],
) -> Vec<usize> {
    let nk = kbasis.len();
    let mut eff = Vec::new();
    for &i in support {
        let mut mx = 0.0_f64;
        for cb in c_basis.iter() {
            let mut s = 0.0_f64;
            for k in 0..nk {
                s += cb[k] * kbasis[k][i];
            }
            mx = mx.max(s.abs());
        }
        if mx > 1e-9 {
            eff.push(i);
        }
    }
    eff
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


fn main() {
    let u0 = build_target();
    let reps = load_reps();
    let deltas = rep_deltas(&u0, &reps);
    let b_ts = load_ts_cubic();
    let (b_ts9, ts9_terms) = load_ts9_sparse();
    let g = monomial_grads(&u0);
    let kbasis = kernel_basis(&g);
    let h3 = hess_monomials(&u0);
    let nkb = kbasis.len();
    let nu0 = norm9(&u0);
    let mut orth_dev = 0.0_f64;
    for a in 0..nkb {
        for c in 0..nkb {
            let d: f64 = (0..N3).map(|i| kbasis[a][i] * kbasis[c][i]).sum();
            let want = if a == c { 1.0 } else { 0.0 };
            orth_dev = orth_dev.max((d - want).abs());
        }
    }
    let nb_ts = b_ts.iter().map(|x| x * x).sum::<f64>().sqrt();
    let nb_ts9 = b_ts9.iter().map(|x| x * x).sum::<f64>().sqrt();
    let v0_ts = vtotal_slice(&u0, &b_ts);
    let v0_ts9 = vtotal_slice(&u0, &b_ts9);
    let ev_ts = sym_eig(sym_hess(&b_ts, &u0, &h3));
    let lm_ts = lmin7(&b_ts, &u0, &h3);
    let rep0_v_ts9 = vtotal_slice(&reps[0], &b_ts9);

    println!("# Sparse-support lift at the leptonic PMNS orientation Ts (wave 46, ADR-415).");
    println!("# Fixtures: examples/z3_cubic_coeffs.txt (33-term Ts cubic, ADR-408), results/z3_cubic_sparse.csv (9-term Ts sparse cubic, ADR-411), examples/z3_ts_global_lift_reps.txt (23 reps), examples/z3_ts_sparse_lift_coeffs.txt (4 sparse lift candidates at Ts).");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; H(b) = sum_i b_i H3[i] + 2 u u^T (H3 = 9x9 FD Hessians of the 33 monomials at Ts, h=1e-4); lambda_min7 = ev[2]; PD = lambda_min7 > 1e-4; margins b.(M(d)-M(Ts)) > 0 against the 23 reps; Gaussian family directions (Box-Muller xorshift); flows: N=200 xorshift starts, ITERS=3000, lr=0.05, FD tangential gradient h=1e-6, stop if |g_t|<1e-12, endpoint V clustered at 5e-4.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7,v8");
    println!(
        "setup,kernel,norm_u={:.12},rank={},kernel_dim={},orth_dev={:.3e},norm_gb_ts={:.3e},norm_gb_ts9={:.3e}",
        nu0,
        N3 - nkb,
        nkb,
        orth_dev,
        gb_norm(&g, &b_ts),
        gb_norm(&g, &b_ts9)
    );
    println!(
        "setup,ts_cubic,terms={},norm_b={:.12},v0={:.9},lmin7={:.6},eigmax={:.6},eig2={:.6},eig3={:.6}",
        b_ts.iter().filter(|x| **x != 0.0).count(),
        nb_ts,
        v0_ts,
        lm_ts,
        ev_ts[8],
        ev_ts[2],
        ev_ts[3]
    );
    println!(
        "setup,ts9_sparse,terms={},norm_b={:.12},v0={:.9},lmin7={:.6},rep0_v={:.9}",
        ts9_terms,
        nb_ts9,
        v0_ts9,
        lmin7(&b_ts9, &u0, &h3),
        rep0_v_ts9
    );

    let mut rep_norm_max = 0.0_f64;
    for r in reps.iter() {
        rep_norm_max = rep_norm_max.max((norm9(r) - 1.0).abs());
    }
    println!("reps,load,n={N_REPS},max_norm_dev={rep_norm_max:.3e}");

    for k in SURVEY_K_MIN..=SURVEY_K_MAX {
        let n_sup = if k <= 13 {
            SURVEY_SUPPORTS_MAIN
        } else {
            SURVEY_SUPPORTS_TOP
        };
        let mut rng = Rng::new(SURVEY_SEED_BASE + k as u64);
        let mut n_pd_sup = 0usize;
        let mut n_pd_dirs = 0usize;
        let mut n_degen_pd = 0usize;
        let mut min_eff = 100usize;
        let mut best_lmin = f64::NEG_INFINITY;
        let mut best_margin_pd = f64::NEG_INFINITY;
        let mut any_pd = false;
        let mut dim_min = 100usize;
        let mut dim_max = 0usize;
        for _s in 0..n_sup {
            let mut idx: Vec<usize> = (0..N3).collect();
            for j in 0..k {
                let r = j + (rng.next() * ((N3 - j) as f64)) as usize;
                idx.swap(j, r.min(N3 - 1));
            }
            let mut support: Vec<usize> = idx[0..k].to_vec();
            support.sort();
            let c = support_family(&kbasis, &support);
            let dd = c.len();
            dim_min = dim_min.min(dd);
            dim_max = dim_max.max(dd);
            if dd == 0 {
                continue;
            }
            let eff = effective_support(&kbasis, &c, &support);
            let mut sup_pd = false;
            for _d in 0..SURVEY_DIRS {
                let b = sample_b(&kbasis, &c, &mut rng);
                let lm = lmin7(&b, &u0, &h3);
                if lm > best_lmin {
                    best_lmin = lm;
                }
                if lm > 1e-4 {
                    n_pd_dirs += 1;
                    sup_pd = true;
                    let m = margin_of(&b, &deltas);
                    if m > best_margin_pd {
                        best_margin_pd = m;
                    }
                }
            }
            if sup_pd {
                n_pd_sup += 1;
                any_pd = true;
                if eff.len() < k {
                    n_degen_pd += 1;
                }
                min_eff = min_eff.min(eff.len());
            }
        }
        if any_pd {
            println!(
                "survey,k={k},n_sup={n_sup},dirs={SURVEY_DIRS},dim_min={dim_min},dim_max={dim_max},n_pd_sup={n_pd_sup},n_pd_dirs={n_pd_dirs},n_degen_pd={n_degen_pd},min_eff={min_eff},best_lmin={best_lmin:.6},best_margin_pd={best_margin_pd:.6}"
            );
        } else {
            println!(
                "survey,k={k},n_sup={n_sup},dirs={SURVEY_DIRS},dim_min={dim_min},dim_max={dim_max},n_pd_sup=0,n_pd_dirs=0,n_degen_pd=0,min_eff=none,best_lmin={best_lmin:.6},best_margin_pd=none"
            );
        }
    }

    {
        let support: Vec<usize> = EFF9_SUPPORT.to_vec();
        let c = support_family(&kbasis, &support);
        let eff = effective_support(&kbasis, &c, &support);
        let eff_str: Vec<String> = eff.iter().map(|x| x.to_string()).collect();
        let mut rng = Rng::new(EFF9_SEED);
        let mut n_pd = 0usize;
        let mut best_lmin = f64::NEG_INFINITY;
        let mut best_pd_margin = f64::NEG_INFINITY;
        let mut best_any_margin = f64::NEG_INFINITY;
        let mut nnz_pd = vec![false; N3];
        for _d in 0..200000 {
            let b = sample_b(&kbasis, &c, &mut rng);
            let lm = lmin7(&b, &u0, &h3);
            let m = margin_of(&b, &deltas);
            if lm > best_lmin {
                best_lmin = lm;
            }
            if m > best_any_margin {
                best_any_margin = m;
            }
            if lm > 1e-4 {
                n_pd += 1;
                if m > best_pd_margin {
                    best_pd_margin = m;
                }
                for i in 0..N3 {
                    if b[i].abs() > 1e-12 {
                        nnz_pd[i] = true;
                    }
                }
            }
        }
        let nnz = nnz_pd.iter().filter(|x| **x).count();
        println!(
            "eff9,family,support={},dim={},eff={},eff_support={}",
            EFF9_SUPPORT
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<String>>()
                .join("/"),
            c.len(),
            eff.len(),
            eff_str.join("/")
        );
        println!(
            "eff9,scan,samples=200000,n_pd={n_pd},best_lmin={best_lmin:.6},best_pd_margin={best_pd_margin:.6},best_any_margin={best_any_margin:.6},nnz_pd={nnz}"
        );
    }

    let cands = load_candidates();
    let sizes: Vec<usize> = cands.iter().map(|c| c.support.len()).collect();
    let size_str: Vec<String> = sizes.iter().map(|x| x.to_string()).collect();
    println!(
        "summary,candidates,n_candidates={},min_k={},max_k={},sizes={}",
        cands.len(),
        sizes.iter().min().unwrap(),
        sizes.iter().max().unwrap(),
        size_str.join("/")
    );
    for cand in cands.iter() {
        let b = &cand.b;
        let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        let mut outside = 0.0_f64;
        for i in 0..N3 {
            if !cand.support.contains(&i) {
                outside = outside.max(b[i].abs());
            }
        }
        assert!(outside < 1e-9, "support leak {} {outside}", cand.name);
        let nzg = gb_norm(&g, b);
        let v0 = vtotal_slice(&u0, b);
        let lm = lmin7(b, &u0, &h3);
        let ev = sym_eig(sym_hess(b, &u0, &h3));
        let neg = ev.iter().filter(|&&x| x < -1e-5).count();
        let zeros = ev.iter().filter(|&&x| x.abs() <= 1e-5).count();
        let pos = ev.iter().filter(|&&x| x > 1e-5).count();
        let min_pos = ev
            .iter()
            .copied()
            .filter(|&x| x > 1e-5)
            .fold(f64::INFINITY, |m, x| m.min(x));
        let mm = margins_vec(b, &deltas);
        let mmin = mm.iter().cloned().fold(f64::INFINITY, f64::min);
        let mmax = mm.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let msum: f64 = mm.iter().sum();
        println!(
            "{},fixture,terms={},norm_b={:.12},norm_gb={:.3e},v0={:.9}",
            cand.name,
            cand.support.len(),
            nb,
            nzg,
            v0
        );
        println!(
            "{},hessian,neg={},zeros={},pos={},min_pos={:.6},max={:.6},lmin7={:.6}",
            cand.name, neg, zeros, pos, min_pos, ev[8], lm
        );
        println!(
            "{},margins,min={:.6},mean={:.6},max={:.6}",
            cand.name,
            mmin,
            msum / mm.len() as f64,
            mmax
        );
        let f = |x: &[f64; 9]| vtotal_slice(x, b);
        let seeds: [(&str, u64); 3] = [("s1", FLOW_SEED), ("s2", 0x1111), ("s3", 0x2222)];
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
                cand.name
            );
            report_clusters(&format!("{},{}", cand.name, label), &vs, CLUSTER_TOL);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ts_setup_reps_and_candidates() {
        let u0 = build_target();
        assert!((norm9(&u0) - 1.0).abs() < 1e-10, "Ts norm");
        let g = monomial_grads(&u0);
        let kbasis = kernel_basis(&g);
        assert_eq!(kbasis.len(), 26, "kernel dim");
        let h3 = hess_monomials(&u0);
        let b_ts = load_ts_cubic();
        assert!(gb_norm(&g, &b_ts) < 1e-9, "||G b_ts||");
        let v0 = vtotal_slice(&u0, &b_ts);
        assert!((v0 + 0.339469750).abs() < 1e-6, "V(Ts) {v0}");
        let ev = sym_eig(sym_hess(&b_ts, &u0, &h3));
        let neg = ev.iter().filter(|&&x| x < -1e-5).count();
        let pos = ev.iter().filter(|&&x| x > 1e-5).count();
        assert_eq!(neg, 0, "ts cubic neg {neg}");
        assert_eq!(pos, 7, "ts cubic pos {pos}");
        assert!((ev[2] - 0.041852).abs() < 2e-4, "ts min_pos {}", ev[2]);
        assert!((ev[8] - 2.331284).abs() < 2e-3, "ts max {}", ev[8]);
        let (b_ts9, terms) = load_ts9_sparse();
        assert_eq!(terms, 9, "ts9 terms");
        let v9 = vtotal_slice(&u0, &b_ts9);
        assert!((v9 + 0.261713676).abs() < 1e-5, "V(Ts) ts9 {v9}");
        assert!(gb_norm(&g, &b_ts9) < 1e-5, "||G b_ts9|| {}", gb_norm(&g, &b_ts9));
        let reps = load_reps();
        for (i, r) in reps.iter().enumerate() {
            assert!((norm9(r) - 1.0).abs() < 1e-10, "rep {i} norm");
        }
        let rep0_v = vtotal_slice(&reps[0], &b_ts9);
        assert!((rep0_v + 0.472347491).abs() < 1e-5, "rep0 V {rep0_v}");
        let deltas = rep_deltas(&u0, &reps);
        let cands = load_candidates();
        assert_eq!(cands.len(), 4, "candidate count");
        let mut sizes: Vec<usize> = cands.iter().map(|c| c.support.len()).collect();
        sizes.sort();
        assert_eq!(sizes, vec![10, 11, 12, 13], "support sizes");
        for c in cands.iter() {
            let nb = c.b.iter().map(|x| x * x).sum::<f64>().sqrt();
            assert!((nb - 1.0).abs() < 1e-10, "norm {}", c.name);
            for i in 0..N3 {
                if !c.support.contains(&i) {
                    assert!(c.b[i].abs() < 1e-9, "support {} {i}", c.name);
                }
            }
            let nzg = gb_norm(&g, &c.b);
            assert!(nzg < 1e-9, "kernel {} {nzg}", c.name);
            let ev = sym_eig(sym_hess(&c.b, &u0, &h3));
            let neg = ev.iter().filter(|&&x| x < -1e-5).count();
            let pos = ev.iter().filter(|&&x| x > 1e-5).count();
            assert_eq!(neg, 0, "{} neg {neg}", c.name);
            assert_eq!(pos, 7, "{} pos {pos}", c.name);
            assert!(margin_of(&c.b, &deltas) > 0.0, "{} margin", c.name);
        }
    }
}
