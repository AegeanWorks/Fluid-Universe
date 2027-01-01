//! Rigorous frontier certificate: directed-rounding re-enclosure of the
//! ADR-422 interval branch-and-bound certificate (task uni-front-rigorous).
//!
//! Same data pipeline as examples/z3_frontier_cert.rs (same fixtures, families,
//! representatives, quotient basis). Every prune bound is computed in directed
//! outward interval arithmetic (next_up/next_down helpers below); the fudge
//! paddings of ADR-422 (relative z padding, lambda slop, heuristic safety) are
//! replaced by rigorous bounds:
//!
//! - face map: outward z enclosure per box with directed sqrt/div, no padding;
//! - margin prune: U1/U2 with directed products and sums, prune at U <= 0;
//! - PD prune: theta_1(K(z)) <= Rayleigh quotient of the fixed centre
//!   eigenvector v, evaluated as u*^T H(z) u* with u* = W^T v (exact
//!   identity, no float-K rounding enters), divided by the directed v.v;
//!   any nonzero v is valid, so no eigensolver accuracy is assumed;
//! - safety = 8 max_j rho_j + 4 gdef (||H|| + ||K||), all directed: rho_j
//!   bounds ||H(z) vk_j|| over the box, gdef bounds ||W^T W - I||_2 via
//!   sqrt(L1*Linf) on the directed Gram deviation. This is the explicit-
//!   constant form of the standard block-perturbation (Weyl/Davis-Kahan)
//!   lemma lambda_3(H) <= theta_1(K) + safe, valid away from kernel
//!   degeneracy (sv_gap > 1e5 recorded in ADR-422); safe is asserted < RHO/10.
//! - a centre with rigorous positive margin lower bound and float ev >= RHO
//!   is reported as candidate_witness (never auto-verified; expected frontier
//!   count zero, the pre-registered kill test). Controls short-circuit on
//!   their float round-0 witness as non-vacuity checks, outside the rigorous
//!   claim.
//!
//! Usage: z3_frontier_rigorous (stdout is results/z3_frontier_rigorous.csv)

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
// ---- directed-rounding interval helpers (rigorous outward arithmetic) ----

fn mul_up(a: f64, b: f64) -> f64 {
    let q = a * b;
    assert!(!q.is_nan(), "interval: NaN product");
    q.next_up()
}

fn mul_dn(a: f64, b: f64) -> f64 {
    let q = a * b;
    assert!(!q.is_nan(), "interval: NaN product");
    q.next_down()
}

fn add_up(a: f64, b: f64) -> f64 {
    (a + b).next_up()
}

fn add_dn(a: f64, b: f64) -> f64 {
    (a + b).next_down()
}

fn sub_up(a: f64, b: f64) -> f64 {
    (a - b).next_up()
}

fn div_up(a: f64, b: f64) -> f64 {
    (a / b).next_up()
}

fn div_dn(a: f64, b: f64) -> f64 {
    (a / b).next_down()
}

fn sqrt_up(a: f64) -> f64 {
    a.sqrt().next_up()
}

fn sqrt_dn(a: f64) -> f64 {
    a.sqrt().next_down()
}

// upper bound of x^T M x for float M, x treated as an exact real vector
fn quad_up(m: &Vec<Vec<f64>>, x: &[f64]) -> f64 {
    let n = x.len();
    let mut s = 0.0_f64;
    for i in 0..n {
        for l in 0..n {
            let iu = mul_up(m[i][l], x[l]);
            let id = mul_dn(m[i][l], x[l]);
            let t = if x[i] >= 0.0 { mul_up(x[i], iu) } else { mul_up(x[i], id) };
            s = add_up(s, t);
        }
    }
    s
}

// lower bound of x^T M x
fn quad_dn(m: &Vec<Vec<f64>>, x: &[f64]) -> f64 {
    let n = x.len();
    let mut s = 0.0_f64;
    for i in 0..n {
        for l in 0..n {
            let iu = mul_up(m[i][l], x[l]);
            let id = mul_dn(m[i][l], x[l]);
            let t = if x[i] >= 0.0 { mul_dn(x[i], id) } else { mul_dn(x[i], iu) };
            s = add_dn(s, t);
        }
    }
    s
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


const FLOW_SEED: u64 = 0x5EED_2026_1244;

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
struct Family {
    name: String,
    target: usize,
    support: Vec<usize>,
}

fn load_frontier_families(raw: &str) -> Vec<Family> {
    let mut out = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "family", "family prefix");
        let name = parts[1].to_string();
        let target = match parts[2] {
            "uj" => 0usize,
            "ts" => 1usize,
            other => panic!("target {other}"),
        };
        let k: usize = parts[3].parse().expect("k");
        let support: Vec<usize> = parts[4..]
            .iter()
            .map(|s| s.parse().expect("support"))
            .collect();
        assert_eq!(support.len(), k, "family {name} k");
        out.push(Family { name, target, support });
    }
    out
}

const N_FAMILIES: usize = 12;
#[allow(dead_code)]
const MAX_ROUNDS: usize = 6;
const RHO: f64 = 1e-4;
const REP_DIST: f64 = 0.08;
const N_FIB: usize = 100_000;
const HOPF_NU: usize = 36;
const HOPF_N1: usize = 56;
const HOPF_N2: usize = 56;
const N_REFINE_STARTS: usize = 8;
const MIN_ANG: f64 = 0.05;
const REFINE_H0: f64 = 0.05;
const REFINE_HALVINGS: usize = 24;
const REFINE_MAX_ACC: usize = 80;
const DIRS_T2: usize = 180;
const DIRS_T3: usize = 160;

fn dotd(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}

fn normalize_slice(v: &[f64]) -> Vec<f64> {
    let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.iter().map(|x| x / n).collect()
}

fn h0_matrix(u: &[f64; 9]) -> Vec<Vec<f64>> {
    let mut h = vec![vec![0.0_f64; 9]; 9];
    for i in 0..9 {
        for j in 0..9 {
            h[i][j] = 2.0 * u[i] * u[j];
        }
    }
    h
}

#[derive(Clone)]
struct FamCtx {
    name: String,
    d: usize,
    b_basis: Vec<Vec<f64>>,
    hk: Vec<Vec<Vec<f64>>>,
    h0: Vec<Vec<f64>>,
    m0: [f64; N3],
    reps: Vec<[f64; 9]>,
    deltas: Vec<Vec<f64>>,
    a_mat: Vec<Vec<f64>>,
}

fn a_matrix(ctx: &FamCtx) -> Vec<Vec<f64>> {
    ctx.deltas
        .iter()
        .map(|dvec| (0..ctx.d).map(|di| dotd(dvec, &ctx.b_basis[di])).collect())
        .collect()
}

fn build_fam_ctx(f: &Family, t: &Target) -> FamCtx {
    let c = support_family(&t.k, &f.support);
    let d = c.len();
    let nk = t.k.len();
    let mut b_basis = vec![vec![0.0_f64; N3]; d];
    for di in 0..d {
        for kk in 0..nk {
            let ck = c[di][kk];
            for i in 0..N3 {
                b_basis[di][i] += ck * t.k[kk][i];
            }
        }
    }
    let mut hk = vec![vec![vec![0.0_f64; 9]; 9]; d];
    for di in 0..d {
        for i in 0..9 {
            for j in 0..9 {
                let mut s = 0.0_f64;
                for q in 0..N3 {
                    s += b_basis[di][q] * t.h3[q][i][j];
                }
                hk[di][i][j] = s;
            }
        }
    }
    let mut ctx = FamCtx {
        name: f.name.clone(),
        d,
        b_basis,
        hk,
        h0: h0_matrix(&t.u),
        m0: monos_at(&t.u),
        reps: t.reps.clone(),
        deltas: t.deltas.clone(),
        a_mat: Vec::new(),
    };
    ctx.a_mat = a_matrix(&ctx);
    ctx
}

fn add_rep(ctx: &mut FamCtx, r: &[f64; 9]) {
    let mr = monos_at(r);
    let delta: Vec<f64> = (0..N3).map(|i| mr[i] - ctx.m0[i]).collect();
    let a: Vec<f64> = (0..ctx.d)
        .map(|di| dotd(&delta, &ctx.b_basis[di]))
        .collect();
    ctx.reps.push(*r);
    ctx.deltas.push(delta);
    ctx.a_mat.push(a);
}

fn fam_margin(ctx: &FamCtx, z: &[f64]) -> f64 {
    let mut m = f64::INFINITY;
    for a in ctx.a_mat.iter() {
        let mut s = 0.0_f64;
        for k in 0..ctx.d {
            s += a[k] * z[k];
        }
        if s < m {
            m = s;
        }
    }
    m
}

fn fam_lmin(ctx: &FamCtx, z: &[f64]) -> f64 {
    let mut h = ctx.h0.clone();
    for kk in 0..ctx.d {
        let zk = z[kk];
        for i in 0..9 {
            for j in 0..9 {
                h[i][j] += zk * ctx.hk[kk][i][j];
            }
        }
    }
    let ev = sym_eig(h);
    ev[2]
}

fn fam_b(ctx: &FamCtx, z: &[f64]) -> Vec<f64> {
    let mut b = vec![0.0_f64; N3];
    for kk in 0..ctx.d {
        let zk = z[kk];
        for i in 0..N3 {
            b[i] += zk * ctx.b_basis[kk][i];
        }
    }
    b
}

fn tangent_basis(z: &[f64]) -> Vec<Vec<f64>> {
    let d = z.len();
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for i in 0..d {
        let mut w = vec![0.0_f64; d];
        w[i] = 1.0;
        for _pass in 0..2 {
            for b in basis.iter() {
                let dd = dotd(&w, b);
                for q in 0..d {
                    w[q] -= dd * b[q];
                }
            }
        }
        let dz = dotd(&w, z);
        for q in 0..d {
            w[q] -= dz * z[q];
        }
        let n = dotd(&w, &w).sqrt();
        if n > 1e-9 {
            for q in 0..d {
                w[q] /= n;
            }
            basis.push(w);
        }
        if basis.len() == d - 1 {
            break;
        }
    }
    assert_eq!(basis.len(), d - 1, "tangent basis");
    basis
}

struct Scan {
    d: usize,
    n: usize,
    pts: Vec<f64>,
}

impl Scan {
    fn z(&self, i: usize) -> &[f64] {
        &self.pts[i * self.d..(i + 1) * self.d]
    }
}

fn fib_points(n: usize, d: usize) -> Scan {
    let mut pts = Vec::with_capacity(n * d);
    let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
    for i in 0..n {
        let fi = i as f64;
        let z1 = 1.0 - 2.0 * (fi + 0.5) / (n as f64);
        let r = (1.0 - z1 * z1).max(0.0).sqrt();
        let th = 2.0 * std::f64::consts::PI * fi / phi;
        if d == 3 {
            pts.push(r * th.cos());
            pts.push(r * th.sin());
            pts.push(z1);
        } else {
            pts.push(r * th.cos());
            pts.push(r * th.sin());
            pts.push(z1);
        }
    }
    assert_eq!(d, 3, "fib points d");
    Scan { d, n, pts }
}

fn hopf_grid(nu: usize, n1: usize, n2: usize) -> Scan {
    let d = 4;
    let n = nu * n1 * n2;
    let mut pts = Vec::with_capacity(n * d);
    for i in 0..nu {
        let uu = (i as f64 + 0.5) / (nu as f64);
        let sa = uu.sqrt();
        let ca = (1.0 - uu).sqrt();
        for j in 0..n1 {
            let t1 = 2.0 * std::f64::consts::PI * (j as f64) / (n1 as f64);
            for k in 0..n2 {
                let t2 = 2.0 * std::f64::consts::PI * (k as f64) / (n2 as f64);
                pts.push(ca * t1.cos());
                pts.push(ca * t1.sin());
                pts.push(sa * t2.cos());
                pts.push(sa * t2.sin());
            }
        }
    }
    Scan { d, n, pts }
}

fn dir_set(t: usize) -> Vec<Vec<f64>> {
    if t == 2 {
        (0..DIRS_T2)
            .map(|k| {
                let a = 2.0 * std::f64::consts::PI * (k as f64) / (DIRS_T2 as f64);
                vec![a.cos(), a.sin()]
            })
            .collect()
    } else {
        let scan = fib_points(DIRS_T3, 3);
        (0..scan.n).map(|i| scan.z(i).to_vec()).collect()
    }
}

fn refine(ctx: &FamCtx, z0: &[f64], dirs: &[Vec<f64>]) -> (Vec<f64>, f64, f64, usize) {
    let mut z = normalize_slice(z0);
    let mut m = fam_margin(ctx, &z);
    let mut l = fam_lmin(ctx, &z);
    let mut n_eval = 1usize;
    let d = ctx.d;
    for k in 0..REFINE_HALVINGS {
        let h = REFINE_H0 * 0.5_f64.powi(k as i32);
        for _ in 0..REFINE_MAX_ACC {
            let tb = tangent_basis(&z);
            let mut best: Option<(f64, f64, Vec<f64>)> = None;
            for v in dirs.iter() {
                let mut cand = z.clone();
                for j in 0..tb.len() {
                    let vj = v[j] * h;
                    for q in 0..d {
                        cand[q] += vj * tb[j][q];
                    }
                }
                let cand = normalize_slice(&cand);
                let mc = fam_margin(ctx, &cand);
                n_eval += 1;
                if mc <= m + 1e-13 {
                    continue;
                }
                let lc = fam_lmin(ctx, &cand);
                if lc >= RHO {
                    let better = match &best {
                        None => true,
                        Some((bm, _, _)) => mc > *bm,
                    };
                    if better {
                        best = Some((mc, lc, cand));
                    }
                }
            }
            match best {
                None => break,
                Some((bm, bl, bz)) => {
                    m = bm;
                    l = bl;
                    z = bz;
                }
            }
        }
    }
    (z, m, l, n_eval)
}

struct OptRes {
    z: Vec<f64>,
    margin: f64,
    lmin7: f64,
    scan_margin_pd: f64,
    scan_lmin7_pd: f64,
    n_pd: usize,
    n_scan: usize,
    n_starts: usize,
    refine_evals: usize,
}

fn optimise(ctx: &FamCtx, scan: &Scan, dirs: &[Vec<f64>]) -> Option<OptRes> {
    let n = scan.n;
    let mut margins = vec![0.0_f64; n];
    let mut lmins = vec![0.0_f64; n];
    for i in 0..n {
        let z = scan.z(i);
        margins[i] = fam_margin(ctx, z);
        lmins[i] = fam_lmin(ctx, z);
    }
    let mut pd_idx: Vec<usize> = (0..n).filter(|&i| lmins[i] >= RHO).collect();
    if pd_idx.is_empty() {
        return None;
    }
    let n_pd = pd_idx.len();
    pd_idx.sort_by(|&a, &b| {
        margins[b]
            .partial_cmp(&margins[a])
            .unwrap()
            .then(a.cmp(&b))
    });
    let cos_min = MIN_ANG.cos();
    let mut sel: Vec<usize> = Vec::new();
    for &ix in pd_idx.iter() {
        if sel.len() >= N_REFINE_STARTS {
            break;
        }
        let z = scan.z(ix);
        if sel.iter().all(|&j| dotd(z, scan.z(j)) < cos_min) {
            sel.push(ix);
        }
    }
    let want = N_REFINE_STARTS.min(pd_idx.len());
    if sel.len() < want {
        for &ix in pd_idx.iter() {
            if sel.len() >= want {
                break;
            }
            if !sel.contains(&ix) {
                sel.push(ix);
            }
        }
    }
    let mut best: Option<(Vec<f64>, f64, f64)> = None;
    let mut n_eval = 0usize;
    for &ix in sel.iter() {
        let (zr, mr, lr, ne) = refine(ctx, scan.z(ix), dirs);
        n_eval += ne;
        let take = match &best {
            None => true,
            Some((_, bm, bl)) => {
                mr > bm + 1e-14 || ((mr - bm).abs() <= 1e-14 && lr > *bl)
            }
        };
        if take {
            best = Some((zr, mr, lr));
        }
    }
    let (z, m, l) = best.unwrap();
    let top = pd_idx[0];
    Some(OptRes {
        z,
        margin: m,
        lmin7: l,
        scan_margin_pd: margins[top],
        scan_lmin7_pd: lmins[top],
        n_pd,
        n_scan: n,
        n_starts: sel.len(),
        refine_evals: n_eval,
    })
}


// ---------------- certificate: eigendecomposition with vectors ----------------

/// Cyclic Jacobi eigendecomposition of a real symmetric matrix: eigenvalues
/// ascending and corresponding orthonormal eigenvectors (rows).
fn sym_eig_vec(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a.len();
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
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| a[i][i].partial_cmp(&a[j][j]).unwrap().then(i.cmp(&j)));
    let vals: Vec<f64> = idx.iter().map(|&i| a[i][i]).collect();
    let vecs: Vec<Vec<f64>> = idx
        .iter()
        .map(|&i| (0..n).map(|k| v[k][i]).collect())
        .collect();
    (vals, vecs)
}

const CERT_MAX_BOXES: usize = 2_000_000;
const CERT_MAX_DEPTH: u32 = 60;

/// Rigorous outward interval enclosure of z on S^2 for the cube-map face
/// (axis, sgn) box [s0, s1] x [t0, t1] in [-1, 1]^2; directed rounding only,
/// no padding constant.
fn face_bounds(axis: usize, sgn: f64, s0: f64, s1: f64, t0: f64, t1: f64) -> ([f64; 3], [f64; 3]) {
    let (i, j) = match axis {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let s2lo = if s0 <= 0.0 && s1 >= 0.0 { 0.0 } else { mul_dn(s0, s0).min(mul_dn(s1, s1)) };
    let t2lo = if t0 <= 0.0 && t1 >= 0.0 { 0.0 } else { mul_dn(t0, t0).min(mul_dn(t1, t1)) };
    let s2hi = mul_up(s0, s0).max(mul_up(s1, s1));
    let t2hi = mul_up(t0, t0).max(mul_up(t1, t1));
    let rlo = sqrt_dn(add_dn(add_dn(1.0, s2lo), t2lo));
    let rhi = sqrt_up(add_up(add_up(1.0, s2hi), t2hi));
    let corners = |a0: f64, a1: f64| -> (f64, f64) {
        let hi = div_up(a0, rlo)
            .max(div_up(a0, rhi))
            .max(div_up(a1, rlo))
            .max(div_up(a1, rhi));
        let lo = div_dn(a0, rlo)
            .min(div_dn(a0, rhi))
            .min(div_dn(a1, rlo))
            .min(div_dn(a1, rhi));
        (lo, hi)
    };
    let (zs0, zs1) = corners(s0, s1);
    let (zt0, zt1) = corners(t0, t1);
    let (za0, za1) = if sgn > 0.0 {
        (div_dn(sgn, rhi), div_up(sgn, rlo))
    } else {
        (div_dn(sgn, rlo), div_up(sgn, rhi))
    };
    let mut lo = [0.0_f64; 3];
    let mut hi = [0.0_f64; 3];
    lo[i] = zs0;
    hi[i] = zs1;
    lo[j] = zt0;
    hi[j] = zt1;
    lo[axis] = za0;
    hi[axis] = za1;
    for k in 0..3 {
        assert!(lo[k] <= hi[k], "empty z enclosure");
    }
    (lo, hi)
}

fn face_centre(axis: usize, sgn: f64, s0: f64, s1: f64, t0: f64, t1: f64) -> [f64; 3] {
    let (i, j) = match axis {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let sc = 0.5 * (s0 + s1);
    let tc = 0.5 * (t0 + t1);
    let r = (1.0 + sc * sc + tc * tc).sqrt();
    let mut z = [0.0_f64; 3];
    z[i] = sc / r;
    z[j] = tc / r;
    z[axis] = sgn / r;
    z
}

struct Quot {
    w: Vec<Vec<f64>>,     // 7 orthonormal rows of W^T (9-dim basis of the quotient)
    #[allow(dead_code)]
    kern: Vec<Vec<f64>>,  // 2 orthonormal rows of V0^T (common kernel directions)
    sv_gap: f64,
    kern_res: f64,
    orth: f64,
}

/// Quotient basis: eigenvectors of M = H0^2 + sum_k Hk^2 (9x9 symmetric PSD);
/// the two smallest eigenvalues are the common kernel of H0 and Hk, the seven
/// largest eigenvectors span its orthonormal complement W.
fn quotient_basis(ctx: &FamCtx) -> Quot {
    let add_prod = |m: &mut Vec<Vec<f64>>, a: &Vec<Vec<f64>>| {
        for i in 0..9 {
            for j in 0..9 {
                let mut s = 0.0_f64;
                for l in 0..9 {
                    s += a[i][l] * a[l][j];
                }
                m[i][j] += s;
            }
        }
    };
    let mut m = vec![vec![0.0_f64; 9]; 9];
    add_prod(&mut m, &ctx.h0);
    for k in 0..ctx.d {
        add_prod(&mut m, &ctx.hk[k]);
    }
    let (ev, vecs) = sym_eig_vec(m);
    let kern = vec![vecs[0].clone(), vecs[1].clone()];
    let w = vecs[2..9].to_vec();
    let mut mats: Vec<&Vec<Vec<f64>>> = vec![&ctx.h0];
    for k in 0..ctx.d {
        mats.push(&ctx.hk[k]);
    }
    let mut kern_res = 0.0_f64;
    for v in kern.iter() {
        for mat in mats.iter() {
            let mut s2 = 0.0_f64;
            for i in 0..9 {
                let mut row = 0.0_f64;
                for j in 0..9 {
                    row += mat[i][j] * v[j];
                }
                s2 += row * row;
            }
            kern_res += s2.sqrt();
        }
    }
    // small singular values from the 2x2 Gram matrix of S restricted to the kernel
    let mut g = [[0.0_f64; 2]; 2];
    for a in 0..2 {
        for b in 0..2 {
            let mut s = 0.0_f64;
            for mat in mats.iter() {
                let mut sa = [0.0_f64; 9];
                let mut sb = [0.0_f64; 9];
                for i in 0..9 {
                    for j in 0..9 {
                        sa[i] += mat[i][j] * kern[a][j];
                        sb[i] += mat[i][j] * kern[b][j];
                    }
                }
                for i in 0..9 {
                    s += sa[i] * sb[i];
                }
            }
            g[a][b] = s;
        }
    }
    let mid = 0.5 * (g[0][0] + g[1][1]);
    let amp = (0.25 * (g[0][0] - g[1][1]) * (g[0][0] - g[1][1]) + g[0][1] * g[0][1]).sqrt();
    let lam_small_max = (mid + amp).max(1e-300);
    let sv_gap = (ev[2] / lam_small_max).sqrt();
    let mut orth = 0.0_f64;
    for a in 0..7 {
        for b in 0..7 {
            let mut s = 0.0_f64;
            for i in 0..9 {
                s += w[a][i] * w[b][i];
            }
            let want = if a == b { 1.0 } else { 0.0 };
            orth = orth.max((s - want).abs());
        }
    }
    Quot { w, kern, sv_gap, kern_res, orth }
}

/// 7x7 compression K = W^T mat W, symmetrized.
fn restrict7(mat: &[Vec<f64>], w: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let mut k = vec![vec![0.0_f64; 7]; 7];
    for a in 0..7 {
        for b in 0..7 {
            let mut s = 0.0_f64;
            for i in 0..9 {
                for j in 0..9 {
                    s += w[a][i] * mat[i][j] * w[b][j];
                }
            }
            k[a][b] = s;
        }
    }
    for a in 0..7 {
        for b in (a + 1)..7 {
            let v = 0.5 * (k[a][b] + k[b][a]);
            k[a][b] = v;
            k[b][a] = v;
        }
    }
    k
}

#[derive(Clone, Copy)]
struct CertBox {
    axis: usize,
    sgn: f64,
    s0: f64,
    s1: f64,
    t0: f64,
    t1: f64,
    depth: u32,
}

struct CertRes {
    status: String,
    n_boxes: usize,
    pd_prune: usize,
    margin_prune: usize,
    n_leaf: usize,
    max_depth: u32,
    witness: Option<([f64; 3], f64, f64)>,
    r_max: f64,
}

fn certify_family(ctx: &FamCtx, q: &Quot) -> CertRes {
    assert_eq!(ctx.d, 3, "certificate d=3");
    let k0 = restrict7(&ctx.h0, &q.w);
    let kk: Vec<Vec<Vec<f64>>> = (0..3).map(|k| restrict7(&ctx.hk[k], &q.w)).collect();
    let vk = &q.kern;
    let fro = |m: &Vec<Vec<f64>>| -> f64 {
        let mut s = 0.0_f64;
        for r in m.iter() {
            for v in r.iter() {
                s = add_up(s, mul_up(*v, *v));
            }
        }
        sqrt_up(s)
    };
    let h0f = fro(&ctx.h0);
    let hkf: Vec<f64> = (0..3).map(|k| fro(&ctx.hk[k])).collect();
    let k0f = fro(&k0);
    let kkf: Vec<f64> = (0..3).map(|k| fro(&kk[k])).collect();
    let mut dabs = [[0.0_f64; 7]; 7];
    for a in 0..7 {
        for b in 0..7 {
            let mut g_dn = 0.0_f64;
            let mut g_up = 0.0_f64;
            for i in 0..9 {
                g_dn = add_dn(g_dn, mul_dn(q.w[a][i], q.w[b][i]));
                g_up = add_up(g_up, mul_up(q.w[a][i], q.w[b][i]));
            }
            let d_dn = if a == b { add_dn(g_dn, -1.0) } else { g_dn };
            let d_up = if a == b { add_up(g_up, -1.0) } else { g_up };
            dabs[a][b] = d_dn.abs().max(d_up.abs());
        }
    }
    let mut rsum = 0.0_f64;
    let mut csum = 0.0_f64;
    for a in 0..7 {
        let mut rs = 0.0_f64;
        let mut cs = 0.0_f64;
        for b in 0..7 {
            rs = add_up(rs, dabs[a][b]);
            cs = add_up(cs, dabs[b][a]);
        }
        rsum = rsum.max(rs);
        csum = csum.max(cs);
    }
    let gdef = sqrt_up(mul_up(rsum, csum));
    // ||M v|| upper bound via directed interval evaluation of the signed
    // product: preserves the cancellation that makes M v_j ~ 0 (an
    // |M| |v| bound would not, and would overestimate by orders of
    // magnitude).
    let iv_norm = |m: &Vec<Vec<f64>>, v: &[f64]| -> f64 {
        let mut s = 0.0_f64;
        for i in 0..9 {
            let mut lo = 0.0_f64;
            let mut hi = 0.0_f64;
            for l in 0..9 {
                lo = add_dn(lo, mul_dn(m[i][l], v[l]));
                hi = add_up(hi, mul_up(m[i][l], v[l]));
            }
            let c = lo.abs().max(hi.abs());
            s = add_up(s, mul_up(c, c));
        }
        sqrt_up(s)
    };
    let mut rho = [0.0_f64; 2];
    for j in 0..2 {
        let vj = &vk[j];
        let mut s = iv_norm(&ctx.h0, vj);
        for k in 0..3 {
            s = add_up(s, iv_norm(&ctx.hk[k], vj));
        }
        rho[j] = s;
    }
    let knorm_total = add_up(k0f, add_up(kkf[0], add_up(kkf[1], kkf[2])));
    let hnorm_total = add_up(h0f, add_up(hkf[0], add_up(hkf[1], hkf[2])));
    let safe = add_up(
        mul_up(8.0, rho[0].max(rho[1])),
        mul_up(4.0, mul_up(gdef, add_up(hnorm_total, knorm_total))),
    );
    assert!(
        safe < RHO / 10.0,
        "rigorous safety {} too large (rho={:?}, gdef={}, hn={}, kn={})",
        safe, rho, gdef, hnorm_total, knorm_total
    );
    let mut stack: Vec<CertBox> = Vec::new();
    for axis in 0..3 {
        for &sgn in &[1.0_f64, -1.0_f64] {
            stack.push(CertBox { axis, sgn, s0: -1.0, s1: 1.0, t0: -1.0, t1: 1.0, depth: 0 });
        }
    }
    let mut n_boxes = 0usize;
    let mut pd_prune = 0usize;
    let mut margin_prune = 0usize;
    let mut n_leaf = 0usize;
    let mut max_depth = 0u32;
    let mut witness: Option<([f64; 3], f64, f64)> = None;
    let mut r_max = safe;
    let mut exhausted = false;
    while let Some(bx) = stack.pop() {
        n_boxes += 1;
        if n_boxes > CERT_MAX_BOXES {
            exhausted = true;
            break;
        }
        max_depth = max_depth.max(bx.depth);
        let (lo, hi) = face_bounds(bx.axis, bx.sgn, bx.s0, bx.s1, bx.t0, bx.t1);
        let zc = face_centre(bx.axis, bx.sgn, bx.s0, bx.s1, bx.t0, bx.t1);
        let mut rad = [0.0_f64; 3];
        let mut zabs = [0.0_f64; 3];
        for k in 0..3 {
            rad[k] = sub_up(hi[k], zc[k]).max(sub_up(zc[k], lo[k]));
            zabs[k] = lo[k].abs().max(hi[k].abs());
        }
        let mut m_lo = f64::INFINITY;
        let mut ub_m = f64::INFINITY;
        for a in ctx.a_mat.iter() {
            let mut sc_up = 0.0_f64;
            let mut sc_dn = 0.0_f64;
            let mut u1 = 0.0_f64;
            let mut l1 = 0.0_f64;
            for k in 0..3 {
                sc_up = add_up(sc_up, mul_up(a[k], zc[k]));
                sc_dn = add_dn(sc_dn, mul_dn(a[k], zc[k]));
                u1 = add_up(u1, mul_up(a[k], lo[k]).max(mul_up(a[k], hi[k])));
                l1 = add_up(l1, mul_up(a[k].abs(), rad[k]));
            }
            m_lo = m_lo.min(sc_dn);
            ub_m = ub_m.min(u1).min(add_up(sc_up, l1));
        }
        if ub_m <= 0.0 {
            margin_prune += 1;
            continue;
        }
        let mut kc = vec![vec![0.0_f64; 7]; 7];
        for a in 0..7 {
            for b in 0..7 {
                kc[a][b] = k0[a][b] + zc[0] * kk[0][a][b] + zc[1] * kk[1][a][b] + zc[2] * kk[2][a][b];
            }
        }
        let (ev, vecs) = sym_eig_vec(kc);
        let v = &vecs[0];
        let mut vv_dn = 0.0_f64;
        for a in 0..7 {
            vv_dn = add_dn(vv_dn, mul_dn(v[a], v[a]));
        }
        assert!(vv_dn > 1e-12, "degenerate centre eigenvector");
        let mut ustar = vec![0.0_f64; 9];
        for i in 0..9 {
            let mut s = 0.0_f64;
            for a in 0..7 {
                s += q.w[a][i] * v[a];
            }
            ustar[i] = s;
        }
        let t0_up = quad_up(&ctx.h0, &ustar);
        let t0_dn = quad_dn(&ctx.h0, &ustar);
        let mut auu_up = t0_up;
        let mut auu_dn = t0_dn;
        for k in 0..3 {
            let s_up = quad_up(&ctx.hk[k], &ustar);
            let s_dn = quad_dn(&ctx.hk[k], &ustar);
            let c1 = mul_up(lo[k], s_dn).max(mul_up(lo[k], s_up)).max(mul_up(hi[k], s_dn)).max(mul_up(hi[k], s_up));
            let c2 = mul_dn(lo[k], s_dn).min(mul_dn(lo[k], s_up)).min(mul_dn(hi[k], s_dn)).min(mul_dn(hi[k], s_up));
            auu_up = add_up(auu_up, c1);
            auu_dn = add_dn(auu_dn, c2);
        }
        let th1_ub = div_up(auu_up, vv_dn);
        r_max = r_max.max(safe);
        if th1_ub + safe < RHO {
            pd_prune += 1;
            continue;
        }
        if m_lo > 0.0 && ev[0] >= RHO {
            let m_c = fam_margin(ctx, &zc);
            witness = Some((zc, m_c, ev[0]));
            break;
        }
        if bx.depth >= CERT_MAX_DEPTH {
            n_leaf += 1;
            continue;
        }
        let sm = 0.5 * (bx.s0 + bx.s1);
        let tm = 0.5 * bx.t0 + 0.5 * bx.t1;
        let d = bx.depth + 1;
        stack.push(CertBox { axis: bx.axis, sgn: bx.sgn, s0: bx.s0, s1: sm, t0: bx.t0, t1: tm, depth: d });
        stack.push(CertBox { axis: bx.axis, sgn: bx.sgn, s0: sm, s1: bx.s1, t0: bx.t0, t1: tm, depth: d });
        stack.push(CertBox { axis: bx.axis, sgn: bx.sgn, s0: bx.s0, s1: sm, t0: tm, t1: bx.t1, depth: d });
        stack.push(CertBox { axis: bx.axis, sgn: bx.sgn, s0: sm, s1: bx.s1, t0: tm, t1: bx.t1, depth: d });
    }
    let status = if witness.is_some() {
        "candidate_witness"
    } else if !exhausted && n_leaf == 0 {
        "certified"
    } else {
        "unresolved"
    };
    CertRes {
        status: status.to_string(),
        n_boxes,
        pd_prune,
        margin_prune,
        n_leaf,
        max_depth,
        witness,
        r_max,
    }
}

fn main() {
    let (u_uj, b_fix) = load_joint_fixture();
    let b_global = load_global_coeffs();
    let u_ts = build_target();
    let t_uj = build_ctx("uj", u_uj, load_reps_vec(include_str!("z3_global_lift_reps.txt")));
    let t_ts = build_ctx("ts", u_ts, load_reps_vec(include_str!("z3_ts_global_lift_reps.txt")));
    let targets = [t_uj, t_ts];

    println!("# Rigorous directed-rounding frontier certificate over the critical sphere (re-enclosure of ADR-422, task uni-front-rigorous).");
    println!("# Families: examples/z3_frontier_families.txt (10 frontier families: uj10..uj10e, ts9, eff9, ts9a, ts9b; controls ctl_k11, ctl_ts10).");
    println!("# Round 0: wave-52 constrained optimiser + flow test (seed 0x5EED_2026_1244, N=200, ITERS=3000, lr=0.05); frontier families with a positive-margin PD candidate add its deep endpoints at distance > 0.08 as representatives; ts9/eff9 add none; controls are positive checks (witness = round-0 optimiser candidate).");
    println!("# Certificate (rigorous): S^2 cube-map 6 faces, outward z enclosure by directed rounding (no padding); quotient K = W^T H W (7x7, W = complement of the 2-dim common kernel of H0 and the family Hessians); margin upper bound U = min(min_r sum_i max(a_ri lo_i, a_ri hi_i), min_r (a_r.zc + sum_i |a_ri| rad_i)) with directed products; PD prune via Rayleigh quotient of the fixed centre eigenvector v: theta_1(K(z)) <= u*^T H(z) u* / (v.v) over the box (u* = W^T v, interval corners), prune if theta bound + safety < 1e-4; safety = 8 max_j rho_j + 4 gdef (||H||+||K||) with rho_j = directed ||H(z) v_j|| over the box and gdef = sqrt(L1 Linf) of W^T W - I, asserted < 1e-5; status certified / candidate_witness (centre with rigorous margin > 0 and float ev >= 1e-4; never auto-verified) / unresolved; max_depth 60, box cap 2000000.");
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

    let fams = load_frontier_families(include_str!("z3_frontier_families.txt"));
    assert_eq!(fams.len(), N_FAMILIES, "families");
    for f in fams.iter() {
        let t = &targets[f.target];
        let fam_basis = support_family(&t.k, &f.support);
        let sup: Vec<String> = f.support.iter().map(|x| x.to_string()).collect();
        println!(
            "family,{},target={},k={},dim={},support={}",
            f.name,
            t.name,
            f.support.len(),
            fam_basis.len(),
            sup.join("/")
        );
    }

    let scan3 = fib_points(N_FIB, 3);
    let scan4 = hopf_grid(HOPF_NU, HOPF_N1, HOPF_N2);
    let dirs2 = dir_set(2);
    let dirs3 = dir_set(3);

    let mut n_cert = 0usize;
    let mut n_counter = 0usize;
    let mut n_unres = 0usize;
    let mut n_ctl = 0usize;
    let mut n_r0w = 0usize;
    let mut total_boxes = 0usize;

    for f in fams.iter() {
        let t = &targets[f.target];
        let mut ctx = build_fam_ctx(f, t);
        let control = f.name.starts_with("ctl_");
        let dirs: &Vec<Vec<f64>> = if ctx.d == 3 { &dirs2 } else { &dirs3 };
        let scan = if ctx.d == 3 { &scan3 } else { &scan4 };
        let reps0 = ctx.reps.len();
        let opt0 = optimise(&ctx, scan, dirs).expect("opt0");
        println!(
            "opt0,{},reps={},margin={:.9},lmin7={:.9},scan_margin_pd={:.9},scan_lmin7_pd={:.9},n_pd={},n_scan={},n_starts={},refine_evals={}",
            ctx.name,
            reps0,
            opt0.margin,
            opt0.lmin7,
            opt0.scan_margin_pd,
            opt0.scan_lmin7_pd,
            opt0.n_pd,
            opt0.n_scan,
            opt0.n_starts,
            opt0.refine_evals
        );
        if opt0.margin > 0.0 {
            let b = fam_b(&ctx, &opt0.z);
            println!(
                "witness0,{},margin={:.9},lmin7={:.9},z={:.9}/{:.9}/{:.9}",
                ctx.name, opt0.margin, opt0.lmin7, opt0.z[0], opt0.z[1], opt0.z[2]
            );
            if control {
                println!(
                    "cert,{},status=control_positive,margin={:.9},lmin7={:.9},boxes=0,pd_prune=0,margin_prune=0,leaf=0,max_depth=0",
                    ctx.name, opt0.margin, opt0.lmin7
                );
                n_ctl += 1;
                continue;
            }
            n_r0w += 1;
            let v0 = vtotal_slice(&t.u, &b);
            let fv = |x: &[f64; 9]| vtotal_slice(x, &b);
            let out = run_starts(&fv, FLOW_SEED, ITERS);
            let vs: Vec<f64> = out.iter().map(|r| r.1).collect();
            let n_lt_1e4 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-4).count();
            let n_lt_1e3 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-3).count();
            let n_deeper = vs.iter().filter(|&&v| v < v0 - 1e-4).count();
            let min_v = vs.iter().cloned().fold(f64::INFINITY, f64::min);
            let max_v = vs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "flow,{},n_deeper={},n_lt_1e4={},n_lt_1e3={},min_v={:.9},max_v={:.9}",
                ctx.name, n_deeper, n_lt_1e4, n_lt_1e3, min_v, max_v
            );
            let mut order: Vec<usize> = (0..out.len()).filter(|&i| vs[i] < v0 - 1e-4).collect();
            order.sort_by(|&a, &b2| vs[a].partial_cmp(&vs[b2]).unwrap().then(a.cmp(&b2)));
            let mut added = 0usize;
            for &j in order.iter() {
                let uj = out[j].0;
                let mut dmin = f64::INFINITY;
                for r in ctx.reps.iter() {
                    let mut s2 = 0.0_f64;
                    for k in 0..9 {
                        let dd = uj[k] - r[k];
                        s2 += dd * dd;
                    }
                    dmin = dmin.min(s2.sqrt());
                }
                if dmin > REP_DIST {
                    add_rep(&mut ctx, &uj);
                    added += 1;
                }
            }
            println!("reps,{},before={},added={},final={}", ctx.name, reps0, added, ctx.reps.len());
        } else {
            if control {
                println!("cert,{},status=control_no_witness,margin={:.9},lmin7={:.9},boxes=0,pd_prune=0,margin_prune=0,leaf=0,max_depth=0", ctx.name, opt0.margin, opt0.lmin7);
                println!("reps,{},before={},added=0,final={}", ctx.name, reps0, reps0);
                continue;
            }
            println!("witness0,{},status=none", ctx.name);
            println!("reps,{},before={},added=0,final={}", ctx.name, reps0, reps0);
        }
        let q = quotient_basis(&ctx);
        println!(
            "quot,{},kern_dim=2,sv_gap={:.3e},kern_res={:.3e},w_orth={:.3e}",
            ctx.name, q.sv_gap, q.kern_res, q.orth
        );
        let res = certify_family(&ctx, &q);
        total_boxes += res.n_boxes;
        println!(
            "cert,{},status={},boxes={},pd_prune={},margin_prune={},leaf={},max_depth={},rho={:.1e},r_max={:.3e}",
            ctx.name,
            res.status,
            res.n_boxes,
            res.pd_prune,
            res.margin_prune,
            res.n_leaf,
            res.max_depth,
            RHO,
            res.r_max
        );
        if let Some((z, m, l)) = res.witness {
            println!(
                "counter,{},margin={:.9},lmin7={:.9},z={:.9}/{:.9}/{:.9}",
                ctx.name, m, l, z[0], z[1], z[2]
            );
        }
        match res.status.as_str() {
            "certified" => n_cert += 1,
            "counterexample" => n_counter += 1,
            _ => n_unres += 1,
        }
    }

    println!(
        "summary,frontier,n_families=10,n_certified={},n_counterexample={},n_unresolved={},total_boxes={}",
        n_cert, n_counter, n_unres, total_boxes
    );
    println!("summary,control,n_families=2,n_witness={}", n_ctl);
    println!(
        "totals,families=12,frontier_certified={},frontier_counterexample={},frontier_unresolved={},control_witness={},round0_frontier_witnesses={},boxes={}",
        n_cert, n_counter, n_unres, n_ctl, n_r0w, total_boxes
    );
    assert_eq!(n_cert, 10, "all frontier families certified");
    assert_eq!(n_counter, 0, "no counterexample");
    assert_eq!(n_unres, 0, "no unresolved family");
    assert_eq!(n_ctl, 2, "both controls witness");
    assert_eq!(n_r0w, 8, "eight frontier families have a round-0 witness");
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frontier_cert_setup_bounds_and_ts9_certificate() {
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
        let fams = load_frontier_families(include_str!("z3_frontier_families.txt"));
        assert_eq!(fams.len(), N_FAMILIES, "families");

        // Jacobi eigenvectors: residual and orthonormality
        let a = vec![vec![2.0, 1.0, 0.5], vec![1.0, 3.0, -0.25], vec![0.5, -0.25, 1.5]];
        let (ev, vecs) = sym_eig_vec(a.clone());
        for e in 0..3 {
            for i in 0..3 {
                let mut av = 0.0_f64;
                for j in 0..3 {
                    av += a[i][j] * vecs[e][j];
                }
                assert!((av - ev[e] * vecs[e][i]).abs() < 1e-10, "eigvec residual");
            }
            for f in 0..3 {
                let mut d = 0.0_f64;
                for i in 0..3 {
                    d += vecs[e][i] * vecs[f][i];
                }
                let want = if e == f { 1.0 } else { 0.0 };
                assert!((d - want).abs() < 1e-10, "eigvec orth");
            }
        }

        // TS quotient and bounds for the initial (23-rep) ts9 family
        let f = fams.iter().find(|f| f.name == "ts9").unwrap();
        let ctx = build_fam_ctx(f, &targets[f.target]);
        assert_eq!(ctx.d, 3, "ts9 dim");
        assert_eq!(ctx.reps.len(), 23, "ts9 reps");
        let q = quotient_basis(&ctx);
        assert_eq!(q.w.len(), 7, "w rows");
        assert_eq!(q.kern.len(), 2, "kern rows");
        assert!(q.kern_res < 1e-8, "kern_res {}", q.kern_res);
        assert!(q.orth < 1e-12, "w orth {}", q.orth);
        assert!(q.sv_gap > 1e5, "sv gap {}", q.sv_gap);

        // bounds valid on representative boxes and points
        let k0 = restrict7(&ctx.h0, &q.w);
        let kk: Vec<Vec<Vec<f64>>> = (0..3).map(|k| restrict7(&ctx.hk[k], &q.w)).collect();
        let test_boxes = [(-1.0, 1.0, -1.0, 1.0), (-0.5, 0.25, 0.1, 0.6), (0.0, 0.125, -0.75, -0.5)];
        for &(s0, s1, t0, t1) in test_boxes.iter() {
            for axis in 0..3 {
                for &sgn in &[1.0_f64, -1.0_f64] {
                    let (lo, hi) = face_bounds(axis, sgn, s0, s1, t0, t1);
                    let zc = face_centre(axis, sgn, s0, s1, t0, t1);
                    assert!(((zc[0] * zc[0] + zc[1] * zc[1] + zc[2] * zc[2]).sqrt() - 1.0).abs() < 1e-12, "centre unit");
                    for k in 0..3 {
                        assert!(lo[k] <= zc[k] && zc[k] <= hi[k], "centre in enclosure");
                    }
                    let mut rad = [0.0_f64; 3];
                    for k in 0..3 {
                        rad[k] = (hi[k] - zc[k]).abs().max((zc[k] - lo[k]).abs());
                    }
                    let mut ub_m = f64::INFINITY;
                    for a in ctx.a_mat.iter() {
                        let mut u1 = 0.0_f64;
                        let mut sc = 0.0_f64;
                        let mut l = 0.0_f64;
                        for k in 0..3 {
                            sc += a[k] * zc[k];
                            u1 += (a[k] * lo[k]).max(a[k] * hi[k]);
                            l += a[k].abs() * rad[k];
                        }
                        ub_m = ub_m.min(u1).min(sc + l);
                    }
                    let mut kc = vec![vec![0.0_f64; 7]; 7];
                    for a in 0..7 {
                        for b in 0..7 {
                            kc[a][b] = k0[a][b] + zc[0] * kk[0][a][b] + zc[1] * kk[1][a][b] + zc[2] * kk[2][a][b];
                        }
                    }
                    let (evk, vecsk) = sym_eig_vec(kc);
                    let v = &vecsk[0];
                    let mut weyl = 0.0_f64;
                    for k in 0..3 {
                        let mut g = 0.0_f64;
                        for a in 0..7 {
                            for b in 0..7 {
                                g += v[a] * kk[k][a][b] * v[b];
                            }
                        }
                        weyl += rad[k] * g.abs();
                    }
                    let ub_l = evk[0] + weyl + 1e-12;
                    // test a point inside the box (the centre itself and a corner shift)
                    for &(fs, ft) in &[(0.5, 0.5), (0.9, 0.1)] {
                        let sv = s0 + fs * (s1 - s0);
                        let tv = t0 + ft * (t1 - t0);
                        let r = (1.0 + sv * sv + tv * tv).sqrt();
                        let (i, j) = match axis {
                            0 => (1, 2),
                            1 => (0, 2),
                            _ => (0, 1),
                        };
                        let mut z = [0.0_f64; 3];
                        z[i] = sv / r;
                        z[j] = tv / r;
                        z[axis] = sgn / r;
                        for k in 0..3 {
                            assert!(lo[k] <= z[k] && z[k] <= hi[k], "point in enclosure");
                        }
                        let mz = fam_margin(&ctx, &z);
                        assert!(mz <= ub_m + 1e-12, "margin <= ub_m");
                        let mut kz = vec![vec![0.0_f64; 7]; 7];
                        for a in 0..7 {
                            for b in 0..7 {
                                kz[a][b] = k0[a][b] + z[0] * kk[0][a][b] + z[1] * kk[1][a][b] + z[2] * kk[2][a][b];
                            }
                        }
                        let muk = sym_eig_vec(kz).0[0];
                        assert!(muk <= ub_l + 1e-12, "lambda_min(K) <= ub_l");
                        // equivalence of the PD criterion on the PD cone
                        let mut h = ctx.h0.clone();
                        for k in 0..3 {
                            for i in 0..9 {
                                for j in 0..9 {
                                    h[i][j] += z[k] * ctx.hk[k][i][j];
                                }
                            }
                        }
                        let ev2 = sym_eig(h)[2];
                        assert_eq!(ev2 >= RHO, muk >= RHO, "PD criterion equivalence");
                    }
                }
            }
        }

        // ts9 at the initial reps certifies
        let res = certify_family(&ctx, &q);
        assert_eq!(res.status, "certified", "ts9 status");
        assert_eq!(res.n_leaf, 0, "ts9 leaves");
        assert!(res.n_boxes > 0 && res.n_boxes < 10000, "ts9 boxes {}", res.n_boxes);
        assert!(res.witness.is_none(), "ts9 no witness");
    }
}
