//! Candidate-choice flow scan of the frontier positive-definite families and
//! controls below the minimum sparse support (wave 51, ADR-420; follow-up to
//! ADR-419).
//!
//! ADR-415..419 mapped the positive-definite frontier at the bottom of the
//! sparse-support lattice: six 10-term PD supports at u_j (UJ10 and the five
//! k13a drops of ADR-419) and four 9-term PD families at Ts (ts9, eff9 and the
//! two ts11 drops of ADR-418), none of which lifted under the iterative
//! representative-accumulation protocol, while the minimum recorded lifts are
//! k11 at u_j and ts10 at Ts. This example asks whether the failure at the PD
//! frontier depends on the choice of member of the family: for each family
//! the prototype (numpy/jax probe_frontier_flow.py: 200000 Gaussian family
//! directions, rng seed 300000 + family index; PD = lambda_min7 > 1e-4;
//! margin = min over the target representatives; ok = PD with positive margin)
//! selects 12 candidates (6 top by margin, 6 evenly spaced quantiles of the
//! remaining sorted ok list) and runs the seed-0x5EED_2026_1244 flow test
//! (N=200, ITERS=3000, lr=0.05). ts9 and eff9 have n_ok = 0 and contribute no
//! candidates.
//!
//! Sections:
//!   (1) setup both targets (u_j fixture, Ts build_target): kernels, reps,
//!       u_j cubic checks;
//!   (2) the 12 families of examples/z3_frontier_families.txt: target, k,
//!       dimension of the critical family at the target, support;
//!   (3) the 120 candidates of examples/z3_frontier_coeffs.txt: target,
//!       family, rank, kind, margin, lambda_min7, V0 and the flow test
//!       (n_deeper, n_lt_1e4, n_lt_1e3, min_v, max_v);
//!   (4) per-family and group summaries (frontier vs controls).
//!
//! Usage: z3_frontier_flow (stdout is results/z3_frontier_flow.csv)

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
#[allow(dead_code)]
const N_STARTS: usize = 200;
#[allow(dead_code)]
const ITERS: usize = 3000;
#[allow(dead_code)]
const LR: f64 = 0.05;
#[allow(dead_code)]
const SEED: u64 = 0x5EED_2026_1242;
const FD_H: f64 = 1e-6;
#[allow(dead_code)]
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

#[allow(dead_code)]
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

#[allow(dead_code)]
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

#[allow(dead_code)]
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

#[allow(dead_code)]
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



#[allow(dead_code)]
const CLUSTER_TOL: f64 = 5e-4;
#[allow(dead_code)]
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






const DROP3_DIRS: usize = 8192;
const DROP3_SEED_BASE: u64 = 0x5EED_2026_4A00;
const N_MIN2: usize = 24;
const N_MIN2_UJ: usize = 16;
const N_MIN2_TS: usize = 8;
#[allow(dead_code)]
const N_DROPS3: usize = 256;

const N_FAMILIES: usize = 12;
const N_CANDS: usize = 120;
const N_BY_FAMILY: usize = 12;
const N_FRONTIER_CANDS: usize = 96;
const N_CONTROL_CANDS: usize = 24;
const N_CLEAN: usize = 23;
const N_FRONTIER_CLEAN: usize = 0;
const N_CONTROL_CLEAN: usize = 23;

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

struct FxCand {
    name: String,
    target: usize,
    family: String,
    rank: usize,
    kind: String,
    support: Vec<usize>,
    b: Vec<f64>,
}

fn load_frontier_coeffs(raw: &str) -> Vec<FxCand> {
    let mut out: Vec<FxCand> = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "cand", "cand prefix");
        let name = parts[1].to_string();
        let mut target = 99usize;
        let mut family = String::new();
        let mut rank = 0usize;
        let mut kind = String::new();
        let mut support: Vec<usize> = Vec::new();
        let mut b: Vec<f64> = Vec::new();
        let mut has_support = false;
        let mut has_b = false;
        let mut i = 2usize;
        while i < parts.len() {
            match parts[i] {
                "target" => {
                    target = match parts[i + 1] {
                        "uj" => 0usize,
                        "ts" => 1usize,
                        other => panic!("target {other}"),
                    };
                    i += 2;
                }
                "family" => {
                    family = parts[i + 1].to_string();
                    i += 2;
                }
                "rank" => {
                    rank = parts[i + 1].parse().expect("rank");
                    i += 2;
                }
                "kind" => {
                    kind = parts[i + 1].to_string();
                    i += 2;
                }
                "support" => {
                    let vals = &parts[i + 1..];
                    support = vals.iter().map(|s| s.parse().expect("support")).collect();
                    has_support = true;
                    break;
                }
                "coeffs" => {
                    let vals = &parts[i + 1..];
                    b = vals.iter().map(|s| s.parse().expect("coeff")).collect();
                    assert_eq!(b.len(), N3, "coeffs width");
                    has_b = true;
                    break;
                }
                other => panic!("unexpected field {other}"),
            }
        }
        if let Some(pos) = out.iter().position(|c| c.name == name) {
            if has_support {
                out[pos].support = support;
            }
            if has_b {
                out[pos].b = b;
            }
        } else {
            out.push(FxCand {
                name,
                target,
                family,
                rank,
                kind,
                support,
                b,
            });
        }
    }
    for c in out.iter() {
        assert!(!c.support.is_empty(), "support {}", c.name);
        assert_eq!(c.b.len(), N3, "coeffs {}", c.name);
    }
    out
}

fn main() {
    let (u_uj, b_fix) = load_joint_fixture();
    let b_global = load_global_coeffs();
    let u_ts = build_target();
    let t_uj = build_ctx("uj", u_uj, load_reps_vec(include_str!("z3_global_lift_reps.txt")));
    let t_ts = build_ctx("ts", u_ts, load_reps_vec(include_str!("z3_ts_global_lift_reps.txt")));
    let targets = [t_uj, t_ts];

    println!("# Candidate-choice flow scan of the frontier positive-definite families and controls at u_j and Ts (wave 51, ADR-420).");
    println!("# Fixtures: examples/z3_frontier_families.txt (12 families), examples/z3_frontier_coeffs.txt (120 candidates), examples/z3_joint_cubic_fixture.txt (u_j), examples/z3_global_lift_reps.txt (4 u_j reps), examples/z3_ts_global_lift_reps.txt (23 Ts reps).");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; H(b) = sum_i b_i H3[i] + 2 u u^T (H3 = 9x9 FD Hessians of the 33 monomials at the target, h=1e-4); lambda_min7 = ev[2]; PD = lambda_min7 > 1e-4; margins b.(M(d)-M(u)) > 0 against the target reps; flows: N=200 xorshift starts seeded 0x5EED_2026_1244, ITERS=3000, lr=0.05, FD tangential gradient h=1e-6, stop if |g_t|<1e-12; n_deeper = endpoint V < V0 - 1e-4.");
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

    let cands = load_frontier_coeffs(include_str!("z3_frontier_coeffs.txt"));
    assert_eq!(cands.len(), N_CANDS, "candidates");
    let zero: Vec<&str> = fams
        .iter()
        .filter(|f| !cands.iter().any(|c| c.family == f.name))
        .map(|f| f.name.as_str())
        .collect();
    assert_eq!(zero, vec!["ts9", "eff9"], "zero-candidate families");

    let mut flow_records: Vec<(String, usize)> = Vec::new();
    for c in cands.iter() {
        let t = &targets[c.target];
        let fam = fams
            .iter()
            .find(|f| f.name == c.family)
            .expect("candidate family");
        assert_eq!(fam.target, c.target, "family target {}", c.name);
        assert_eq!(fam.support, c.support, "family support {}", c.name);
        let nb = c.b.iter().map(|x| x * x).sum::<f64>().sqrt();
        let nzg = gb_norm(&t.g, &c.b);
        let lm = lmin7(&c.b, &t.u, &t.h3);
        let mg = margin_of(&c.b, &t.deltas);
        let v0 = vtotal_slice(&t.u, &c.b);
        let nz: Vec<usize> = (0..N3).filter(|&i| c.b[i].abs() > 1e-12).collect();
        assert_eq!(nz, c.support, "nonzero support {}", c.name);
        assert!((nb - 1.0).abs() < 1e-10, "norm {}", c.name);
        assert!(nzg < 1e-7, "kernel {}", c.name);
        assert!(lm > 1e-4, "PD {}", c.name);
        assert!(mg > 0.0, "margin {}", c.name);
        println!(
            "cand,{},target={},family={},rank={},kind={},k={},margin={:.6},lmin7={:.6},v0={:.9}",
            c.name,
            t.name,
            c.family,
            c.rank,
            c.kind,
            c.support.len(),
            mg,
            lm,
            v0
        );
        let f = |x: &[f64; 9]| vtotal_slice(x, &c.b);
        let res = run_starts(&f, FLOW_SEED, ITERS);
        let vs: Vec<f64> = res.iter().map(|r| r.1).collect();
        let n_lt_1e4 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-4).count();
        let n_lt_1e3 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-3).count();
        let n_deeper = vs.iter().filter(|&&v| v < v0 - 1e-4).count();
        let min_v = vs.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_v = vs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        println!(
            "flow,{},seed=0x5EED_2026_1244,n_deeper={},n_lt_1e4={},n_lt_1e3={},min_v={:.9},max_v={:.9}",
            c.name, n_deeper, n_lt_1e4, n_lt_1e3, min_v, max_v
        );
        flow_records.push((c.family.clone(), n_deeper));
    }

    let mut n_front = 0usize;
    let mut n_front_clean = 0usize;
    let mut fmin = usize::MAX;
    let mut fmax = 0usize;
    let mut n_ctl = 0usize;
    let mut n_ctl_clean = 0usize;
    let mut cmin = usize::MAX;
    let mut cmax = 0usize;
    for f in fams.iter() {
        let ds: Vec<usize> = flow_records
            .iter()
            .filter(|(fam, _)| fam == &f.name)
            .map(|(_, d)| *d)
            .collect();
        if ds.is_empty() {
            println!("summary,{},n_cands=0,n_clean=0,min_deeper=none,max_deeper=none", f.name);
            continue;
        }
        let n_clean = ds.iter().filter(|&&d| d == 0).count();
        let mn = ds.iter().cloned().min().unwrap();
        let mx = ds.iter().cloned().max().unwrap();
        println!(
            "summary,{},n_cands={},n_clean={},min_deeper={},max_deeper={}",
            f.name,
            ds.len(),
            n_clean,
            mn,
            mx
        );
        if f.name.starts_with("ctl_") {
            n_ctl += ds.len();
            n_ctl_clean += n_clean;
            cmin = cmin.min(mn);
            cmax = cmax.max(mx);
        } else {
            n_front += ds.len();
            n_front_clean += n_clean;
            fmin = fmin.min(mn);
            fmax = fmax.max(mx);
        }
    }
    assert_eq!(n_front, N_FRONTIER_CANDS, "frontier cands");
    assert_eq!(n_front_clean, N_FRONTIER_CLEAN, "frontier clean");
    assert_eq!(n_ctl, N_CONTROL_CANDS, "control cands");
    assert_eq!(n_ctl_clean, N_CONTROL_CLEAN, "control clean");
    assert_eq!(n_front_clean + n_ctl_clean, N_CLEAN, "total clean");
    println!("summary,frontier,n_cands={n_front},n_clean={n_front_clean},min_deeper={fmin},max_deeper={fmax}");
    println!("summary,control,n_cands={n_ctl},n_clean={n_ctl_clean},min_deeper={cmin},max_deeper={cmax}");
    println!("summary,zero_candidates,families=ts9/eff9,n=2");
    println!(
        "totals,candidates,n={},families={},families_with_candidates={},n_clean={}",
        cands.len(),
        fams.len(),
        fams.iter()
            .filter(|f| flow_records.iter().any(|(fam, _)| fam == &f.name))
            .count(),
        flow_records.iter().filter(|(_, d)| *d == 0).count()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frontier_fixtures_and_candidates() {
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
        let n_uj_f = fams.iter().filter(|f| f.target == 0 && !f.name.starts_with("ctl_")).count();
        let n_ts_f = fams.iter().filter(|f| f.target == 1 && !f.name.starts_with("ctl_")).count();
        assert_eq!(n_uj_f, 6, "u_j frontier families");
        assert_eq!(n_ts_f, 4, "Ts frontier families");
        assert_eq!(fams.iter().filter(|f| f.name.starts_with("ctl_")).count(), 2, "controls");
        for f in fams.iter() {
            let t = &targets[f.target];
            let want_dim = if f.name.starts_with("ctl_") { 4 } else { 3 };
            assert_eq!(support_family(&t.k, &f.support).len(), want_dim, "family dim {}", f.name);
            let want_k = if f.name == "ctl_k11" {
                11
            } else if f.name == "ctl_ts10" || f.target == 0 {
                10
            } else {
                9
            };
            assert_eq!(f.support.len(), want_k, "family k {}", f.name);
        }
        assert_eq!(
            fams.iter().filter(|f| f.target == 0 && f.support.len() == 10).count(),
            6,
            "u_j 10-term families"
        );
        assert_eq!(
            fams.iter().filter(|f| f.target == 1 && f.support.len() == 9).count(),
            4,
            "Ts 9-term families"
        );
        let cands = load_frontier_coeffs(include_str!("z3_frontier_coeffs.txt"));
        assert_eq!(cands.len(), N_CANDS, "candidates");
        let zero: Vec<&str> = fams
            .iter()
            .filter(|f| !cands.iter().any(|c| c.family == f.name))
            .map(|f| f.name.as_str())
            .collect();
        assert_eq!(zero, vec!["ts9", "eff9"], "zero-candidate families");
        for f in fams.iter() {
            let cs: Vec<&FxCand> = cands.iter().filter(|c| c.family == f.name).collect();
            if zero.contains(&f.name.as_str()) {
                assert!(cs.is_empty(), "empty {}", f.name);
                continue;
            }
            assert_eq!(cs.len(), N_BY_FAMILY, "cands {}", f.name);
            assert_eq!(cs.iter().filter(|c| c.kind == "top").count(), 6, "top {}", f.name);
            assert_eq!(cs.iter().filter(|c| c.kind == "quantile").count(), 6, "quantile {}", f.name);
            for (i, c) in cs.iter().enumerate() {
                assert_eq!(c.rank, i, "rank order {} {}", f.name, c.name);
            }
        }
        for c in cands.iter() {
            let t = &targets[c.target];
            let f = fams.iter().find(|f| f.name == c.family).unwrap();
            assert_eq!(f.target, c.target, "target {}", c.name);
            assert_eq!(f.support, c.support, "support {}", c.name);
            let nb = c.b.iter().map(|x| x * x).sum::<f64>().sqrt();
            assert!((nb - 1.0).abs() < 1e-10, "norm {}", c.name);
            assert!(gb_norm(&t.g, &c.b) < 1e-7, "kernel {}", c.name);
            assert!(lmin7(&c.b, &t.u, &t.h3) > 1e-4, "PD {}", c.name);
            assert!(margin_of(&c.b, &t.deltas) > 0.0, "margin {}", c.name);
            let nz: Vec<usize> = (0..N3).filter(|&i| c.b[i].abs() > 1e-12).collect();
            assert_eq!(nz, c.support, "nonzero support {}", c.name);
        }
    }
}
