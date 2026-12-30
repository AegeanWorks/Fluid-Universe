//! Constrained margin optimisation over the positive-definite cone with
//! accumulated representatives at u_j and Ts (wave 52, ADR-421; follow-up to
//! ADR-420 open step c).
//!
//! ADR-420 left one Route-2 protocol untested at the positive-definite
//! frontier: the iterative lift protocol with the representative set
//! accumulated from the deep flow endpoints, but replacing the sampled scan
//! for a candidate by a constrained optimisation of the margin over the PD
//! cone. This example maximises, for each of the 12 families of
//! examples/z3_frontier_families.txt (6 u_j 10-term and 4 Ts 9-term frontier
//! families, controls ctl_k11 and ctl_ts10), the margin
//! m(z) = min_r b.(M(d_r) - M(u_target)) over b = B z on the unit sphere with
//! the PD constraint lambda_min7(b) >= 1e-4, deterministically (dense sphere
//! scan + pattern-search refinement), runs the seed-0x5EED_2026_1244 flow test
//! on the optimiser's candidate, adds deep endpoints at distance > 0.08 to the
//! representatives, and repeats until a lift (n_deeper = 0), no positive PD
//! margin remains, no new representative is added, or the round cap is hit.
//!
//! Sections:
//!   (1) setup both targets (u_j fixture, Ts build_target): kernels, reps,
//!       u_j cubic checks;
//!   (2) the 12 families of examples/z3_frontier_families.txt: target, k,
//!       dimension of the critical family at the target, support;
//!   (3) per family and round: optimiser result (opt), candidate coefficients
//!       (cand), flow test (flow), representative accumulation (reps), round
//!       status (round); per-family and group summaries.
//!
//! Usage: z3_frontier_opt (stdout is results/z3_frontier_opt.csv)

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

fn main() {
    let (u_uj, b_fix) = load_joint_fixture();
    let b_global = load_global_coeffs();
    let u_ts = build_target();
    let t_uj = build_ctx("uj", u_uj, load_reps_vec(include_str!("z3_global_lift_reps.txt")));
    let t_ts = build_ctx("ts", u_ts, load_reps_vec(include_str!("z3_ts_global_lift_reps.txt")));
    let targets = [t_uj, t_ts];

    println!("# Constrained margin optimisation over the positive-definite cone with accumulated representatives at u_j and Ts (wave 52, ADR-421).");
    println!("# Families: examples/z3_frontier_families.txt (12 families: 6 u_j 10-term and 4 Ts 9-term frontier families, controls ctl_k11 and ctl_ts10).");
    println!("# V(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; b = B z on the unit sphere (B = orthonormal family basis, support = family support); H(z) = 2 u u^T + sum_k z_k Hk (Hk = 9x9 FD Hessians of the monomials at the target, h=1e-4); lmin7 = ev[2]; PD = lmin7 >= 1e-4; margin m(z) = min_r b.(M(d_r)-M(u)) over accumulated representatives; scan = 100000 Fibonacci sphere points (d=3) or 36x56x56 Hopf grid (d=4); refinement = pattern search from the 8 top diverse PD scan points (180 circle directions d=3, 160 Fibonacci S^2 directions d=4; h0=0.05, 24 halvings, max 80 accepted moves per scale); flows: N=200 xorshift starts seeded 0x5EED_2026_1244, ITERS=3000, lr=0.05, FD tangential gradient h=1e-6, stop if |g_t|<1e-12, deep endpoint = V < V0 - 1e-4, deep endpoints at distance > 0.08 from current reps added as reps; up to 6 rounds.");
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

    struct FamSummary {
        name: String,
        control: bool,
        status: String,
        n_deeper0: Option<usize>,
    }
    let mut summaries: Vec<FamSummary> = Vec::new();
    let mut total_rounds = 0usize;

    for f in fams.iter() {
        let t = &targets[f.target];
        let mut ctx = build_fam_ctx(f, t);
        let dirs: &Vec<Vec<f64>> = if ctx.d == 3 { &dirs2 } else { &dirs3 };
        let scan = if ctx.d == 3 { &scan3 } else { &scan4 };
        let mut status = String::from("rounds_exhausted");
        let mut rounds = 0usize;
        let mut margin0: Option<f64> = None;
        let mut lmin70: Option<f64> = None;
        let mut v00: Option<f64> = None;
        let mut n_deeper0: Option<usize> = None;
        let mut min_v0: Option<f64> = None;
        let mut added_total = 0usize;
        for rnd in 0..MAX_ROUNDS {
            rounds += 1;
            total_rounds += 1;
            let n_reps_before = ctx.reps.len();
            let opt = optimise(&ctx, scan, dirs);
            let res = match opt {
                None => {
                    println!(
                        "opt,{},round={},reps={},margin=none,lmin7=none,scan_margin_pd=none,scan_lmin7_pd=none,n_pd=0,n_scan={},n_starts=0,refine_evals=0",
                        ctx.name, rnd, n_reps_before, scan.n
                    );
                    status = String::from("no_pd_direction");
                    println!("round,{},round={},status={}", ctx.name, rnd, status);
                    break;
                }
                Some(r) => r,
            };
            println!(
                "opt,{},round={},reps={},margin={:.9},lmin7={:.9},scan_margin_pd={:.9},scan_lmin7_pd={:.9},n_pd={},n_scan={},n_starts={},refine_evals={}",
                ctx.name,
                rnd,
                n_reps_before,
                res.margin,
                res.lmin7,
                res.scan_margin_pd,
                res.scan_lmin7_pd,
                res.n_pd,
                res.n_scan,
                res.n_starts,
                res.refine_evals
            );
            let b = fam_b(&ctx, &res.z);
            let cs: Vec<String> = b.iter().map(|x| format!("{:.17e}", x)).collect();
            println!("cand,{},round={},coeffs={}", ctx.name, rnd, cs.join(" "));
            if rnd == 0 {
                margin0 = Some(res.margin);
                lmin70 = Some(res.lmin7);
            }
            if res.margin <= 0.0 {
                status = String::from("no_positive_margin");
                println!("round,{},round={},status={}", ctx.name, rnd, status);
                break;
            }
            let v0 = vtotal_slice(&t.u, &b);
            if rnd == 0 {
                v00 = Some(v0);
            }
            let fv = |x: &[f64; 9]| vtotal_slice(x, &b);
            let out = run_starts(&fv, FLOW_SEED, ITERS);
            let vs: Vec<f64> = out.iter().map(|r| r.1).collect();
            let n_lt_1e4 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-4).count();
            let n_lt_1e3 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-3).count();
            let n_deeper = vs.iter().filter(|&&v| v < v0 - 1e-4).count();
            let min_v = vs.iter().cloned().fold(f64::INFINITY, f64::min);
            let max_v = vs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            if rnd == 0 {
                n_deeper0 = Some(n_deeper);
                min_v0 = Some(min_v);
            }
            println!(
                "flow,{},round={},seed=0x{:X},n_deeper={},n_lt_1e4={},n_lt_1e3={},min_v={:.9},max_v={:.9}",
                ctx.name, rnd, FLOW_SEED, n_deeper, n_lt_1e4, n_lt_1e3, min_v, max_v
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
            added_total += added;
            println!("reps,{},round={},added={},total={}", ctx.name, rnd, added, ctx.reps.len());
            if n_deeper == 0 {
                status = String::from("lift");
            } else if added == 0 {
                status = String::from("no_new_reps");
            } else if rnd + 1 == MAX_ROUNDS {
                status = String::from("rounds_exhausted");
            } else {
                status = String::from("continue");
            }
            println!("round,{},round={},status={}", ctx.name, rnd, status);
            if status != "continue" {
                break;
            }
        }
        println!(
            "summary,{},status={},rounds={},margin0={},lmin70={},v0_0={},n_deeper0={},min_v0={},added={}",
            ctx.name,
            status,
            rounds,
            margin0.map(|x| format!("{:.9}", x)).unwrap_or_else(|| "none".to_string()),
            lmin70.map(|x| format!("{:.9}", x)).unwrap_or_else(|| "none".to_string()),
            v00.map(|x| format!("{:.9}", x)).unwrap_or_else(|| "none".to_string()),
            n_deeper0.map(|x| x.to_string()).unwrap_or_else(|| "none".to_string()),
            min_v0.map(|x| format!("{:.9}", x)).unwrap_or_else(|| "none".to_string()),
            added_total
        );
        let _ = (rounds, margin0, lmin70, v00, min_v0, added_total);
        summaries.push(FamSummary {
            name: f.name.clone(),
            control: f.name.starts_with("ctl_"),
            status,
            n_deeper0,
        });
    }

    let frontier: Vec<&FamSummary> = summaries.iter().filter(|s| !s.control).collect();
    let control: Vec<&FamSummary> = summaries.iter().filter(|s| s.control).collect();
    let count_status = |v: &Vec<&FamSummary>, st: &str| v.iter().filter(|s| s.status == st).count();
    println!(
        "summary,frontier,n_families={},n_lifts={},n_no_positive_margin={},n_no_new_reps={},n_no_pd_direction={},n_rounds_exhausted={}",
        frontier.len(),
        count_status(&frontier, "lift"),
        count_status(&frontier, "no_positive_margin"),
        count_status(&frontier, "no_new_reps"),
        count_status(&frontier, "no_pd_direction"),
        count_status(&frontier, "rounds_exhausted")
    );
    println!(
        "summary,control,n_families={},n_lifts={},n_no_positive_margin={},n_no_new_reps={},n_no_pd_direction={},n_rounds_exhausted={}",
        control.len(),
        count_status(&control, "lift"),
        count_status(&control, "no_positive_margin"),
        count_status(&control, "no_new_reps"),
        count_status(&control, "no_pd_direction"),
        count_status(&control, "rounds_exhausted")
    );
    let r0_no_flow: Vec<&str> = summaries
        .iter()
        .filter(|s| s.n_deeper0.is_none())
        .map(|s| s.name.as_str())
        .collect();
    println!(
        "summary,round0_no_flow,families={},n={}",
        r0_no_flow.join("/"),
        r0_no_flow.len()
    );
    println!(
        "totals,families={},lifts={},frontier_lifts={},control_lifts={},no_positive_margin={},rounds={}",
        summaries.len(),
        summaries.iter().filter(|s| s.status == "lift").count(),
        frontier.iter().filter(|s| s.status == "lift").count(),
        control.iter().filter(|s| s.status == "lift").count(),
        summaries.iter().filter(|s| s.status == "no_positive_margin").count(),
        total_rounds
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frontier_opt_setup_and_families() {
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
        assert_eq!(targets[0].reps.len(), 4, "uj reps");
        assert_eq!(targets[1].reps.len(), 23, "ts reps");
        let fams = load_frontier_families(include_str!("z3_frontier_families.txt"));
        assert_eq!(fams.len(), N_FAMILIES, "families");
        let scans = [fib_points(1000, 3), hopf_grid(8, 8, 8)];
        assert_eq!(scans[0].n, 1000, "fib scan n");
        assert_eq!(scans[1].n, 512, "hopf scan n");
        for s in scans.iter() {
            for i in 0..s.n {
                let n2: f64 = s.z(i).iter().map(|x| x * x).sum();
                assert!((n2 - 1.0).abs() < 1e-12, "scan unit norm");
            }
        }
        let dirs2 = dir_set(2);
        let dirs3 = dir_set(3);
        assert_eq!(dirs2.len(), DIRS_T2, "dirs2");
        assert_eq!(dirs3.len(), DIRS_T3, "dirs3");
        for v in dirs2.iter().chain(dirs3.iter()) {
            let n2: f64 = v.iter().map(|x| x * x).sum();
            assert!((n2 - 1.0).abs() < 1e-12, "dir unit norm");
        }
        let mut n3 = 0usize;
        let mut n4 = 0usize;
        for f in fams.iter() {
            let t = &targets[f.target];
            let ctx = build_fam_ctx(f, t);
            let want_dim = if f.name.starts_with("ctl_") { 4 } else { 3 };
            assert_eq!(ctx.d, want_dim, "dim {}", f.name);
            if ctx.d == 3 {
                n3 += 1;
            } else {
                n4 += 1;
            }
            assert_eq!(ctx.a_mat.len(), t.reps.len(), "a rows {}", f.name);
            for di in 0..ctx.d {
                let n2: f64 = ctx.b_basis[di].iter().map(|x| x * x).sum();
                assert!((n2 - 1.0).abs() < 1e-12, "basis norm {}", f.name);
                for dj in 0..ctx.d {
                    let dd: f64 = ctx.b_basis[di]
                        .iter()
                        .zip(ctx.b_basis[dj].iter())
                        .map(|(x, y)| x * y)
                        .sum();
                    let want = if di == dj { 1.0 } else { 0.0 };
                    assert!((dd - want).abs() < 1e-10, "basis orth {}", f.name);
                }
                for &s in f.support.iter() {
                    // support of a family basis vector may cancel; only check the whole space
                    let _ = s;
                }
            }
            // the family space lies in the support: any z gives b with support inside family support
            let zz: Vec<f64> = if ctx.d == 3 {
                normalize_slice(&[1.0, 0.0, 0.0])
            } else {
                normalize_slice(&[0.5, 0.5, 0.5, 0.5])
            };
            let b = fam_b(&ctx, &zz);
            let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
            assert!((nb - 1.0).abs() < 1e-10, "b norm {}", f.name);
            assert!(gb_norm(&t.g, &b) < 1e-7, "kernel {}", f.name);
            let mut in_s = vec![false; N3];
            for &s in f.support.iter() {
                in_s[s] = true;
            }
            for i in 0..N3 {
                if !in_s[i] {
                    assert!(b[i].abs() < 1e-12, "support {}", f.name);
                }
            }
            let l = fam_lmin(&ctx, &zz);
            assert!(l.is_finite(), "lmin finite {}", f.name);
            let m = fam_margin(&ctx, &zz);
            assert!(m.is_finite(), "margin finite {}", f.name);
        }
        assert_eq!(n3, 10, "d=3 families");
        assert_eq!(n4, 2, "d=4 families");
        // tangent basis orthonormality
        let z = normalize_slice(&[0.3, -0.5, 0.8]);
        let tb = tangent_basis(&z);
        assert_eq!(tb.len(), 2, "tangent dim");
        for a in 0..tb.len() {
            assert!((dotd(&tb[a], &z)).abs() < 1e-12, "tangent perp");
            for c in 0..tb.len() {
                let want = if a == c { 1.0 } else { 0.0 };
                assert!((dotd(&tb[a], &tb[c]) - want).abs() < 1e-10, "tangent orth");
            }
        }
    }
}
