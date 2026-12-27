//! Sparse-support lift at the joint CKM+lepton optimal orientation u_j (wave 44,
//! ADR-413; follow-up to ADR-411/412).
//!
//! ADR-412 found a full 33-term cubic (examples/z3_joint_global_coeffs.txt) whose
//! sampled-flow global minimum is u_j by an iterative lift over the 26-dim cubic
//! critical family at u_j (kernel of the 9x33 gradient matrix), using margins
//! b.(M(d) - M(u_j)) > 0 against 4 deep-minimum representatives
//! (examples/z3_global_lift_reps.txt). ADR-411 had shown the recorded 9-term Ts
//! and 10-term u_j sparse cubics have deeper competing minima. This example asks
//! whether a SPARSE support can also be lifted.
//!
//! Sections:
//!   (1) setup: rank-7 gradient matrix G (9x33, FD h=1e-6) at u_j, orthonormal
//!       kernel basis K (33x26) by Gram-Schmidt, ||G b_recorded||, ||G b_global||,
//!       ||K^T K - I||, the 4 reps and the ADR-412 margins of the global cubic
//!       (1.467597, 0.662426, 1.114904, 0.709318);
//!   (2) recorded sparse supports: ts9 [3,6,7,9,20,27,29,31,32] and
//!       uj10 [4,6,7,9,10,13,20,27,31,32]; nullspace dimension d of K[not S] in
//!       R^26; 200000 Gaussian unit directions per family (xorshift seed
//!       0x5EED_2026_4413 for ts9, 0x5EED_2026_4414 for the uj10 rounds);
//!       lambda_min7 = 3rd eigenvalue of H(b) = sum b_i H3[i] + 2 u_j u_j^T
//!       (H3 = 9x9 FD Hessians of the 33 monomials at u_j, h=1e-4); PD =
//!       lambda_min7 > 1e-4; margins against the 4 reps; for uj10 up to 2 lift
//!       rounds (round r: best PD+margin candidate, 200 starts, seed
//!       0x5EED_2026_1244, ITERS=3000; add deep endpoints at distance > 0.08 as
//!       representatives; rescan);
//!   (3) sparse survey (xorshift seed 0x5EED_2026_4415): 400 random supports for
//!       k=8..12 and 150 for k=13..16, 256 Gaussian directions each; count
//!       supports with a PD direction;
//!   (4) the three sparse lift candidates (examples/z3_sparse_global_coeffs.txt,
//!       found by the iterative lift on supports drawn by the prototype survey):
//!       support, ||b||, ||G b||, 9x9 Hessian eigenvalues, V(u_j), margins, and
//!       the full 3-seed flow test (seeds 0x5EED_2026_1244, 0x1111, 0x2222;
//!       200 starts, ITERS=3000, lr=0.05, clustered at 5e-4).
//!
//! Usage: z3_sparse_lift (stdout is results/z3_sparse_lift.csv)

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

#[allow(dead_code)]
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
const SEED: u64 = 0x5EED_2026_1244;
const FD_H: f64 = 1e-6;
const FLAT_TOL: f64 = 1e-12;
const CLUSTER_TOL: f64 = 5e-4;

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

fn run_seed(label: &str, u0: &[f64; 9], b: &[f64; N3], v0: f64, seed: u64) {
    let gens0 = generators(u0);
    let mut rng = Rng::new(seed);
    let f = |u: &[f64; 9]| vtotal(u, b);
    let mut n_close_1e4 = 0usize;
    let mut n_close_1e3 = 0usize;
    let mut n_deeper = 0usize;
    let mut n_gap_1e6 = 0usize;
    let mut n_gap_1e4 = 0usize;
    let mut n_gap_1e3 = 0usize;
    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    let mut all_v: Vec<f64> = Vec::with_capacity(N_STARTS);
    let mut min_dist_close = f64::INFINITY;
    for _s in 0..N_STARTS {
        let mut u = [0.0_f64; 9];
        for x in u.iter_mut() {
            *x = 2.0 * rng.next() - 1.0;
        }
        let n = norm9(&u);
        for x in u.iter_mut() {
            *x /= n;
        }
        let mut gap = 0.0_f64;
        for _it in 0..ITERS {
            let g = grad_fd(&f, &u, FD_H);
            let gu = dot9(&g, &u);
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
            let un = norm9(&u);
            for x in u.iter_mut() {
                *x /= un;
            }
        }
        let v = vtotal(&u, b);
        all_v.push(v);
        let ge = generators(&u);
        let mut d2 = 0.0_f64;
        for i in 0..8 {
            let dd = ge[i] - gens0[i];
            d2 += dd * dd;
        }
        let dist = d2.sqrt();
        if (v - v0).abs() < 1e-4 {
            n_close_1e4 += 1;
            min_dist_close = min_dist_close.min(dist);
        }
        if (v - v0).abs() < 1e-3 {
            n_close_1e3 += 1;
        }
        if v < v0 - 1e-4 {
            n_deeper += 1;
        }
        if gap < 1e-6 {
            n_gap_1e6 += 1;
        }
        if gap >= 1e-4 {
            n_gap_1e4 += 1;
        }
        if gap >= 1e-3 {
            n_gap_1e3 += 1;
        }
        min_v = min_v.min(v);
        max_v = max_v.max(v);
    }
    println!(
        "{label},flows,seed=0x{seed:X},n_lt_1e4={},n_lt_1e3={},n_deeper={},min_v={:.9},max_v={:.9},v0={:.9},gd_lt_1e4={}",
        n_close_1e4, n_close_1e3, n_deeper, min_v, max_v, v0, if min_dist_close < 1e-3 { 1 } else { 0 }
    );
    println!(
        "{label},convergence,n_gap_lt_1e6={},n_gap_ge_1e4={},n_gap_ge_1e3={}",
        n_gap_1e6, n_gap_1e4, n_gap_1e3
    );
    all_v.sort_by(|a, b2| a.partial_cmp(b2).unwrap());
    let mut clusters: Vec<(f64, f64, usize)> = Vec::new();
    let mut i = 0usize;
    while i < all_v.len() {
        let start = all_v[i];
        let mut j = i;
        let mut sum = 0.0_f64;
        while j < all_v.len() && (all_v[j] - start).abs() < CLUSTER_TOL {
            sum += all_v[j];
            j += 1;
        }
        let cnt = j - i;
        clusters.push((sum / cnt as f64, start, cnt));
        i = j;
    }
    for (mean, vmin, cnt) in &clusters {
        println!("{label},cluster,v_mean={:.6},v_min={:.6},n={}", mean, vmin, cnt);
    }
}

const N_REPS: usize = 4;
const SCAN_MAIN: usize = 200000;
const SCAN_SURVEY: usize = 256;
const SCAN_SEED_TS9: u64 = 0x5EED_2026_4413;
const SCAN_SEED_UJ10: u64 = 0x5EED_2026_4414;
const SCAN_SEED_SURVEY: u64 = 0x5EED_2026_4415;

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
    let raw = include_str!("z3_global_lift_reps.txt");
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
    let raw = include_str!("z3_sparse_global_coeffs.txt");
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

struct Scan {
    best_lmin: f64,
    best_lmin_b: Vec<f64>,
    n_pd: usize,
    best_margin_pd: f64,
    best_margin_pd_b: Vec<f64>,
    n_ok: usize,
}

fn scan_family(
    kbasis: &[Vec<f64>],
    c_basis: &[Vec<f64>],
    deltas: &[Vec<f64>],
    h3: &[Vec<Vec<f64>>],
    u0: &[f64; 9],
    rng: &mut Rng,
    n: usize,
) -> Scan {
    let mut s = Scan {
        best_lmin: f64::NEG_INFINITY,
        best_lmin_b: vec![0.0; N3],
        n_pd: 0,
        best_margin_pd: f64::NEG_INFINITY,
        best_margin_pd_b: vec![0.0; N3],
        n_ok: 0,
    };
    for _ in 0..n {
        let b = sample_b(kbasis, c_basis, rng);
        let lm = lmin7(&b, u0, h3);
        if lm > s.best_lmin {
            s.best_lmin = lm;
            s.best_lmin_b = b.clone();
        }
        let m = margin_of(&b, deltas);
        if lm > 1e-4 {
            s.n_pd += 1;
            if m > s.best_margin_pd {
                s.best_margin_pd = m;
                s.best_margin_pd_b = b.clone();
            }
            if m > 0.0 {
                s.n_ok += 1;
            }
        }
    }
    s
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
    let (u0, b_fix) = load_joint_fixture();
    let b_global = load_global_coeffs();
    let reps = load_reps();
    let deltas = rep_deltas(&u0, &reps);
    let g = monomial_grads(&u0);
    let kbasis = kernel_basis(&g);
    let h3 = hess_monomials(&u0);
    let m0 = monos_at(&u0);
    let nkb = kbasis.len();
    let mut orth_dev = 0.0_f64;
    for a in 0..nkb {
        for c in 0..nkb {
            let d: f64 = (0..N3).map(|i| kbasis[a][i] * kbasis[c][i]).sum();
            let want = if a == c { 1.0 } else { 0.0 };
            orth_dev = orth_dev.max((d - want).abs());
        }
    }
    let nb_global = b_global.iter().map(|x| x * x).sum::<f64>().sqrt();
    let v0_global = vtotal_slice(&u0, &b_global);
    let lm_global = lmin7(&b_global, &u0, &h3);
    let mg = margins_vec(&b_global, &deltas);

    println!("# Sparse-support lift at the joint orientation u_j (wave 44, ADR-413): kernel, recorded sparse supports, sparse survey, and the three sparse lift candidates.");
    println!("# Fixtures: examples/z3_joint_cubic_fixture.txt (u_j), examples/z3_joint_global_coeffs.txt (ADR-412 global cubic), examples/z3_global_lift_reps.txt (4 deep-minimum representatives), examples/z3_sparse_global_coeffs.txt (3 sparse lift candidates).");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; H(b) = sum_i b_i H3[i] + 2 u_j u_j^T (H3 = 9x9 FD Hessians of the 33 monomials at u_j, h=1e-4); lambda_min7 = ev[2]; PD = lambda_min7 > 1e-4; margins b.(M(d)-M(u_j)) > 0 against the 4 reps; Gaussian family directions (Box-Muller xorshift); flows: N=200 xorshift starts, ITERS=3000, lr=0.05, FD tangential gradient h=1e-6, stop if |g_t|<1e-12, endpoint V clustered at 5e-4.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7,v8");
    println!(
        "setup,kernel,rank={},kernel_dim={},norm_gb_fix={:.3e},norm_gb_global={:.3e},norm_b_global={:.12},orth_dev={:.3e}",
        N3 - nkb,
        nkb,
        gb_norm(&g, &b_fix),
        gb_norm(&g, &b_global),
        nb_global,
        orth_dev
    );
    println!(
        "setup,b_global,v0={:.9},lmin7={:.6},m0={:.6},m1={:.6},m2={:.6},m3={:.6}",
        v0_global, lm_global, mg[0], mg[1], mg[2], mg[3]
    );

    let ts9: Vec<usize> = vec![3, 6, 7, 9, 20, 27, 29, 31, 32];
    let uj10: Vec<usize> = vec![4, 6, 7, 9, 10, 13, 20, 27, 31, 32];
    {
        let c = support_family(&kbasis, &ts9);
        let mut rng = Rng::new(SCAN_SEED_TS9);
        let s = scan_family(&kbasis, &c, &deltas, &h3, &u0, &mut rng, SCAN_MAIN);
        if s.n_pd == 0 {
            println!(
                "ts9,scan,dim={},samples={},best_lmin={:.6},n_pd=0,best_margin_pd=none,n_ok=0",
                c.len(),
                SCAN_MAIN,
                s.best_lmin
            );

        } else {
            println!(
                "ts9,scan,dim={},samples={},best_lmin={:.6},n_pd={},best_margin_pd={:.6},n_ok={}",
                c.len(),
                SCAN_MAIN,
                s.best_lmin,
                s.n_pd,
                s.best_margin_pd,
                s.n_ok
            );
        }
    }
    {
        let c = support_family(&kbasis, &uj10);
        let d = c.len();
        let mut rng = Rng::new(SCAN_SEED_UJ10);
        let mut reps_local: Vec<[f64; 9]> = reps.to_vec();
        let mut deltas_local = deltas.clone();
        let mut outcome = "rounds_exhausted";
        for rnd in 0..2 {
            let s = scan_family(&kbasis, &c, &deltas_local, &h3, &u0, &mut rng, SCAN_MAIN);
            if s.n_pd == 0 {
                println!(
                    "uj10,scan,round={rnd},dim={d},samples={},best_lmin={:.6},n_pd=0,best_margin_pd=none,n_ok=0",
                    SCAN_MAIN, s.best_lmin
                );
            } else {
                println!(
                    "uj10,scan,round={rnd},dim={d},samples={},best_lmin={:.6},n_pd={},best_margin_pd={:.6},n_ok={}",
                    SCAN_MAIN, s.best_lmin, s.n_pd, s.best_margin_pd, s.n_ok
                );
            }
            if s.n_ok == 0 {
                outcome = "no_pd_margin";
                break;
            }
            let b = &s.best_margin_pd_b;
            let v0 = vtotal_slice(&u0, b);
            let lm = lmin7(b, &u0, &h3);
            let f = |x: &[f64; 9]| vtotal_slice(x, b);
            let res = run_starts(&f, SEED, ITERS);
            let vs: Vec<f64> = res.iter().map(|r| r.1).collect();
            let n_lt_1e4 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-4).count();
            let n_lt_1e3 = vs.iter().filter(|&&v| (v - v0).abs() < 1e-3).count();
            let n_deeper = vs.iter().filter(|&&v| v < v0 - 1e-4).count();
            let min_v = vs.iter().cloned().fold(f64::INFINITY, f64::min);
            let max_v = vs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "uj10,candidate,round={rnd},margin={:.6},lmin7={:.6},v0={:.6}",
                s.best_margin_pd, lm, v0
            );
            println!(
                "uj10,flows,round={rnd},seed=0x{SEED:X},n_lt_1e4={n_lt_1e4},n_lt_1e3={n_lt_1e3},n_deeper={n_deeper},min_v={min_v:.6},max_v={max_v:.6}"
            );
            report_clusters(&format!("uj10,r{rnd}"), &vs, CLUSTER_TOL);
            if n_deeper == 0 {
                outcome = "GLOBAL";
                break;
            }
            let mut order: Vec<usize> = (0..res.len()).filter(|&i| vs[i] < v0 - 1e-4).collect();
            order.sort_by(|&a, &b2| vs[a].partial_cmp(&vs[b2]).unwrap());
            let mut added = 0usize;
            for &j in order.iter() {
                let uj = res[j].0;
                let mut dmin = f64::INFINITY;
                for r in reps_local.iter() {
                    let mut s2 = 0.0_f64;
                    for k in 0..9 {
                        let dd = uj[k] - r[k];
                        s2 += dd * dd;
                    }
                    dmin = dmin.min(s2.sqrt());
                }
                if dmin > 0.08 {
                    reps_local.push(uj);
                    let mr = monos_at(&uj);
                    deltas_local.push((0..N3).map(|i| mr[i] - m0[i]).collect());
                    added += 1;
                }
            }
            println!(
                "uj10,reps,round={rnd},added={added},total={}",
                reps_local.len()
            );
        }
        println!("uj10,lift,outcome={outcome}");
    }

    let mut rng_s = Rng::new(SCAN_SEED_SURVEY);
    for k in 8..=16usize {
        let n_sup = if k <= 12 { 400usize } else { 150usize };
        let mut n_pd_sup = 0usize;
        let mut best_lmin = f64::NEG_INFINITY;
        let mut best_margin_survey = f64::NEG_INFINITY;
        let mut any_pd = false;
        let mut dim_min = 100usize;
        let mut dim_max = 0usize;
        for _s in 0..n_sup {
            let mut idx: Vec<usize> = (0..N3).collect();
            for j in 0..k {
                let r = j + (rng_s.next() * ((N3 - j) as f64)) as usize;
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
            let sc = scan_family(&kbasis, &c, &deltas, &h3, &u0, &mut rng_s, SCAN_SURVEY);
            if sc.best_lmin > best_lmin {
                best_lmin = sc.best_lmin;
            }
            if sc.n_pd > 0 {
                n_pd_sup += 1;
                any_pd = true;
                if sc.best_margin_pd > best_margin_survey {
                    best_margin_survey = sc.best_margin_pd;
                }
            }
        }
        if any_pd {
            println!(
                "survey,k={k},n_sup={n_sup},dim_min={dim_min},dim_max={dim_max},n_pd_sup={n_pd_sup},best_lmin={best_lmin:.6},best_margin_pd={best_margin_survey:.6}"
            );
        } else {
            println!(
                "survey,k={k},n_sup={n_sup},dim_min={dim_min},dim_max={dim_max},n_pd_sup={n_pd_sup},best_lmin={best_lmin:.6},best_margin_pd=none"
            );
        }
    }

    let cands = load_candidates();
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
        let neg = ev.iter().filter(|&&x| x < -1e-6).count();
        let zeros = ev.iter().filter(|&&x| x.abs() <= 1e-6).count();
        let pos = ev.iter().filter(|&&x| x > 1e-4).count();
        let min_pos = ev
            .iter()
            .copied()
            .filter(|&x| x > 1e-4)
            .fold(f64::INFINITY, |m, x| m.min(x));
        let mm = margins_vec(b, &deltas);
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
            "{},margins,r0={:.6},r1={:.6},r2={:.6},r3={:.6}",
            cand.name, mm[0], mm[1], mm[2], mm[3]
        );
        let f = |x: &[f64; 9]| vtotal_slice(x, b);
        let seeds: [(&str, u64); 3] = [("s1", SEED), ("s2", 0x1111), ("s3", 0x2222)];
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
    fn sparse_fixtures_are_critical_pd_and_supported() {
        let (u0, _b_recorded) = load_joint_fixture();
        let reps = load_reps();
        for (i, r) in reps.iter().enumerate() {
            assert!((norm9(r) - 1.0).abs() < 1e-10, "rep {i} norm");
        }
        let deltas = rep_deltas(&u0, &reps);
        let b_global = load_global_coeffs();
        let mg = margins_vec(&b_global, &deltas);
        assert!((mg[0] - 1.467597).abs() < 1e-4, "m0 {}", mg[0]);
        assert!((mg[1] - 0.662426).abs() < 1e-4, "m1 {}", mg[1]);
        assert!((mg[2] - 1.114904).abs() < 1e-4, "m2 {}", mg[2]);
        assert!((mg[3] - 0.709318).abs() < 1e-4, "m3 {}", mg[3]);
        let g = monomial_grads(&u0);
        let kbasis = kernel_basis(&g);
        assert_eq!(kbasis.len(), 26, "kernel dim");
        let h3 = hess_monomials(&u0);
        let cands = load_candidates();
        assert_eq!(cands.len(), 3, "candidate count");
        let mut sizes: Vec<usize> = cands.iter().map(|c| c.support.len()).collect();
        sizes.sort();
        assert_eq!(sizes, vec![14, 15, 16], "support sizes");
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
            let pos = ev.iter().filter(|&&x| x > 1e-4).count();
            assert_eq!(neg, 0, "{} neg {neg}", c.name);
            assert_eq!(pos, 7, "{} pos {pos}", c.name);
            assert!(margin_of(&c.b, &deltas) > 0.0, "{} margin", c.name);
        }
    }
}
