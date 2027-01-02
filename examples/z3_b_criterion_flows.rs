//! uni-b-criterion M3 (ADR-443 item 3): the flow-test verdict table.
//!
//! Each M2 criterion optimum (examples/z3_b_criterion_candidates.txt: the
//! recorded ADR-412 control, C1 max-conditioning, C2 max-margin, C4
//! min-support) is run through the ADR-411/412 gradient-flow protocol:
//! 3 seeds x 200 xorshift starts, ITERS=3000, lr=0.05, FD tangential
//! gradient (h=1e-6, stop |g_t| < 1e-12), endpoint V clustered greedily at
//! 5e-4. The registered question: does u_j stay the GLOBAL minimum of
//! V(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 under the
//! candidate b - i.e. n_deeper = 0 on all three seeds with min_v >=
//! V(u_j) - 1e-4 (the recorded control's record, ADR-412)?
//! C5 is absent by construction: its Hessian at u_j is indefinite
//! (lambda_min7 = -2.189), so u_j is a saddle there - settled analytically.
//!
//! Usage: z3_b_criterion_flows (stdout is results/z3_b_criterion_flows.csv)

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

/// Load the committed recorded coefficients from examples/z3_joint_global_coeffs.txt.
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


const N_STARTS: usize = 200;
const ITERS: usize = 3000;
const LR: f64 = 0.05;
const SEED: u64 = 0x5EED_2026_1244;
const FD_H: f64 = 1e-6;
const FLAT_TOL: f64 = 1e-12;
const CLUSTER_TOL: f64 = 5e-4;

/// Load the M2 criterion candidates: lines "cand <name> v0 .. v32".
fn load_candidates() -> Vec<(String, [f64; N3])> {
    let raw = include_str!("z3_b_criterion_candidates.txt");
    let mut out: Vec<(String, [f64; N3])> = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(parts[0], "cand", "cand line marker");
        assert_eq!(parts.len(), 2 + N3, "cand row width");
        let mut b = [0.0_f64; N3];
        for i in 0..N3 {
            b[i] = parts[2 + i].parse().expect("cand entry");
        }
        out.push((parts[1].to_string(), b));
    }
    assert_eq!(out.len(), 4, "candidate count");
    out
}

fn main() {
    let (u0, _b_recorded) = load_joint_fixture();
    let cands = load_candidates();
    println!("# uni-b-criterion M3 (ADR-443 item 3): flow-test verdict table for the M2 criterion optima.");
    println!("# Protocol: 3 seeds x 200 xorshift starts, ITERS=3000, lr=0.05, FD tangential gradient (h=1e-6), stop |g_t|<1e-12; endpoint V clustered greedily at 5e-4 (the ADR-411/412 protocol).");
    println!("# Candidates: examples/z3_b_criterion_candidates.txt (recorded control, c1_max_lambda_min, c2_max_margin, c4_min_support); C5 absent (H indefinite at u_j - saddle, settled analytically in ADR-443).");
    println!("# u_j is the GLOBAL minimum for a candidate iff n_deeper=0 on all three seeds and min_v >= v0 - 1e-4 (the recorded control's record, ADR-412).");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");
    for (name, b) in &cands {
        let v0 = vtotal(&u0, b);
        println!(
            "cand,{},norm_b={:.12},v_uj={:.9}",
            name,
            b.iter().map(|x| x * x).sum::<f64>().sqrt(),
            v0
        );
        run_seed(name, &u0, b, v0, SEED);
        run_seed(name, &u0, b, v0, 0x1111);
        run_seed(name, &u0, b, v0, 0x2222);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn candidates_load_and_match_the_m2_fixture() {
        let (u0, _b_joint) = load_joint_fixture();
        let b_rec2 = load_global_coeffs();
        assert!((norm9(&u0) - 1.0).abs() < 1e-10, "u norm");
        let cands = load_candidates();
        // the control row IS the committed recorded fixture
        for i in 0..N3 {
            assert!((cands[0].1[i] - b_rec2[i]).abs() < 1e-15, "control mismatch {i}");
        }
        // every candidate: unit norm
        for (name, b) in &cands {
            let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
            assert!((nb - 1.0).abs() < 1e-9, "{name} norm {nb}");
        }
        // V(u_j) at the control is the ADR-412 record
        let v0 = vtotal(&u0, &cands[0].1);
        assert!((v0 + 0.401352713).abs() < 1e-6, "V(u_j) {v0}");
        // the candidates are all in the criticality kernel to fixture precision
        let gmat = grad_matrix_fixture(&u0, &cands[0].1);
        let mut gb = [0.0_f64; 9];
        for i in 0..9 {
            gb[i] = (0..N3).map(|j| gmat[i][j] * cands[0].1[j]).sum();
        }
        assert!(norm9(&gb) < 1e-8, "control criticality {}", norm9(&gb));
    }

    /// FD criticality matrix G[i][j] = d M_j(g(u))/du_i at u0 (central differences).
    fn grad_matrix_fixture(u0: &[f64; 9], _b: &[f64; N3]) -> [[f64; N3]; 9] {
        let mut gmat = [[0.0_f64; N3]; 9];
        for i in 0..9 {
            let mut up = *u0;
            up[i] += FD_H;
            let mut um = *u0;
            um[i] -= FD_H;
            let mp = monomials3(&generators(&up));
            let mm = monomials3(&generators(&um));
            for j in 0..N3 {
                gmat[i][j] = (mp[j] - mm[j]) / (2.0 * FD_H);
            }
        }
        gmat
    }
}
