//! Gradient-flow test of a cubic Z3-invariant trace-ring potential whose
//! GLOBAL minimum (in sampled flows) is the JOINT-OPTIMAL orientation u_j
//! (wave 43, ADR-412; follow-up to ADR-411).
//!
//! ADR-411 showed the recorded 33-term joint u_j cubic (examples/
//! z3_joint_cubic_fixture.txt) has u_j only as a LOCAL minimum: 168/200
//! random gradients flows reach deeper minima at V = -1.005591 and
//! V = -0.988971. ADR-411 posed the search over the 26-dim cubic critical
//! family at u_j for coefficients whose global minimum is u_j. This example
//! tests the found candidate b (fixture examples/z3_joint_global_coeffs.txt),
//! obtained by an iterative lift: sample random kernel directions with the
//! 7-dim Hessian at u_j positive definite and positive margins
//! b.(M(d) - M(u_j)) > 0 against the deep-minimum representatives; round 0
//! (2 reps) produced new deeper minima (-1.441, -1.017); adding them and
//! resampling (round 1) gave this b.
//!
//! Sections:
//!   (1) fixture verification: Vtotal(u_j), FD gradient, 9x9 Hessian;
//!   (2) gradient-flow test (N=200 xorshift starts, ITERS=3000, lr=0.05,
//!       FD tangential gradient h=1e-6, stop if |g_t|<1e-12) with three
//!       seeds (0x5EED_2026_1244, 0x1111, 0x2222): counts of ends within
//!       1e-4 / 1e-3 of V(u_j), deeper-minimum count, min/max, endpoint
//!       clusters (greedy 5e-4), convergence gap stats.
//!
//! Usage: z3_joint_global (stdout is results/z3_joint_global.csv)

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

fn main() {
    let (u0, _b_recorded) = load_joint_fixture();
    let b = load_global_coeffs();
    let nu0 = norm9(&u0);
    let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
    let v0 = vtotal(&u0, &b);
    let g0 = grad_fd(&|u: &[f64; 9]| vtotal(u, &b), &u0, FD_H);
    let gn0 = norm9(&g0);
    let h = hess_fd(&|u: &[f64; 9]| vtotal(u, &b), &u0, 1e-4);
    let hev = sym_eig(h);
    let neg = hev.iter().filter(|&&x| x < -1e-6).count();
    let zeros = hev.iter().filter(|&&x| x.abs() <= 1e-6).count();
    let pos = hev.iter().filter(|&&x| x > 1e-4).count();
    let min_pos = hev.iter().copied().filter(|&x| x > 1e-4).fold(f64::INFINITY, |m, x| m.min(x));
    println!("# Gradient-flow test of a cubic Z3-invariant trace-ring potential whose global minimum (in sampled flows) is the joint-optimal orientation u_j (ADR-412).");
    println!("# Fixtures: examples/z3_joint_cubic_fixture.txt (u_j) and examples/z3_joint_global_coeffs.txt (candidate coefficients b, ||b|| = 1, found by the ADR-411 iterative lift over the 26-dim cubic critical family at u_j).");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; flows: N=200 xorshift starts, ITERS=3000 steps, lr=0.05, FD tangential gradient (h=1e-6), stop if |g_t|<1e-12; seeds 0x5EED_2026_1244, 0x1111, 0x2222; endpoint V clustered greedily at 5e-4.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");
    println!(
        "target,fixture,norm_u={:.12},norm_b={:.12},v0={:.9},grad_norm={:.3e},iters={},starts={},lr={}",
        nu0, nb, v0, gn0, ITERS, N_STARTS, LR
    );
    println!(
        "target,hessian,neg={},zeros={},pos={},min_pos={:.6},max={:.6}",
        neg, zeros, pos, min_pos, hev[8]
    );
    run_seed("s1", &u0, &b, v0, SEED);
    run_seed("s2", &u0, &b, v0, 0x1111);
    run_seed("s3", &u0, &b, v0, 0x2222);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn global_fixture_reproduces_the_uj_minimum() {
        let (u0, _b_recorded) = load_joint_fixture();
        let b = load_global_coeffs();
        assert!((norm9(&u0) - 1.0).abs() < 1e-10, "u norm");
        let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((nb - 1.0).abs() < 1e-10, "norm b {nb}");
        let f = |u: &[f64; 9]| vtotal(u, &b);
        let v0 = f(&u0);
        assert!((v0 + 0.401352713).abs() < 1e-6, "V(u0) {v0}");
        let g = grad_fd(&f, &u0, 1e-6);
        assert!(norm9(&g) < 1e-8, "FD grad {}", norm9(&g));
        let h = hess_fd(&f, &u0, 1e-4);
        let ev = sym_eig(h);
        let neg = ev.iter().filter(|&&x| x < -1e-6).count();
        let pos = ev.iter().filter(|&&x| x > 1e-4).count();
        let zeros = ev.iter().filter(|&&x| x.abs() <= 1e-6).count();
        assert_eq!(neg, 0, "neg {neg}");
        assert_eq!(zeros, 2, "zeros {zeros}");
        assert_eq!(pos, 7, "pos {pos}");
        assert!((ev[2] - 0.003036).abs() < 2e-4, "min positive {}", ev[2]);
        assert!((ev[8] - 4.021139).abs() < 2e-3, "max eigenvalue {}", ev[8]);
    }
}
