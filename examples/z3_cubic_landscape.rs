//! Basin and landscape test of the recorded cubic Z3-invariant trace-ring
//! potential whose strict local minimum is the PMNS spurion Ts (wave 41,
//! ADR-410; follow-up to ADR-408).
//!
//! ADR-408 showed that the recorded 33-term cubic potential
//!   Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2
//! (fixture examples/z3_cubic_coeffs.txt) has Ts as a strict local minimum
//! (full 9x9 Hessian 2 torus zeros + 7 positive, min 0.041852). ADR-406's
//! 78-term quartic potential had a deeper minimum at V = -0.50119, so a local
//! minimum at Ts did not mean Ts was the global minimum. This example tests
//! the Ts cubic landscape by gradient flow on the unit sphere:
//!
//!   N_STARTS = 200 xorshift random starts (seed 0x5EED_2026_1242, each
//!   coordinate uniform in [-1,1], normalised); each runs ITERS = 3000
//!   normalised tangential-gradient steps with lr = 0.05:
//!     g = grad_fd(Vtotal, h=1e-6);  g_t = g - (g.u) u;
//!     u <- normalize(u - lr * g_t / max(|g_t|, 1));
//!   stopping if |g_t| < 1e-12. At the endpoint we record Vtotal(u), the
//!   generator distance |gens(u) - gens(u0)| (8 trace-ring invariants) and
//!   the final tangential gradient norm |g_t| (a non-convergence indicator at
//!   the step cap).
//!
//! Output: counts of started flows that end within 1e-4 / 1e-3 of
//! Vtotal(u0), below Vtotal(u0) - 1e-4 (a deeper minimum), near the Ts torus
//! orbit (generator distance), and the outlier list.
//!
//! Usage: z3_cubic_landscape (stdout is results/z3_cubic_landscape.csv)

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


const N3: usize = 33;
const N_STARTS: usize = 200;
const ITERS: usize = 3000;
const LR: f64 = 0.05;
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


fn load_coeffs() -> [f64; N3] {
    let raw = include_str!("z3_cubic_coeffs.txt");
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

fn main() {
    let b = load_coeffs();
    let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
    let u0 = build_target();
    let v0 = vtotal(&u0, &b);
    let g0 = grad_fd(&|u: &[f64; 9]| vtotal(u, &b), &u0, FD_H);
    let gn0 = norm9(&g0);
    let gens0 = generators(&u0);
    println!("# Basin and landscape test of the recorded Ts cubic Z3-invariant trace-ring potential (ADR-410).");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 with the ADR-408 fixture examples/z3_cubic_coeffs.txt (33 monomials, ||b|| = 1).");
    println!("# Gradient flow on the unit sphere: N=200 xorshift starts (seed 0x5EED_2026_1242, uniform [-1,1]^9 normalised), ITERS=3000 steps, lr=0.05, FD tangential gradient (h=1e-6), stop if |g_t|<1e-12.");
    println!("# Endpoint diagnostics: Vtotal, generator distance |gens(u)-gens(u0)| (8 trace-ring invariants), final tangential gradient norm |g_t| at the step cap.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");
    println!(
        "target,summary,norm_b={:.12},v0={:.9},grad_norm={:.3e},iters={},starts={},lr={}",
        nb, v0, gn0, ITERS, N_STARTS, LR
    );
    let mut rng = Rng::new(SEED);
    let mut n_close_1e4 = 0usize;
    let mut n_close_1e3 = 0usize;
    let mut n_deeper = 0usize;
    let mut n_dist_1e3 = 0usize;
    let mut n_dist_1e2 = 0usize;
    let mut n_gap_1e6 = 0usize;
    let mut n_gap_1e4 = 0usize;
    let mut n_gap_1e3 = 0usize;
    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    let mut outliers: Vec<(usize, f64, f64, f64)> = Vec::new();
    let f= |u: &[f64; 9]| vtotal(u, &b);
    for s in 0..N_STARTS {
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
        let v = vtotal(&u, &b);
        let ge = generators(&u);
        let mut d2 = 0.0_f64;
        for i in 0..8 {
            let dd = ge[i] - gens0[i];
            d2 += dd * dd;
        }
        let dist = d2.sqrt();
        if (v - v0).abs() < 1e-4 {
            n_close_1e4 += 1;
        }
        if (v - v0).abs() < 1e-3 {
            n_close_1e3 += 1;
        }
        if v < v0 - 1e-4 {
            n_deeper += 1;
        }
        if dist < 1e-3 {
            n_dist_1e3 += 1;
        }
        if dist < 1e-2 {
            n_dist_1e2 += 1;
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
        if (v - v0).abs() >= 1e-4 {
            outliers.push((s, v, gap, dist));
        }
    }
    println!(
        "flows,close_to_v0,n_lt_1e4={},n_lt_1e3={},n_deeper={},min_v={:.9},max_v={:.9},v0={:.9}",
        n_close_1e4, n_close_1e3, n_deeper, min_v, max_v, v0
    );
    println!(
        "flows,orbit,n_dist_lt_1e3={},n_dist_lt_1e2={},outliers={}",
        n_dist_1e3, n_dist_1e2, outliers.len()
    );
    println!(
        "flows,convergence,n_gap_lt_1e6={},n_gap_ge_1e4={},n_gap_ge_1e3={}",
        n_gap_1e6, n_gap_1e4, n_gap_1e3
    );
    for (s, v, gap, dist) in &outliers {
        println!(
            "outlier,start={},v={:.9},gap={:.3e},dist={:.6}",
            s, v, gap, dist
        );
    }
    let verdict_ok = n_close_1e4 >= 180 && n_deeper == 0 && outliers.len() <= 12;
    println!(
        "summary,verdict,dominant_ts_basin={},deeper_found={},outliers={}",
        if verdict_ok { 1 } else { 0 },
        n_deeper,
        outliers.len()
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixture_reproduces_the_ts_minimum() {
        let b = load_coeffs();
        let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((nb - 1.0).abs() < 1e-10, "norm b {nb}");
        let u0 = build_target();
        let f = |u: &[f64; 9]| vtotal(u, &b);
        let v0 = f(&u0);
        assert!((v0 + 0.339469750).abs() < 1e-6, "V(u0) {v0}");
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
    }
}
