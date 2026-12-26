//! Cubic (degree <= 3) Z3-invariant trace-ring potential with the PMNS spurion
//! as a strict local minimum; degree 2 is impossible (wave 39, ADR-408).
//!
//! ADR-406/407 found degree-4 Z3-invariant trace-ring potentials (78 terms,
//! then a sparse 12-term one) with the exact PMNS spurion Ts as a strict
//! local minimum. This example shows the Z3-breaking part can be truncated at
//! degree 3 in the trace-ring generators (33 monomials: L, LL, x, LLL, Lx, u, v)
//! and that degree 2 is impossible:
//!
//!   (1) degree <= 2 (12 monomials L, LL, x): the gradient matrix at Ts has
//!       rank 6; every kernel direction has smallest transverse Hessian
//!       eigenvalue <= 0 (best of 20000 random samples ~ 0): no strict
//!       minimum is possible.
//!   (2) degree <= 3 (33 monomials): the gradient matrix has rank 7 and
//!       kernel dim 26. The recorded fixture examples/z3_cubic_coeffs.txt is
//!       the total-Hessian-optimal cubic potential: full 9x9 Hessian of
//!       Vtotal = Vpoly - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 at Ts has two
//!       torus zeros and seven positive eigenvalues, smallest 0.041852
//!       (larger than the sparse 12-term degree-4 solution's 0.001493).
//!   (3) random kernel samples of the cubic class reach a positive total
//!       smallest eigenvalue (20000 xorshift samples), so the strict minimum
//!       is not a knife-edge of the recorded coefficients.
//!
//! The monomial order and the fixture unit vector are those of the jax/scipy
//! prototype of wave 39 (ADR-408).
//!
//! Usage: z3_cubic_potential (stdout is results/z3_cubic_potential.csv)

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
const N2: usize = 12;
const N3_SAMPLES: usize = 20000;
const N2_SAMPLES: usize = 20000;
const SEED: u64 = 0x5EED_2026_1239;
const GROWTH_R: f64 = 20.0;
const FD_GRAD_H: f64 = 1e-6;
const FD_HESS_H: f64 = 1e-4;

fn load_cubic_fixture() -> [f64; N3] {
    let raw = include_str!("z3_cubic_coeffs.txt");
    let mut b = [0.0_f64; N3];
    let mut seen = [false; N3];
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let p: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(p.len(), 3, "fixture line width");
        let idx: usize = p[0].parse().expect("fixture index");
        let val: f64 = p[2].parse().expect("fixture value");
        assert!(idx < N3 && !seen[idx], "fixture index {idx}");
        b[idx] = val;
        seen[idx] = true;
    }
    for i in 0..N3 {
        assert!(seen[i], "missing fixture coefficient {i}");
    }
    b
}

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

/// Random support of size k without replacement (partial Fisher-Yates).

/// Best transverse (6) and total 7-dim (radial + 6 transverse, with the
/// radial term Hessian 2 u u^T added in the radial coordinate) smallest
/// eigenvalues over random ridge projections of the monomial gradient matrix
/// G (9 x d) onto its kernel.
fn random_kernel_search(
    gmat: &[[f64; 78]; 9],
    hk6: &[[[f64; 6]; 6]; 78],
    hk7: &[[[f64; 7]; 7]; 78],
    d: usize,
    samples: usize,
    rng: &mut Rng,
    use7: bool,
) -> (f64, f64) {
    let mut a = [[0.0_f64; 9]; 9];
    for r in 0..9 {
        for c in 0..9 {
            let mut s = 0.0_f64;
            for j in 0..d {
                s += gmat[r][j] * gmat[c][j];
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
    let mut best6 = f64::NEG_INFINITY;
    let mut best7 = f64::NEG_INFINITY;
    for _s in 0..samples {
        let mut c = vec![0.0_f64; d];
        for x in c.iter_mut() {
            *x = 2.0 * rng.next() - 1.0;
        }
        let mut rhs = [0.0_f64; 9];
        for r in 0..9 {
            let mut s = 0.0_f64;
            for j in 0..d {
                s += gmat[r][j] * c[j];
            }
            rhs[r] = s;
        }
        let y = match solve9(areg, rhs) {
            Some(y) => y,
            None => continue,
        };
        let mut b = vec![0.0_f64; d];
        for j in 0..d {
            let mut s = c[j];
            for r in 0..9 {
                s -= gmat[r][j] * y[r];
            }
            b[j] = s;
        }
        let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nb < 1e-12 {
            continue;
        }
        for x in b.iter_mut() {
            *x /= nb;
        }
        if use7 {
            let mut h7 = [[0.0_f64; 7]; 7];
            for j in 0..d {
                let bj = b[j];
                if bj == 0.0 {
                    continue;
                }
                for r in 0..7 {
                    for c2 in 0..7 {
                        h7[r][c2] += bj * hk7[j][r][c2];
                    }
                }
            }
            // radial term Hessian: 2 u u^T, and TB7 column 0 is u0
            h7[0][0] += 2.0;
            let ev7 = sym_eig((0..7).map(|r| h7[r].to_vec()).collect());
            if ev7[0] > best7 {
                best7 = ev7[0];
            }
        }
        let mut h6 = [[0.0_f64; 6]; 6];
        for j in 0..d {
            let bj = b[j];
            if bj == 0.0 {
                continue;
            }
            for r in 0..6 {
                for c2 in 0..6 {
                    h6[r][c2] += bj * hk6[j][r][c2];
                }
            }
        }
        let ev6 = sym_eig((0..6).map(|r| h6[r].to_vec()).collect());
        if ev6[0] > best6 {
            best6 = ev6[0];
        }
    }
    (best6, best7)
}

fn main() {
    let b_fix = load_cubic_fixture();
    let norm_b: f64 = b_fix.iter().map(|x| x * x).sum::<f64>().sqrt();
    let u0 = build_target();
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
    println!("# Cubic (degree <= 3) Z3-invariant trace-ring potential with the PMNS spurion as a strict local minimum; degree 2 is impossible (ADR-408).");
    println!("# 33 monomials of degree <= 3 in the trace-ring generators (L, LL, x, LLL, Lx, u, v); degree <= 2 = first 12 (L, LL, x).");
    println!("# Gradient matrix G (9 x 33) and monomial Hessians by central differences at Ts (h=1e-6 / 1e-4); TB6 = orthonormal complement of radial and the two torus tangents; TB7 = [u0, TB6].");
    println!("# Random kernel samples: xorshift vectors in R^d ridge-projected onto ker(G_d) (lam = 1e-12 tr), normalised, smallest Hessian eigenvalue recorded; total 7-dim adds the radial term Hessian 2 u u^T (TB7[0]=u0).");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");

    // gradient matrix 9 x 33 and projected Hessians
    let mut gmat = [[0.0_f64; 78]; 9];
    let mut hk6 = [[[0.0_f64; 6]; 6]; 78];
    let mut hk7 = [[[0.0_f64; 7]; 7]; 78];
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
        for r in 0..6 {
            for c in 0..6 {
                let mut s = 0.0_f64;
                for i in 0..9 {
                    for k in 0..9 {
                        s += tb6[i][r] * h9[i][k] * tb6[k][c];
                    }
                }
                hk6[j][r][c] = s;
            }
        }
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
    let sv_of = |d: usize| -> (usize, Vec<f64>) {
        let mut gram = vec![vec![0.0_f64; 9]; 9];
        for r in 0..9 {
            for c in 0..9 {
                let mut s = 0.0_f64;
                for j in 0..d {
                    s += gmat[r][j] * gmat[c][j];
                }
                gram[r][c] = s;
            }
        }
        let gev = sym_eig(gram);
        let sv: Vec<f64> = gev.iter().map(|x| if *x > 0.0 { x.sqrt() } else { 0.0 }).collect();
        let mx = sv.iter().cloned().fold(0.0_f64, f64::max);
        let rank = sv.iter().filter(|&&x| x > 1e-6 * mx.max(1.0)).count();
        (rank, sv)
    };
    let (rank3, sv3) = sv_of(N3);
    let (rank2, sv2) = sv_of(N2);
    println!("grad3,rank,rank={},dim=33,sv1={:.6},sv2={:.6},sv3={:.6}", rank3, sv3[8], sv3[7], sv3[6]);
    println!("grad3,small,sv4={:.6},sv5={:.6},sv6={:.6},sv7={:.6},sv8={:.7},sv9={:.7}", sv3[5], sv3[4], sv3[3], sv3[2], sv3[1], sv3[0]);
    println!("grad2,rank,rank={},dim=12,sv1={:.6},sv2={:.6},sv3={:.6}", rank2, sv2[8], sv2[7], sv2[6]);
    println!("grad2,small,sv4={:.6},sv5={:.6},sv6={:.6},sv7={:.7},sv8={:.7},sv9={:.7}", sv2[5], sv2[4], sv2[3], sv2[2], sv2[1], sv2[0]);

    // fixture cubic potential verification (Vtotal including the radial term)
    let f_vt = |u: &[f64; 9]| -> f64 {
        let g = generators(u);
        let m = monomials3(&g);
        let mut vp = 0.0_f64;
        for j in 0..N3 {
            vp += b_fix[j] * m[j];
        }
        let s = dot9(u, u);
        vp - 0.5 * s + 0.25 * s * s
    };
    let gfull = grad_fd(&f_vt, &u0, FD_GRAD_H);
    let gn = norm9(&gfull);
    let hfull = hess_fd(&f_vt, &u0, FD_HESS_H);
    let hev = sym_eig(hfull.clone());
    let neg = hev.iter().filter(|&&x| x < -1e-6).count();
    let zeros = hev.iter().filter(|&&x| x.abs() <= 1e-6).count();
    let pos = hev.iter().filter(|&&x| x > 1e-4).count();
    let min_pos = hev.iter().copied().filter(|&x| x > 1e-4).fold(f64::INFINITY, |m, x| m.min(x));
    let mut h6f = [[0.0_f64; 6]; 6];
    let mut h7f = [[0.0_f64; 7]; 7];
    for r in 0..6 {
        for c in 0..6 {
            let mut s = 0.0_f64;
            for i in 0..9 {
                for k in 0..9 {
                    s += tb6[i][r] * hfull[i][k] * tb6[k][c];
                }
            }
            h6f[r][c] = s;
        }
    }
    for r in 0..7 {
        for c in 0..7 {
            let mut s = 0.0_f64;
            for i in 0..9 {
                for k in 0..9 {
                    s += tb7[i][r] * hfull[i][k] * tb7[k][c];
                }
            }
            h7f[r][c] = s;
        }
    }
    let ev6f = sym_eig((0..6).map(|r| h6f[r].to_vec()).collect());
    let ev7f = sym_eig((0..7).map(|r| h7f[r].to_vec()).collect());
    let radial = h7f[0][0];
    let mut vp0 = 0.0_f64;
    {
        let g = generators(&u0);
        let m = monomials3(&g);
        for j in 0..N3 {
            vp0 += b_fix[j] * m[j];
        }
    }
    println!(
        "fixture,summary,norm_b={:.12},grad_norm={:.3e},neg={},zeros={},pos={},min_pos={:.6},max={:.6},radial={:.6}",
        norm_b, gn, neg, zeros, pos, min_pos, hev[8], radial
    );
    println!(
        "fixture,full_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        hev[0], hev[1], hev[2], hev[3], hev[4], hev[5], hev[6], hev[7], hev[8]
    );
    println!(
        "fixture,transverse_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        ev6f[0], ev6f[1], ev6f[2], ev6f[3], ev6f[4], ev6f[5]
    );
    println!(
        "fixture,seven_dim_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        ev7f[0], ev7f[1], ev7f[2], ev7f[3], ev7f[4], ev7f[5], ev7f[6]
    );
    println!("fixture,values,vpoly={:.9},vtotal={:.9}", vp0, f_vt(&u0));

    // growth at R=20 for the fixture cubic potential
    let mut rng_g = Rng::new(SEED.wrapping_add(777));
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

    // random kernel searches
    let mut rng2 = Rng::new(SEED);
    let (b2_6, _) = random_kernel_search(&gmat, &hk6, &hk7, N2, N2_SAMPLES, &mut rng2, false);
    let mut rng3 = Rng::new(SEED.wrapping_add(1));
    let (b3_6, b3_7) = random_kernel_search(&gmat, &hk6, &hk7, N3, N3_SAMPLES, &mut rng3, true);
    println!(
        "search,degree2,samples={},best_lmin6={:.9},rank={},kernel_dim={}",
        N2_SAMPLES, b2_6, rank2, N2 - rank2
    );
    println!(
        "search,degree3,samples={},best_lmin6={:.9},best_lmin7_total={:.9},rank={},kernel_dim={}",
        N3_SAMPLES, b3_6, b3_7, rank3, N3 - rank3
    );
    println!(
        "summary,verdict,degree2_no_pd={},degree3_strict_min={}",
        if b2_6 <= 1e-6 { 1 } else { 0 },
        if b3_6 > 1e-3 && b3_7 > 1e-3 && zeros == 2 && pos == 7 { 1 } else { 0 }
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn monomials3_is_the_degree_le_3_prefix() {
        let g = [0.11, -0.23, 0.37, 0.41, 0.53, 0.67, 0.71, -0.83];
        let full = monomials(&g);
        let m3 = monomials3(&g);
        assert_eq!(m3.len(), 33);
        for i in 0..33 {
            assert!((m3[i] - full[i]).abs() < 1e-15, "monomial {i}");
        }
        assert!((m3[0] - g[0]).abs() < 1e-15);
        assert!((m3[3] - g[0] * g[0]).abs() < 1e-15);
        assert!((m3[9] - g[3]).abs() < 1e-15);
        assert!((m3[12] - g[0] * g[0] * g[0]).abs() < 1e-15);
        assert!((m3[22] - g[0] * g[3]).abs() < 1e-15);
        assert!((m3[31] - g[6]).abs() < 1e-15);
        assert!((m3[32] - g[7]).abs() < 1e-15);
    }

    #[test]
    fn cubic_fixture_is_a_strict_local_minimum_at_ts() {
        let b = load_cubic_fixture();
        let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((nb - 1.0).abs() < 1e-10, "norm b {nb}");
        let u0 = build_target();
        let f_vt = |u: &[f64; 9]| -> f64 {
            let g = generators(u);
            let m = monomials3(&g);
            let mut vp = 0.0_f64;
            for j in 0..N3 {
                vp += b[j] * m[j];
            }
            let s = dot9(u, u);
            vp - 0.5 * s + 0.25 * s * s
        };
        let g = grad_fd(&f_vt, &u0, 1e-6);
        assert!(norm9(&g) < 1e-8, "grad {}", norm9(&g));
        let h = hess_fd(&f_vt, &u0, 1e-4);
        let ev = sym_eig(h);
        let neg = ev.iter().filter(|&&x| x < -1e-6).count();
        let pos = ev.iter().filter(|&&x| x > 1e-4).count();
        let zeros = ev.iter().filter(|&&x| x.abs() <= 1e-6).count();
        assert_eq!(neg, 0, "negative count: {:?}", ev);
        assert_eq!(zeros, 2, "zero count: {:?}", ev);
        assert_eq!(pos, 7, "positive count: {:?}", ev);
        assert!(ev[2] > 0.03 && ev[2] < 0.06, "min positive {}", ev[2]);
        assert!(ev[8] > 2.2 && ev[8] < 2.4, "max eigenvalue {}", ev[8]);
    }
}
