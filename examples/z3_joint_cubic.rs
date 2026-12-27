//! The joint CKM + mass-preserving-lepton optimal spurion orientation is a
//! strict local minimum of a cubic (degree <= 3) Z3-invariant trace-ring
//! potential (wave 40, ADR-409).
//!
//! ADR-405 showed that a single free Hermitian spurion Phi (Tr Phi^2 = 1) fits
//! the mass-preserving lepton PMNS exactly at the target orientation Ts and
//! nearly fits CKM + mass-preserving leptons jointly: the global joint optimum
//! is at total 0.026730570 (CKM part 0.005552567, lepton part 0.021178004;
//! |J_PMNS| 27% low, the rest within 4.7%). ADR-406..408 found degree-4 and
//! degree-3 trace-ring potentials with Ts as a strict local minimum.
//!
//! This example shows the cubic trace-ring potential can instead have the
//! JOINT-OPTIMAL orientation u_j as a strict local minimum:
//!   Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2
//! with 33 cubic monomials M_i (generators L1, L2, L3, x1, x2, x3, u, v) and
//! the recorded fixture examples/z3_joint_cubic_fixture.txt (u_j, fit
//! yukawas, b; ||b|| = 1).
//!
//! Sections:
//!   (1) joint fit residuals at the fixture (u_j, q): total, CKM part,
//!       lepton part and the 14 residuals (reproducing the ADR-405 optimum);
//!   (2) gradient matrix G3 (9 x 33) at u_j: singular values, rank, kernel;
//!       torus tangent norms (U(1)^2 rephasing symmetry) and TB7;
//!   (3) the fixture b: FD gradient at u_j, full 9x9 Hessian of Vtotal,
//!       Vpoly/Vtotal values, radial curvature u0^T H u0;
//!   (4) random ridge-projected kernel samples (20000 xorshift) of the cubic
//!       class at u_j: best smallest total 7-dim eigenvalue lmin7;
//!   (5) quartic growth at radius 20 along 16 xorshift directions.
//!
//! Usage: z3_joint_cubic (stdout is results/z3_joint_cubic.csv)

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const M_E_EV: [f64; 3] = [0.000511e9, 0.105658e9, 1.77686e9];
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
fn zero() -> Mat {
    [[(0.0, 0.0); 3]; 3]
}
fn identity() -> Mat {
    let mut m = zero();
    for i in 0..3 {
        m[i][i] = (1.0, 0.0);
    }
    m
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
fn transpose(a: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = a[j][i];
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
fn norm2(a: &Mat) -> f64 {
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

fn unpack(p: &[f64; 9]) -> Mat {
    let mut m = zero();
    m[0][0] = (p[0], 0.0);
    m[1][1] = (p[1], 0.0);
    m[2][2] = (p[2], 0.0);
    m[0][1] = (p[3], p[4]);
    m[1][0] = (p[3], -p[4]);
    m[0][2] = (p[5], p[6]);
    m[2][0] = (p[5], -p[6]);
    m[1][2] = (p[7], p[8]);
    m[2][1] = (p[7], -p[8]);
    m
}

fn pack(m: &Mat) -> [f64; 9] {
    [
        m[0][0].0, m[1][1].0, m[2][2].0, m[0][1].0, m[0][1].1, m[0][2].0, m[0][2].1,
        m[1][2].0, m[1][2].1,
    ]
}

fn hermitian_eig(m: &Mat) -> ([f64; 3], Mat) {
    let mut a = *m;
    let mut v = identity();
    for _sweep in 0..60 {
        let mut max_off = 0.0_f64;
        for &(p, q) in &[(0usize, 1usize), (0, 2), (1, 2)] {
            let z = a[p][q];
            let r = (z.0 * z.0 + z.1 * z.1).sqrt();
            if r < 1e-15 {
                continue;
            }
            max_off = max_off.max(r);
            let theta = z.1.atan2(z.0);
            let tau = (a[q][q].0 - a[p][p].0) / (2.0 * r);
            let t = if tau >= 0.0 {
                1.0 / (tau + (1.0 + tau * tau).sqrt())
            } else {
                -1.0 / (-tau + (1.0 + tau * tau).sqrt())
            };
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = t * c;
            let half = 0.5 * theta;
            let ehp = (half.cos(), half.sin());
            let ehm = (half.cos(), -half.sin());
            let mut w = identity();
            w[p][p] = scale_c(ehp, c);
            w[p][q] = scale_c(ehp, s);
            w[q][p] = scale_c(ehm, -s);
            w[q][q] = scale_c(ehm, c);
            a = mat_mul(&mat_mul(&dag(&w), &a), &w);
            v = mat_mul(&v, &w);
        }
        if max_off < 1e-14 {
            break;
        }
    }
    let mut ev = [a[0][0].0, a[1][1].0, a[2][2].0];
    let mut cols: [usize; 3] = [0, 1, 2];
    // Sort eigenvalues ascending, permuting eigenvector columns in step.
    for i in 0..3 {
        for j in (i + 1)..3 {
            if ev[cols[j]] < ev[cols[i]] {
                cols.swap(i, j);
            }
        }
    }
    let sorted = [ev[cols[0]], ev[cols[1]], ev[cols[2]]];
    ev = sorted;
    let mut vs = zero();
    for i in 0..3 {
        for r in 0..3 {
            vs[r][i] = v[r][cols[i]];
        }
    }
    (ev, vs)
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

fn circulant(masses: &[f64; 3]) -> Mat {
    let f = dft();
    let mut d = zero();
    for i in 0..3 {
        d[i][i] = (masses[i], 0.0);
    }
    mat_mul(&mat_mul(&f, &d), &dag(&f))
}


// ---------------------------------------------------------------------------
// Lepton / CKM observables (same definitions as ADR-399/401)
// ---------------------------------------------------------------------------

fn pmns_targets() -> [f64; 4] {
    let s12 = 0.307_f64.sqrt();
    let c12 = (1.0_f64 - 0.307).sqrt();
    let s23 = 0.546_f64.sqrt();
    let c23 = (1.0_f64 - 0.546).sqrt();
    let s13 = 0.0220_f64.sqrt();
    let c13 = (1.0_f64 - 0.0220).sqrt();
    let dcp = 232.0_f64.to_radians();
    let j = (s12 * c12 * s23 * c23 * s13 * c13 * c13 * dcp.sin()).abs();
    [s12 * c13, s23 * c13, s13, j]
}

/// Standard PDG-style PMNS matrix with the target parameters.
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
    let m = |c: f64, s: f64, ph: C| -> C {
        let sc = (s * c, 0.0);
        mul(sc, ph)
    };
    let mul4 = |a: f64, ph: C| -> C { (a * ph.0, a * ph.1) };
    let mut u = zero();
    u[0][0] = (c12 * c13, 0.0);
    u[0][1] = (s12 * c13, 0.0);
    u[0][2] = mul4(s13, em);
    u[1][0] = sub(
        (-s12 * c23, 0.0),
        m(c12 * s23, s13, ep),
    );
    u[1][1] = sub(
        (c12 * c23, 0.0),
        m(s12 * s23, s13, ep),
    );
    u[1][2] = (s23 * c13, 0.0);
    u[2][0] = sub(
        (s12 * s23, 0.0),
        m(c12 * c23, s13, ep),
    );
    u[2][1] = sub(
        (-c12 * s23, 0.0),
        m(s12 * c23, s13, ep),
    );
    u[2][2] = (c23 * c13, 0.0);
    u
}

fn lepton_residuals(me: &Mat, mn: &Mat) -> [f64; 10] {
    let (we, ue) = hermitian_eig(me);
    let (wn, un) = hermitian_eig(mn);
    let vm = mat_mul(&dag(&ue), &un);
    let a = (vm[0][1].0 * vm[0][1].0 + vm[0][1].1 * vm[0][1].1).sqrt();
    let b = (vm[1][2].0 * vm[1][2].0 + vm[1][2].1 * vm[1][2].1).sqrt();
    let c2 = (vm[0][2].0 * vm[0][2].0 + vm[0][2].1 * vm[0][2].1).sqrt();
    let jp = mul(
        mul(vm[0][1], vm[1][2]),
        mul(conj(vm[0][2]), conj(vm[1][1])),
    )
    .1
    .abs();
    let t = pmns_targets();
    let mut r = [0.0_f64; 10];
    r[0] = a / t[0] - 1.0;
    r[1] = b / t[1] - 1.0;
    r[2] = c2 / t[2] - 1.0;
    r[3] = 0.5 * (jp / t[3] - 1.0);
    for i in 0..3 {
        r[4 + i] = we[i] / M_E_EV[i] - 1.0;
        r[7 + i] = wn[i] / M_NU_EV[i] - 1.0;
    }
    r
}

fn ckm_obs(mu: &Mat, md: &Mat) -> [f64; 4] {
    let (_wu, uu) = hermitian_eig(mu);
    let (_wd, ud) = hermitian_eig(md);
    let vm = mat_mul(&dag(&uu), &ud);
    let a = (vm[0][1].0 * vm[0][1].0 + vm[0][1].1 * vm[0][1].1).sqrt();
    let b = (vm[1][2].0 * vm[1][2].0 + vm[1][2].1 * vm[1][2].1).sqrt();
    let c2 = (vm[0][2].0 * vm[0][2].0 + vm[0][2].1 * vm[0][2].1).sqrt();
    let jp = mul(
        mul(vm[0][1], vm[1][2]),
        mul(conj(vm[0][2]), conj(vm[1][1])),
    )
    .1
    .abs();
    [a, b, c2, jp]
}

fn ckm_residuals(mu: &Mat, md: &Mat) -> [f64; 4] {
    let [a, b, c2, j] = ckm_obs(mu, md);
    [
        a / 0.2243 - 1.0,
        b / 0.0422 - 1.0,
        c2 / 0.00394 - 1.0,
        0.5 * (j / 3.08e-5 - 1.0),
    ]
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


// ---------------------------------------------------------------------------
// Sparse support search
// ---------------------------------------------------------------------------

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


const N3: usize = 33;
const N_SAMPLES: usize = 20000;
const SEED_SEARCH: u64 = 0x5EED_2026_1240;
const SEED_GROWTH: u64 = 0x5EED_2026_1237;
const GROWTH_R: f64 = 20.0;
const FD_GRAD_H: f64 = 1e-6;
const FD_HESS_H: f64 = 1e-4;

struct Fixture {
    u: [f64; 9],
    q: [f64; 4],
    b: [f64; N3],
}

fn load_fixture() -> Fixture {
    let raw = include_str!("z3_joint_cubic_fixture.txt");
    let mut u = [0.0_f64; 9];
    let mut q = [0.0_f64; 4];
    let mut b = [0.0_f64; N3];
    let mut seen_u = false;
    let mut seen_q = false;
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
            assert_eq!(parts.len(), 5, "q row width");
            for i in 0..4 {
                q[i] = parts[1 + i].parse().expect("q entry");
            }
            seen_q = true;
        } else {
            assert_eq!(parts.len(), 3, "b row width");
            let idx: usize = parts[0].parse().expect("b index");
            let val: f64 = parts[2].parse().expect("b value");
            assert!(idx < N3 && !seen_b[idx], "b index {idx}");
            b[idx] = val;
            seen_b[idx] = true;
        }
    }
    assert!(seen_u && seen_q, "fixture u/q missing");
    for i in 0..N3 {
        assert!(seen_b[i], "fixture b missing {i}");
    }
    Fixture { u, q, b }
}

/// The degree <= 3 monomials (first 33 of `monomials`).
fn monomials3(g: &[f64; 8]) -> [f64; N3] {
    let full = monomials(g);
    let mut out = [0.0_f64; N3];
    out.copy_from_slice(&full[0..N3]);
    out
}

fn main() {
    let fx = load_fixture();
    let nu = norm9(&fx.u);
    let nb = fx.b.iter().map(|x| x * x).sum::<f64>().sqrt();
    println!("# Joint CKM+lepton optimal free Hermitian spurion orientation as a strict local minimum of a cubic trace-ring potential (ADR-409).");
    println!("# Fixture: examples/z3_joint_cubic_fixture.txt (u_j on the unit sphere, fit yukawas q=(yu,yd,ye,ynu) in GeV/GeV/eV/eV, cubic coefficient vector b, 33 monomials of degree <= 3 in L1,L2,L3,x1,x2,x3,u,v).");
    println!("# M_s = F diag(m_s) F^dag + y_s Phi, Phi = from_u(u_j); CKM targets |V_us|=0.2243, |V_cb|=0.0422, |V_ub|=0.00394, |J|=3.08e-5; lepton targets |U_e2|=0.54795, |U_mu3|=0.73074, |U_e3|=0.14832, |J_PMNS|=0.02625; J weight 0.5; mass deviations weight 1.");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; TB7 = [u_j, TB6]; 7-dim Hessian of Vtotal in (radial u_j, 6 transverse) coordinates; radial term Hessian 2 u u^T.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");

    // (1) joint fit residuals at the fixture
    let phi = from_u(&fx.u);
    let cu = circulant(&[0.00123, 0.620, 168.26]);
    let cd = circulant(&[0.00267, 0.05316, 2.839]);
    let ce = circulant(&M_E_EV);
    let cn = circulant(&M_NU_EV);
    let mu = mat_add(&cu, &mat_scale(&phi, fx.q[0]));
    let md = mat_add(&cd, &mat_scale(&phi, fx.q[1]));
    let me = mat_add(&ce, &mat_scale(&phi, fx.q[2]));
    let mn = mat_add(&cn, &mat_scale(&phi, fx.q[3]));
    let ckm = ckm_residuals(&mu, &md);
    let lep = lepton_residuals(&me, &mn);
    let ckm_part: f64 = ckm.iter().map(|x| x * x).sum();
    let lep_part: f64 = lep.iter().map(|x| x * x).sum();
    let total = ckm_part + lep_part;
    println!(
        "joint,summary,norm_u={:.12},norm_b={:.12},total={:.9},ckm_part={:.9},lep_part={:.9}",
        nu, nb, total, ckm_part, lep_part
    );
    println!(
        "joint,yukawas,yu={:.12},yd={:.12},ye_ev={:.6},ynu_ev={:.12}",
        fx.q[0], fx.q[1], fx.q[2], fx.q[3]
    );
    println!(
        "joint,ckm_res,{:.6},{:.6},{:.6},{:.6}",
        ckm[0], ckm[1], ckm[2], ckm[3]
    );
    println!(
        "joint,lep_res,{:.6},{:.6},{:.6},{:.4},{:.6},{:.6}",
        lep[0], lep[1], lep[2], lep[3], lep[4], lep[5]
    );
    println!(
        "joint,lep_res2,{:.6},{:.6},{:.6},{:.6}",
        lep[6], lep[7], lep[8], lep[9]
    );

    // (2) gradient matrix G3 at u_j, torus tangents, TB7
    let u0 = fx.u;
    let ts = from_u(&u0);
    let f = dft();
    let tg0 = torus_tangent(&ts, [1.0, -1.0, 0.0], &f, &u0);
    let tg1 = torus_tangent(&ts, [1.0, 0.0, -1.0], &f, &u0);
    println!(
        "torus,tangents,norm_tg0={:.6},norm_tg1={:.6},dot01={:.6}",
        norm9(&tg0),
        norm9(&tg1),
        dot9(&tg0, &tg1)
    );
    let tb6 = build_tb(&u0, &tg0, &tg1);
    let mut tb7 = [[0.0_f64; 7]; 9];
    for i in 0..9 {
        tb7[i][0] = u0[i];
        for c in 0..6 {
            tb7[i][1 + c] = tb6[i][c];
        }
    }
    // TB6 orthonormality
    let mut t_dev = 0.0_f64;
    for c in 0..6 {
        for c2 in 0..6 {
            let mut s = 0.0_f64;
            for i in 0..9 {
                s += tb6[i][c] * tb6[i][c2];
            }
            t_dev = t_dev.max((s - if c == c2 { 1.0 } else { 0.0 }).abs());
        }
    }
    let mut gmat = [[0.0_f64; 78]; 9];
    let mut hk7 = [[[0.0_f64; 7]; 7]; N3];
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
    let mut gram = vec![vec![0.0_f64; 9]; 9];
    for r in 0..9 {
        for c in 0..9 {
            let mut s = 0.0_f64;
            for j in 0..N3 {
                s += gmat[r][j] * gmat[c][j];
            }
            gram[r][c] = s;
        }
    }
    let gev = sym_eig(gram);
    let sv: Vec<f64> = gev.iter().map(|x| if *x > 0.0 { x.sqrt() } else { 0.0 }).collect();
    let mx = sv.iter().cloned().fold(0.0_f64, f64::max);
    let rank = sv.iter().filter(|&&x| x > 1e-6 * mx.max(1.0)).count();
    println!(
        "grad,rank,rank={},dim=33,tb6_orth_dev={:.3e},sv1={:.6},sv2={:.6},sv3={:.6},sv4={:.6}",
        rank, t_dev, sv[8], sv[7], sv[6], sv[5]
    );
    println!(
        "grad,small_sv,sv5={:.6},sv6={:.6},sv7={:.6},sv8={:.7},sv9={:.7}",
        sv[4], sv[3], sv[2], sv[1], sv[0]
    );

    // (3) fixture b verification
    let f_vt = |u: &[f64; 9]| -> f64 {
        let g = generators(u);
        let m = monomials3(&g);
        let mut vp = 0.0_f64;
        for j in 0..N3 {
            vp += fx.b[j] * m[j];
        }
        let s = dot9(u, u);
        vp - 0.5 * s + 0.25 * s * s
    };
    let gfull = grad_fd(&f_vt, &u0, FD_GRAD_H);
    let gn = norm9(&gfull);
    let hfull = hess_fd(&f_vt, &u0, FD_HESS_H);
    let hev = sym_eig(hfull.clone());
    let negative = hev.iter().filter(|&&x| x < -1e-6).count();
    let zeros = hev.iter().filter(|&&x| x.abs() <= 1e-6).count();
    let positive = hev.iter().filter(|&&x| x > 1e-4).count();
    let min_pos = hev.iter().copied().filter(|&x| x > 1e-4).fold(f64::INFINITY, |m, x| m.min(x));
    let mut radial = 0.0_f64;
    for i in 0..9 {
        for k in 0..9 {
            radial += u0[i] * hfull[i][k] * u0[k];
        }
    }
    let mut vp0 = 0.0_f64;
    {
        let g = generators(&u0);
        let m = monomials3(&g);
        for j in 0..N3 {
            vp0 += fx.b[j] * m[j];
        }
    }
    println!(
        "fixture,summary,grad_norm={:.3e},neg={},zeros={},pos={},min_pos={:.6},max={:.6},radial={:.6},vpoly={:.9},vtotal={:.9}",
        gn, negative, zeros, positive, min_pos, hev[8], radial, vp0, f_vt(&u0)
    );
    println!(
        "fixture,full_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        hev[0], hev[1], hev[2], hev[3], hev[4], hev[5], hev[6], hev[7], hev[8]
    );
    // 7-dim TB7 Hessian of Vtotal
    let mut h7 = [[0.0_f64; 7]; 7];
    for r in 0..7 {
        for c in 0..7 {
            let mut s = 0.0_f64;
            for i in 0..9 {
                for k in 0..9 {
                    s += tb7[i][r] * hfull[i][k] * tb7[k][c];
                }
            }
            h7[r][c] = s;
        }
    }
    let ev7 = sym_eig((0..7).map(|r| h7[r].to_vec()).collect());
    println!(
        "fixture,seven_dim_eigs,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        ev7[0], ev7[1], ev7[2], ev7[3], ev7[4], ev7[5], ev7[6]
    );

    // (4) random ridge-projected kernel samples of the cubic class at u_j
    let mut a = [[0.0_f64; 9]; 9];
    for r in 0..9 {
        for c in 0..9 {
            let mut s = 0.0_f64;
            for j in 0..N3 {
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
    let mut rng = Rng::new(SEED_SEARCH);
    let mut best7 = f64::NEG_INFINITY;
    for _s in 0..N_SAMPLES {
        let mut c = [0.0_f64; N3];
        for x in c.iter_mut() {
            *x = 2.0 * rng.next() - 1.0;
        }
        let mut rhs = [0.0_f64; 9];
        for r in 0..9 {
            let mut s = 0.0_f64;
            for j in 0..N3 {
                s += gmat[r][j] * c[j];
            }
            rhs[r] = s;
        }
        let y = match solve9(areg, rhs) {
            Some(y) => y,
            None => continue,
        };
        let mut b = [0.0_f64; N3];
        for j in 0..N3 {
            let mut s = c[j];
            for r in 0..9 {
                s -= gmat[r][j] * y[r];
            }
            b[j] = s;
        }
        let nbn = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nbn < 1e-12 {
            continue;
        }
        for x in b.iter_mut() {
            *x /= nbn;
        }
        let mut h = [[0.0_f64; 7]; 7];
        for j in 0..N3 {
            let bj = b[j];
            if bj == 0.0 {
                continue;
            }
            for r in 0..7 {
                for c2 in 0..7 {
                    h[r][c2] += bj * hk7[j][r][c2];
                }
            }
        }
        h[0][0] += 2.0;
        let ev = sym_eig((0..7).map(|r| h[r].to_vec()).collect());
        if ev[0] > best7 {
            best7 = ev[0];
        }
    }
    println!(
        "search,kernel,samples={},best_lmin7={:.9},seed=0x{:X}",
        N_SAMPLES, best7, SEED_SEARCH
    );

    // (5) growth at R=20 along 16 xorshift directions
    let mut rng_g = Rng::new(SEED_GROWTH);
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
    println!(
        "summary,verdict,joint_ok={},rank_ok={},strict_min={},growth_ok={}",
        if (total - 0.026730570).abs() < 1e-6 { 1 } else { 0 },
        if rank == 7 { 1 } else { 0 },
        if negative == 0 && zeros == 2 && positive == 7 && min_pos > 0.02 { 1 } else { 0 },
        if vmin > 1e3 { 1 } else { 0 }
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixture_joint_fit_is_the_global_optimum() {
        let fx = load_fixture();
        assert!((norm9(&fx.u) - 1.0).abs() < 1e-10, "u norm");
        let nb = fx.b.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((nb - 1.0).abs() < 1e-10, "b norm");
        let phi = from_u(&fx.u);
        let cu = circulant(&[0.00123, 0.620, 168.26]);
        let cd = circulant(&[0.00267, 0.05316, 2.839]);
        let ce = circulant(&M_E_EV);
        let cn = circulant(&M_NU_EV);
        let mu = mat_add(&cu, &mat_scale(&phi, fx.q[0]));
        let md = mat_add(&cd, &mat_scale(&phi, fx.q[1]));
        let me = mat_add(&ce, &mat_scale(&phi, fx.q[2]));
        let mn = mat_add(&cn, &mat_scale(&phi, fx.q[3]));
        let ckm = ckm_residuals(&mu, &md);
        let lep = lepton_residuals(&me, &mn);
        let ckm_part: f64 = ckm.iter().map(|x| x * x).sum();
        let lep_part: f64 = lep.iter().map(|x| x * x).sum();
        let total = ckm_part + lep_part;
        assert!((total - 0.026730570).abs() < 1e-6, "joint total {total}");
        assert!((ckm_part - 0.005552567).abs() < 1e-5, "ckm part {ckm_part}");
        assert!((lep_part - 0.021178004).abs() < 1e-5, "lep part {lep_part}");
        assert!((ckm[0] + 0.046237).abs() < 1e-4, "res_us {}", ckm[0]);
        assert!((lep[3] + 0.134375).abs() < 1e-4, "res J_PMNS {}", lep[3]);
    }

    #[test]
    fn joint_cubic_fixture_is_a_strict_local_minimum() {
        let fx = load_fixture();
        let u0 = fx.u;
        let f_vt = |u: &[f64; 9]| -> f64 {
            let g = generators(u);
            let m = monomials3(&g);
            let mut vp = 0.0_f64;
            for j in 0..N3 {
                vp += fx.b[j] * m[j];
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
        assert!(ev[2] > 0.020 && ev[2] < 0.035, "min positive {}", ev[2]);
        assert!(ev[8] > 2.2 && ev[8] < 2.5, "max eigenvalue {}", ev[8]);
        assert!((f_vt(&u0) + 0.320403775).abs() < 1e-6, "vtotal {}", f_vt(&u0));
    }
}
