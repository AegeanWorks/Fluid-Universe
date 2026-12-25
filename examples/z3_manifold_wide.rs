//! Continuum c=0 manifold-wide lepton fit and the quartic-anisotropy
//! alternative (wave 35, ADR-404; follow-up to ADR-401/402).
//!
//! ADR-401 fitted the lepton mass-preserving PMNS on 136 discrete vacua of the
//! Z3-breaking spurion potential (best total 0.543371 at the flat c=0, g>0
//! manifold) and ADR-402 showed that two independent copies of that vacuum
//! set do not help. Here the c=0 flat manifold is treated as a continuum:
//!
//! Part A (c=0 flat manifold, 6-dimensional): every Hermitian matrix with
//!   Tr Phi^2 = 1 and Tr(Phi P) = 0 is a zero-gradient vacuum of
//!   V = -1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 + g |Tr(Phi P)|^2 at c=0, g>0.
//!   In the F-basis (columns of F diagonalise P) these vacua have a CONSTANT
//!   diagonal: Phi_F = t I + H with H zero-diagonal. The manifold is
//!   parameterised by projecting an arbitrary Hermitian x onto
//!   {Tr(Phi P) = 0, Tr Phi^2 = 1}; a damping Levenberg-Marquardt over
//!   (x[9], log y_e, log y_nu) minimises the 10 ADR-401 mass-preserving
//!   lepton residuals (4 PMNS + 3 charged-lepton + 3 neutrino masses) from
//!   deterministic xorshift starts.
//!
//! Part B (quartic anisotropy |Tr(Phi^2 P)|^2): the Z3-invariant potential
//!   V_h = -1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 + h |Tr(Phi^2 P)|^2 has the
//!   vacuum manifold {Tr Phi^2 = 1, Tr(Phi^2 P) = 0}, which in the F-basis
//!   means all three row norms of Phi_F are equal (1/3). Vacua are found by
//!   gradient descent (step 0.02, off-diagonal gradient entries doubled,
//!   tol 1e-10, 20000 iterations) from deterministic starts and fitted like
//!   Part A.
//!
//! Part C (target shape): the exact y_e = 0 lepton target is
//!   Phi_F = (U_PMNS diag(m_nu) U_PMNS^dag - diag(m_nu)) / y_nu.
//!   Its properties are printed: diagonal spread (must vanish for the c=0
//!   manifold), row-norm^2 ratio max/min (must be 1 for the quartic
//!   manifold), Tr T^3.
//!
//! Usage: z3_manifold_wide (stdout is results/z3_manifold_wide.csv)

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const M_E_EV: [f64; 3] = [0.000511e9, 0.105658e9, 1.77686e9];
const M_NU_EV: [f64; 3] = [6.49218001e-7, 8.61394221e-3, 5.01697120e-2];
const START_E: [f64; 6] = [1e-6, 1e-3, 1.0, 1e3, 1e6, 1e9];
const START_NU: [f64; 5] = [1e-6, 1e-3, 0.1, 1.0, 10.0];
const Y_PAIRS: [[f64; 2]; 5] = [
    [1e-6, 0.03],
    [1e3, 1e-6],
    [1.0, 0.1],
    [1e6, 0.01],
    [1e-3, 1.0],
];
const X_SEED: u64 = 0x5EED_2026_1226;
const N_STARTS_C0: usize = 48;
const N_STARTS_Q: usize = 48;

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

// ---------------------------------------------------------------------------
// c=0 flat manifold projection and quartic-anisotropy dynamics
// ---------------------------------------------------------------------------

fn p2_mat() -> Mat {
    let p = shift_p();
    mat_mul(&p, &p)
}

/// Project a Hermitian matrix M (packed x) onto {Tr(Phi P)=0, Tr Phi^2=1}.
/// Returns the zero matrix when the projection degenerates (caller penalises).
fn project_c0(x: &[f64; 9]) -> Mat {
    let m = unpack(x);
    let p = shift_p();
    let p2 = p2_mat();
    let tp = trace(&mat_mul(&m, &p));
    let tpc = conj(tp);
    let mut q = zero();
    for i in 0..3 {
        for j in 0..3 {
            let a = mul((tpc.0 / 3.0, tpc.1 / 3.0), p[i][j]);
            let b = mul((tp.0 / 3.0, tp.1 / 3.0), p2[i][j]);
            q[i][j] = sub(m[i][j], add(a, b));
        }
    }
    let tr2 = trace(&mat_mul(&q, &q)).0;
    if tr2 <= 1e-30 || !tr2.is_finite() {
        return zero();
    }
    mat_scale(&q, 1.0 / tr2.sqrt())
}

/// Gradient of V_h = -1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 + h |Tr(Phi^2 P)|^2 in
/// the 9 Hermitian coordinates (off-diagonal entries doubled).
fn gradient_h(p: &[f64; 9], h: f64) -> [f64; 9] {
    let m = unpack(p);
    let pmat = shift_p();
    let m2 = mat_mul(&m, &m);
    let e = trace(&m2).0;
    let q = trace(&mat_mul(&m2, &pmat));
    let a = mat_add(&mat_mul(&m, &pmat), &mat_mul(&pmat, &m));
    let adag = dag(&a);
    let mut g = zero();
    for i in 0..3 {
        for j in 0..3 {
            let base = scale_c(m[i][j], e - 1.0);
            let c1 = mul(conj(q), a[i][j]);
            let c2 = mul(q, adag[i][j]);
            g[i][j] = add(base, scale_c(add(c1, c2), h));
        }
    }
    let herm = mat_scale(&mat_add(&g, &dag(&g)), 0.5);
    let mut gp = pack(&herm);
    for k in 3..9 {
        gp[k] *= 2.0;
    }
    gp
}

/// Gradient descent on V_h (step 0.02, tol 1e-10, 20000 iterations).
fn relax_h(p0: &[f64; 9], h: f64) -> ([f64; 9], f64) {
    let mut p = *p0;
    let mut gnorm = 0.0_f64;
    for _ in 0..20000 {
        let g = gradient_h(&p, h);
        gnorm = g.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        if !gnorm.is_finite() {
            return (p, f64::INFINITY);
        }
        if gnorm < 1e-10 {
            break;
        }
        for i in 0..9 {
            p[i] -= 0.02 * g[i];
        }
        if p.iter().any(|v| v.abs() > 1e6) {
            return (p, f64::INFINITY);
        }
    }
    (p, gnorm)
}

// ---------------------------------------------------------------------------
// Small linear algebra and generic damping Levenberg-Marquardt
// ---------------------------------------------------------------------------

fn solve_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if a[piv][col].abs() < 1e-300 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        for j in col..n {
            a[col][j] /= d;
        }
        b[col] /= d;
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = a[r][col];
            if f == 0.0 {
                continue;
            }
            for j in col..n {
                a[r][j] -= f * a[col][j];
            }
            b[r] -= f * b[col];
        }
    }
    Some(b)
}

/// Damping Levenberg-Marquardt over n variables with a forward-difference
/// Jacobian of the m residuals of `eval`. Non-finite candidates are rejected.
fn lm_generic<F: Fn(&[f64]) -> Vec<f64>>(v0: &[f64], eval: &F, max_iter: usize) -> (Vec<f64>, Vec<f64>) {
    let n = v0.len();
    let mut v = v0.to_vec();
    let mut r = eval(&v);
    let mut cost: f64 = r.iter().map(|x| x * x).sum();
    let mut lambda = 1e-3_f64;
    for _ in 0..max_iter {
        let m = r.len();
        let h = 1e-6;
        let mut jac = vec![vec![0.0_f64; n]; m];
        for j in 0..n {
            let mut vp = v.clone();
            vp[j] += h;
            let rp = eval(&vp);
            for i in 0..m {
                jac[i][j] = (rp[i] - r[i]) / h;
            }
        }
        let mut a = vec![vec![0.0_f64; n]; n];
        let mut g = vec![0.0_f64; n];
        for i in 0..m {
            for p in 0..n {
                g[p] += jac[i][p] * r[i];
                for q in 0..n {
                    a[p][q] += jac[i][p] * jac[i][q];
                }
            }
        }
        let mut accepted = false;
        let mut step_norm = 0.0_f64;
        for _inner in 0..40 {
            let mut ad = a.clone();
            for p in 0..n {
                ad[p][p] += lambda;
            }
            let rhs: Vec<f64> = g.iter().map(|x| -x).collect();
            let step = match solve_linear(ad, rhs) {
                Some(s) => s,
                None => {
                    lambda *= 10.0;
                    continue;
                }
            };
            let vn: Vec<f64> = (0..n).map(|p| v[p] + step[p]).collect();
            if vn.iter().any(|x| !x.is_finite()) || vn.iter().any(|x| x.abs() > 200.0) {
                lambda *= 10.0;
                continue;
            }
            let rn = eval(&vn);
            let cn: f64 = rn.iter().map(|x| x * x).sum();
            if cn.is_finite() && cn < cost {
                let imp = cost - cn;
                v = vn;
                r = rn;
                cost = cn;
                lambda = (lambda * 0.3).max(1e-14);
                step_norm = step.iter().map(|x| x * x).sum::<f64>().sqrt();
                accepted = true;
                if imp < 1e-16 * (1.0 + cost) && step_norm < 1e-10 {
                    return (v, r);
                }
                break;
            }
            lambda *= 10.0;
            if lambda > 1e12 {
                break;
            }
        }
        if !accepted || step_norm < 1e-13 {
            break;
        }
    }
    (v, r)
}

struct FitL {
    total: f64,
    pmns: f64,
    ye: f64,
    ynu: f64,
    res: [f64; 10],
}

/// Two-variable (log y_e, log y_nu) LM with the ADR-401 6x5 start grid.
fn best_y_fit(phi: &Mat, ce: &Mat, cn: &Mat) -> FitL {
    let mut best: Option<FitL> = None;
    for &e0 in &START_E {
        for &n0 in &START_NU {
            let eval = |q: &[f64]| -> Vec<f64> {
                let me = mat_add(ce, &mat_scale(phi, q[0].exp()));
                let mn = mat_add(cn, &mat_scale(phi, q[1].exp()));
                lepton_residuals(&me, &mn).to_vec()
            };
            let (vv, rr) = lm_generic(&[e0.ln(), n0.ln()], &eval, 200);
            let total: f64 = rr.iter().map(|x| x * x).sum();
            if !total.is_finite() {
                continue;
            }
            let better = best.as_ref().map_or(true, |b| total < b.total);
            if better {
                let pmns: f64 = rr.iter().take(4).map(|x| x * x).sum();
                let mut res = [0.0_f64; 10];
                res.copy_from_slice(&rr);
                best = Some(FitL {
                    total,
                    pmns,
                    ye: vv[0].exp(),
                    ynu: vv[1].exp(),
                    res,
                });
            }
        }
    }
    best.expect("y fit")
}

/// 2-variable CKM LM (log y_u, log y_d) from the ADR-399 5x5 start grid.
fn best_ckm_fit(phi: &Mat) -> f64 {
    let cu = circulant(&[0.00123, 0.620, 168.26]);
    let cd = circulant(&[0.00267, 0.05316, 2.839]);
    let mut best = f64::INFINITY;
    for &u0 in &[0.01_f64, 0.1, 1.0, 10.0, 100.0] {
        for &d0 in &[0.003_f64, 0.03, 0.3, 3.0, 30.0] {
            let eval = |q: &[f64]| -> Vec<f64> {
                let mu = mat_add(&cu, &mat_scale(phi, q[0].exp()));
                let md = mat_add(&cd, &mat_scale(phi, q[1].exp()));
                ckm_residuals(&mu, &md).to_vec()
            };
            let (_vv, rr) = lm_generic(&[u0.ln(), d0.ln()], &eval, 200);
            let total: f64 = rr.iter().map(|x| x * x).sum();
            if total.is_finite() && total < best {
                best = total;
            }
        }
    }
    best
}

#[derive(Clone)]
struct Sol {
    total: f64,
    pmns: f64,
    ye: f64,
    ynu: f64,
    res: [f64; 10],
    eig: [f64; 3],
    phi: Mat,
    phi_comp_dev: f64, // max |diag(F^dag Phi F) - mean|: must be ~0 on the c=0 manifold
}

fn c0_solutions() -> Vec<Sol> {
    let ce = circulant(&M_E_EV);
    let cn = circulant(&M_NU_EV);
    let mut rng = Rng::new(X_SEED);
    let mut sols = Vec::new();
    for s in 0..N_STARTS_C0 {
        let mut x = [0.0_f64; 9];
        for i in 0..9 {
            x[i] = 0.8 * (2.0 * rng.next() - 1.0);
        }
        let yp = Y_PAIRS[s % Y_PAIRS.len()];
        let mut v0 = vec![0.0_f64; 11];
        v0[..9].copy_from_slice(&x);
        v0[9] = yp[0].ln();
        v0[10] = yp[1].ln();
        let eval = |v: &[f64]| -> Vec<f64> {
            let mut xx = [0.0_f64; 9];
            xx.copy_from_slice(&v[0..9]);
            let phi = project_c0(&xx);
            let me = mat_add(&ce, &mat_scale(&phi, v[9].exp()));
            let mn = mat_add(&cn, &mat_scale(&phi, v[10].exp()));
            lepton_residuals(&me, &mn).to_vec()
        };
        let (vv, _rr) = lm_generic(&v0, &eval, 200);
        let mut xx = [0.0_f64; 9];
        xx.copy_from_slice(&vv[0..9]);
        let phi = project_c0(&xx);
        let fit = best_y_fit(&phi, &ce, &cn);
        let (eig, _) = hermitian_eig(&phi);
        let f = dft();
        let phi_f = mat_mul(&mat_mul(&dag(&f), &phi), &f);
        let mean = (phi_f[0][0].0 + phi_f[1][1].0 + phi_f[2][2].0) / 3.0;
        let mut dev = 0.0_f64;
        for i in 0..3 {
            dev = dev.max((phi_f[i][i].0 - mean).abs());
        }
        sols.push(Sol {
            total: fit.total,
            pmns: fit.pmns,
            ye: fit.ye,
            ynu: fit.ynu,
            res: fit.res,
            eig,
            phi,
            phi_comp_dev: dev,
        });
    }
    sols.sort_by(|a, b| a.total.partial_cmp(&b.total).unwrap_or(std::cmp::Ordering::Equal));
    sols
}

struct Quartic {
    h: f64,
    n_starts: usize,
    n_converged: usize,
    n_diverged: usize,
    n_finite: usize,
    best: f64,
    p10: f64,
    median: f64,
    n_lt_015: usize,
    max_tr2_dev: f64,
    max_abs_q: f64,
    max_rownorm_dev: f64,
}

fn quartic_scan(h: f64) -> Quartic {
    let ce = circulant(&M_E_EV);
    let cn = circulant(&M_NU_EV);
    let f = dft();
    let mut rng = Rng::new(X_SEED.wrapping_add(101));
    let mut totals = Vec::new();
    let mut n_diverged = 0usize;
    let mut n_converged = 0usize;
    let mut max_tr2_dev = 0.0_f64;
    let mut max_abs_q = 0.0_f64;
    let mut max_rownorm_dev = 0.0_f64;
    for _s in 0..N_STARTS_Q {
        let mut x = [0.0_f64; 9];
        for i in 0..9 {
            x[i] = 0.8 * (2.0 * rng.next() - 1.0);
        }
        let (p, gnorm) = relax_h(&x, h);
        if !gnorm.is_finite() || gnorm > 1e-6 {
            n_diverged += 1;
            continue;
        }
        n_converged += 1;
        let phi = unpack(&p);
        let m2 = mat_mul(&phi, &phi);
        let tr2 = trace(&m2).0;
        let q = trace(&mat_mul(&m2, &shift_p()));
        max_tr2_dev = max_tr2_dev.max((tr2 - 1.0).abs());
        max_abs_q = max_abs_q.max((q.0 * q.0 + q.1 * q.1).sqrt());
        let phi_f = mat_mul(&mat_mul(&dag(&f), &phi), &f);
        for i in 0..3 {
            let mut rn = 0.0_f64;
            for j in 0..3 {
                rn += phi_f[i][j].0 * phi_f[i][j].0 + phi_f[i][j].1 * phi_f[i][j].1;
            }
            max_rownorm_dev = max_rownorm_dev.max((rn - 1.0 / 3.0).abs());
        }
        let fit = best_y_fit(&phi, &ce, &cn);
        if fit.total.is_finite() {
            totals.push(fit.total);
        }
    }
    totals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = totals.len();
    Quartic {
        h,
        n_starts: N_STARTS_Q,
        n_converged,
        n_diverged,
        n_finite: n,
        best: if n > 0 { totals[0] } else { f64::NAN },
        p10: if n > 0 { totals[n / 10] } else { f64::NAN },
        median: if n > 0 { totals[n / 2] } else { f64::NAN },
        n_lt_015: totals.iter().filter(|&&t| t < 0.15).count(),
        max_tr2_dev,
        max_abs_q,
        max_rownorm_dev,
    }
}

fn target_shape() -> (f64, f64, f64, f64, f64, f64, f64) {
    let u = pmns_matrix();
    let mut d = zero();
    for i in 0..3 {
        d[i][i] = (M_NU_EV[i], 0.0);
    }
    let mmat = mat_mul(&mat_mul(&u, &d), &dag(&u));
    let mut t = mmat;
    for i in 0..3 {
        t[i][i] = (t[i][i].0 - M_NU_EV[i], t[i][i].1);
    }
    let d0 = t[0][0].0;
    let d1 = t[1][1].0;
    let d2 = t[2][2].0;
    let mn = d0.min(d1).min(d2);
    let mx = d0.max(d1).max(d2);
    let mut norms = [0.0_f64; 3];
    for i in 0..3 {
        for j in 0..3 {
            norms[i] += t[i][j].0 * t[i][j].0 + t[i][j].1 * t[i][j].1;
        }
    }
    let nmin = norms[0].min(norms[1]).min(norms[2]);
    let nmax = norms[0].max(norms[1]).max(norms[2]);
    let t3 = mat_mul(&t, &t);
    let tr3_raw = trace(&mat_mul(&t3, &t)).0;
    let mut tr2 = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            tr2 += t[i][j].0 * t[i][j].0 + t[i][j].1 * t[i][j].1;
        }
    }
    let tr3 = tr3_raw / tr2.powf(1.5);
    // y_e = 0 necessary condition: the target T IS Phi_F = (U m U^dag - diag m)/y_nu;
    // its diagonal must be constant. Its F-basis row norms^2 must be equal.
    (d0, d1, d2, mx - mn, nmax / nmin, tr3, norms[1])
}

fn main() {
    let sols = c0_solutions();
    let totals: Vec<f64> = sols.iter().map(|s| s.total).collect();
    let n = totals.len();
    let n_lt_035 = totals.iter().filter(|&&t| t < 0.35).count();
    let n_lt_015 = totals.iter().filter(|&&t| t < 0.15).count();
    let median = totals[n / 2];
    let p10 = totals[n / 10];
    let best = &sols[0];
    let ckm_at_best = best_ckm_fit(&sols[0].phi);
    println!("# Continuum c=0 manifold lepton fit and the quartic-anisotropy alternative (ADR-404).");
    println!("{}", "# Part A: Phi = project(x) onto {Tr(Phi P)=0, Tr(Phi^2)=1} in the computational basis (c=0, g>0 flat manifold); 11-var damping LM over (x[9], log y_e, log y_nu), 10 ADR-401 mass-preserving lepton residuals; starts: xorshift64 uniform [-0.8,0.8], y pairs cycled.");
    println!("{}", "# Part B: quartic anisotropy h|Tr(Phi^2 P)|^2 (c=0): gradient descent step 0.02, tol 1e-10, 20000 iters, 48 starts; vacua on {Tr Phi^2=1, Tr(Phi^2 P)=0} (F-basis row norms equal).");
    println!("{}", "# Part C: target T = U_PMNS diag(m_nu) U_PMNS^dag - diag(m_nu) (F-basis, y_e=0, normalized by y_nu).");
    println!("section,item,v1,v2,v3,v4,v5");
    println!(
        "c0,summary,{:.6},{:.6},{:.6},{:.6},{:.3e}",
        best.total, best.pmns, best.ye, best.ynu, best.res[1]
    );
    println!("c0,stats,n={},p10={:.6},median={:.6},n_lt_035={},n_lt_015={}", n, p10, median, n_lt_035, n_lt_015);
    println!(
        "c0,best_eig,{:.6},{:.6},{:.6},fdiag_dev={:.3e},ckm_score_at_best={:.6}",
        best.eig[0], best.eig[1], best.eig[2], best.phi_comp_dev, ckm_at_best
    );
    for i in 0..10 {
        println!("c0,best_res_{},{:.6}", i, best.res[i]);
    }
    println!("c0,best2,total={:.6},pmns={:.6},ye={:.3e},ynu={:.3e},eig=({:.4},{:.4},{:.4})", sols[1].total, sols[1].pmns, sols[1].ye, sols[1].ynu, sols[1].eig[0], sols[1].eig[1], sols[1].eig[2]);
    for (i, s) in sols.iter().take(6).enumerate() {
        println!(
            "c0,top{},total={:.6},pmns={:.6},ye={:.3e},ynu={:.3e},eig=({:.4},{:.4},{:.4}),dev={:.2e}",
            i + 1, s.total, s.pmns, s.ye, s.ynu, s.eig[0], s.eig[1], s.eig[2], s.phi_comp_dev
        );
    }
    for h in [0.75_f64, 1.5, 3.0] {
        let q = quartic_scan(h);
        println!(
            "quartic,h={:.2},n_starts={},n_converged={},n_diverged={},n_finite={},best={:.6},p10={:.6},median={:.6},n_lt_015={},max_tr2_dev={:.2e},max_abs_q={:.2e},max_rownorm_dev={:.2e}",
            q.h, q.n_starts, q.n_converged, q.n_diverged, q.n_finite, q.best, q.p10, q.median, q.n_lt_015, q.max_tr2_dev, q.max_abs_q, q.max_rownorm_dev
        );
    }
    let (d0, d1, d2, spread, ratio, tr3, rn1) = target_shape();
    println!("target,T_diag,{:.6},{:.6},{:.6},diag_spread={:.6},diag_sum={:.2e}", d0, d1, d2, spread, d0 + d1 + d2);
    println!("target,T_row_norms,rownorm1={:.6},ratio_max_min={:.4},TrT3_normalized={:.6},TrT2_norm=1", rn1, ratio, tr3);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn manifold_projection_and_target_invariants() {
        let x = [0.3, -0.2, 0.5, 0.1, 0.4, -0.3, 0.2, 0.7, -0.1];
        let phi = project_c0(&x);
        let tr2 = trace(&mat_mul(&phi, &phi)).0;
        let tp = trace(&mat_mul(&phi, &shift_p()));
        assert!((tr2 - 1.0).abs() < 1e-12, "Tr Phi^2 = {tr2}");
        assert!(tp.0.abs() + tp.1.abs() < 1e-12, "Tr(Phi P) = {:?}", tp);
        // F-basis diagonal constant on the c=0 manifold
        let f = dft();
        let phi_f = mat_mul(&mat_mul(&dag(&f), &phi), &f);
        let mean = (phi_f[0][0].0 + phi_f[1][1].0 + phi_f[2][2].0) / 3.0;
        for i in 0..3 {
            assert!((phi_f[i][i].0 - mean).abs() < 1e-10, "diag dev {}", phi_f[i][i].0 - mean);
        }
        let (d0, d1, d2, spread, ratio, tr3, _rn1) = target_shape();
        assert!((d0 + d1 + d2).abs() < 1e-12, "target trace");
        assert!((spread - 0.046248).abs() < 2e-4, "target diag spread {spread}");
        assert!((ratio - 14.57).abs() < 0.3, "target row norm ratio {ratio}");
        assert!((tr3 + 0.106).abs() < 0.005, "Tr T^3 {tr3}");
    }

    #[test]
    fn quartic_gradient_matches_finite_differences() {
        let p = [0.3, -0.2, 0.5, 0.1, 0.4, -0.3, 0.2, 0.7, -0.1];
        let h = 1.5;
        let g = gradient_h(&p, h);
        let eps = 1e-6;
        let mut worst = 0.0_f64;
        for i in 0..9 {
            let mut pp = p;
            pp[i] += eps;
            let mut pm = p;
            pm[i] -= eps;
            let vp = super::potential_h(&unpack(&pp), h);
            let vm = super::potential_h(&unpack(&pm), h);
            let fd = (vp - vm) / (2.0 * eps);
            worst = worst.max((fd - g[i]).abs());
        }
        assert!(worst < 1e-5, "gradient vs finite difference worst {worst}");
    }
}

fn potential_h(m: &Mat, h: f64) -> f64 {
    let m2 = mat_mul(m, m);
    let tr2 = trace(&m2).0;
    let q = trace(&mat_mul(&m2, &shift_p()));
    0.5 * (-1.0) * tr2 + 0.25 * tr2 * tr2 + h * (q.0 * q.0 + q.1 * q.1)
}
