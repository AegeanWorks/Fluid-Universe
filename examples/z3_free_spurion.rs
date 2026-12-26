//! Free Hermitian spurion test (wave 36, ADR-405; follow-up to ADR-404).
//!
//! ADR-404 closed the two natural single-anisotropy Z3-breaking manifolds for
//! the lepton sector: the c=0, g>0 vacuum manifold has a constant F-basis
//! diagonal (target diagonal spread 0.046248 eV) and the quartic |Tr(Phi^2 P)|^2
//! manifold has equal F-basis row norms (target row-norm^2 ratio 14.57).
//! This example removes the anisotropy altogether and asks whether ANY single
//! Hermitian 3x3 spurion Phi with Tr Phi^2 = 1 fits the data:
//!
//!   Part A (lepton mass-preserving fit, 10 residuals):
//!     M_e = F diag(m_e) F^dag + y_e Phi, M_nu = F diag(m_nu) F^dag + y_nu Phi
//!     in eV; targets |U_e2|=0.54795, |U_mu3|=0.73074, |U_e3|=0.14832,
//!     |J_PMNS|=0.02625 (J weight 0.5) and the six doublet masses; 9 + 2
//!     parameters (Phi on the unit sphere, y_e, y_nu), LM from deterministic
//!     xorshift starts.
//!   Part B (joint fit, 14 residuals): the same Phi also shifted with (y_u, y_d)
//!     to fit the four CKM observables (|V_us|, |V_cb|, |V_ub|, |J|, J weight
//!     0.5); 9 + 4 parameters.
//!   Part C (critical-point test at the exact target): the y_e=0 target in the
//!     computational basis is Ts = F (U_PMNS diag(m_nu) U_PMNS^dag - diag(m_nu)) F^dag
//!     / ||T_F||; its Z3 invariants Tr Ts^3, |Tr(Ts P)|, |Tr(Ts^2 P)| and the
//!     three tangent gradients of the potential terms (Tr Phi^3, |Tr(Phi P)|^2,
//!     |Tr(Phi^2 P)|^2) are computed; the singular values of the normalised
//!     gradient matrix test whether any (a, g, h) makes Ts a critical point.
//!
//! Usage: z3_free_spurion (stdout is results/z3_free_spurion.csv)

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const M_E_EV: [f64; 3] = [0.000511e9, 0.105658e9, 1.77686e9];
const M_NU_EV: [f64; 3] = [6.49218001e-7, 8.61394221e-3, 5.01697120e-2];
const N_STARTS_LEP: usize = 200;
const N_STARTS_JOINT: usize = 120;
const X_SEED: u64 = 0x5EED_2026_1226;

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
    fn log_uniform(&mut self, lo: f64, hi: f64) -> f64 {
        (lo.ln() + (hi.ln() - lo.ln()) * self.next()).exp()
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


/// Normalise a Hermitian matrix x to the unit sphere Tr Phi^2 = 1.
fn sphere(x: &[f64; 9]) -> Mat {
    let m = unpack(x);
    let tr2 = trace(&mat_mul(&m, &m)).0;
    if tr2 <= 1e-300 || !tr2.is_finite() {
        return zero();
    }
    mat_scale(&m, 1.0 / tr2.sqrt())
}

struct FreeFit {
    total: f64,
    part_a: f64,
    part_b: f64,
    ys: Vec<f64>,
    phi: Mat,
    res: Vec<f64>,
}

fn best_free_fit<F: Fn(&[f64]) -> Vec<f64>>(
    starts: usize,
    eval: &F,
    dim: usize,
    y_init: &[f64],
    rng: &mut Rng,
) -> (FreeFit, Vec<f64>) {
    let mut vals: Vec<f64> = Vec::new();
    let mut best: Option<FreeFit> = None;
    for _s in 0..starts {
        let mut v = vec![0.0_f64; dim];
        for i in 0..9 {
            v[i] = 0.8 * (2.0 * rng.next() - 1.0);
        }
        for (k, &y) in y_init.iter().enumerate() {
            v[9 + k] = y.ln();
        }
        let (vv, rr) = lm_generic(&v, eval, 500);
        let total: f64 = rr.iter().map(|x| x * x).sum();
        if !total.is_finite() {
            continue;
        }
        vals.push(total);
        let better = best.as_ref().map_or(true, |b| total < b.total);
        if better {
            let mut xx = [0.0_f64; 9];
            xx.copy_from_slice(&vv[0..9]);
            let ys: Vec<f64> = (0..(dim - 9)).map(|k| vv[9 + k].exp()).collect();
            let n1: f64 = rr.iter().take(4).map(|x| x * x).sum();
            let n2: f64 = rr.iter().skip(4).map(|x| x * x).sum();
            best = Some(FreeFit {
                total,
                part_a: n1,
                part_b: n2,
                ys,
                phi: sphere(&xx),
                res: rr,
            });
        }
    }
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    (best.expect("free fit"), vals)
}

fn lepton_eval<'a>(ce: &'a Mat, cn: &'a Mat) -> impl Fn(&[f64]) -> Vec<f64> + 'a {
    move |v: &[f64]| -> Vec<f64> {
        let mut xx = [0.0_f64; 9];
        xx.copy_from_slice(&v[0..9]);
        let phi = sphere(&xx);
        let me = mat_add(ce, &mat_scale(&phi, v[9].exp()));
        let mn = mat_add(cn, &mat_scale(&phi, v[10].exp()));
        lepton_residuals(&me, &mn).to_vec()
    }
}

fn joint_eval<'a>(cu: &'a Mat, cd: &'a Mat, ce: &'a Mat, cn: &'a Mat) -> impl Fn(&[f64]) -> Vec<f64> + 'a {
    move |v: &[f64]| -> Vec<f64> {
        let mut xx = [0.0_f64; 9];
        xx.copy_from_slice(&v[0..9]);
        let phi = sphere(&xx);
        let mu = mat_add(cu, &mat_scale(&phi, v[9].exp()));
        let md = mat_add(cd, &mat_scale(&phi, v[10].exp()));
        let me = mat_add(ce, &mat_scale(&phi, v[11].exp()));
        let mn = mat_add(cn, &mat_scale(&phi, v[12].exp()));
        let c = ckm_residuals(&mu, &md);
        let l = lepton_residuals(&me, &mn);
        let mut out = Vec::with_capacity(14);
        out.extend_from_slice(&c);
        out.extend_from_slice(&l);
        out
    }
}

/// Hermitian part of a 3x3 real/complex matrix.
fn herm_part(m: &Mat) -> Mat {
    mat_scale(&mat_add(m, &dag(m)), 0.5)
}

/// Tangent gradient of a real invariant at a unit-sphere point M:
/// G_t = G - Tr(G M) M (the radial part removed).
fn tangent(g: &Mat, m: &Mat) -> Mat {
    let c = trace(&mat_mul(g, m)).0;
    let gm: Mat = std::array::from_fn(|i| std::array::from_fn(|j| (m[i][j].0 * c, m[i][j].1 * c)));
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sub(g[i][j], gm[i][j]);
        }
    }
    out
}

/// Gradient of Tr(M^3) = 3 M^2 (Hermitian part).
fn grad_tr3(m: &Mat) -> Mat {
    mat_scale(&mat_mul(m, m), 3.0)
}

/// Gradient of |Tr(M P)|^2 = conj(tp) P + tp P^T.
fn grad_abs_tp2(m: &Mat) -> Mat {
    let p = shift_p();
    let pt = transpose(&p);
    let tp = trace(&mat_mul(m, &p));
    let ct = conj(tp);
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = add(mul(ct, p[i][j]), mul(tp, pt[i][j]));
        }
    }
    out
}

/// Gradient of |Tr(M^2 P)|^2 = conj(q) (M P + P M) + q (M P + P M)^dag.
fn grad_abs_tp2_sq(m: &Mat) -> Mat {
    let p = shift_p();
    let q = trace(&mat_mul(&mat_mul(m, m), &p));
    let a = mat_add(&mat_mul(m, &p), &mat_mul(&p, m));
    let ad = dag(&a);
    let cq = conj(q);
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = add(mul(cq, a[i][j]), mul(q, ad[i][j]));
        }
    }
    out
}

/// Pack a Hermitian gradient into the Euclidean 9-vector (off-diagonal doubled).
fn pack_metric(m: &Mat) -> [f64; 9] {
    let mut v = pack(m);
    for k in 3..9 {
        v[k] *= 2.0;
    }
    v
}

fn norm9(v: &[f64; 9]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn main() {
    let cu = circulant(&[0.00123, 0.620, 168.26]);
    let cd = circulant(&[0.00267, 0.05316, 2.839]);
    let ce = circulant(&M_E_EV);
    let cn = circulant(&M_NU_EV);
    println!("# Free Hermitian spurion test (ADR-405): any single Hermitian Phi (Tr Phi^2 = 1) fitting leptons / joint CKM+leptons.");
    println!("# M_s = F diag(m_s) F^dag + y_s Phi in eV; m_e=[0.000511,0.105658,1.77686] GeV*1e9, m_nu=[6.49218001e-7,8.61394221e-3,5.01697120e-2] eV; m_u=[0.00123,0.620,168.26], m_d=[0.00267,0.05316,2.839] GeV.");
    println!("# Part A: 10 mass-preserving lepton residuals (|U_e2|=0.54795, |U_mu3|=0.73074, |U_e3|=0.14832, |J_PMNS|=0.02625 with J weight 0.5; 3 charged-lepton + 3 neutrino mass relative deviations), 9+2 params, 200 xorshift starts (x in [-0.8,0.8], y_e=1, y_nu=0.04).");
    println!("# Part B: 14 residuals (4 CKM + 10 lepton), 9+4 params, 120 starts (y_u=1, y_d=0.01, y_e=1, y_nu=0.04).");
    println!("# Part C: target Ts = F (U_PMNS diag(m_nu) U_PMNS^dag - diag(m_nu)) F^dag / ||T_F||; tangent gradients at Ts of Tr Phi^3, |Tr(Phi P)|^2, |Tr(Phi^2 P)|^2 (off-diagonal doubled metric), normalised, Gram eigenvalues -> singular values.");
    println!("section,item,v1,v2,v3,v4,v5,v6");

    // Part A
    let mut rng = Rng::new(X_SEED);
    let ev_a = lepton_eval(&ce, &cn);
    let (best_a, vals_a) = best_free_fit(N_STARTS_LEP, &ev_a, 11, &[1.0, 0.04], &mut rng);
    let n_a = vals_a.len();
    let n_a_lt_015 = vals_a.iter().filter(|&&v| v < 0.15).count();
    let n_a_lt_005 = vals_a.iter().filter(|&&v| v < 0.05).count();
    let n_a_lt_1e3 = vals_a.iter().filter(|&&v| v < 1e-3).count();
    let p10_a = vals_a[n_a / 10];
    let med_a = vals_a[n_a / 2];
    let (eig_a, _) = hermitian_eig(&best_a.phi);
    let f = dft();
    let phi_f = mat_mul(&mat_mul(&dag(&f), &best_a.phi), &f);
    println!(
        "A,summary,total={:.9},pmns_part={:.9},max_abs_res={:.3e},ye={:.6},ynu={:.6}",
        best_a.total,
        best_a.part_a,
        best_a.res.iter().fold(0.0_f64, |a, b| a.max(b.abs())),
        best_a.ys[0],
        best_a.ys[1]
    );
    println!(
        "A,spectrum,eig1={:.6},eig2={:.6},eig3={:.6},fdiag1={:.6},fdiag2={:.6},fdiag3={:.6}",
        eig_a[0], eig_a[1], eig_a[2], phi_f[0][0].0, phi_f[1][1].0, phi_f[2][2].0
    );
    println!(
        "A,stats,n={},n_lt_1e-3={},n_lt_0_05={},n_lt_0_15={},p10={:.6},median={:.6}",
        n_a, n_a_lt_1e3, n_a_lt_005, n_a_lt_015, p10_a, med_a
    );
    for (i, r) in best_a.res.iter().enumerate() {
        println!("A,res_{},{:.9}", i, r);
    }

    // Part B
    let mut rng_b = Rng::new(X_SEED.wrapping_add(1));
    let ev_b = joint_eval(&cu, &cd, &ce, &cn);
    let (best_b, vals_b) = best_free_fit(N_STARTS_JOINT, &ev_b, 13, &[1.0, 0.01, 1.0, 0.04], &mut rng_b);
    let n_b = vals_b.len();
    let n_b_lt_015 = vals_b.iter().filter(|&&v| v < 0.15).count();
    let p10_b = vals_b[n_b / 10];
    let med_b = vals_b[n_b / 2];
    let (eig_b, _) = hermitian_eig(&best_b.phi);
    println!(
        "B,summary,total={:.9},ckm_part={:.9},lep_part={:.9},yu={:.6},yd={:.6},ye={:.6},ynu={:.6}",
        best_b.total, best_b.part_a, best_b.part_b, best_b.ys[0], best_b.ys[1], best_b.ys[2], best_b.ys[3]
    );
    println!(
        "B,spectrum,eig1={:.6},eig2={:.6},eig3={:.6},n={},n_lt_0_15={},p10={:.6},median={:.6}",
        eig_b[0], eig_b[1], eig_b[2], n_b, n_b_lt_015, p10_b, med_b
    );
    for (i, r) in best_b.res.iter().enumerate() {
        println!("B,res_{},{:.9}", i, r);
    }

    // Part C
    let u = pmns_matrix();
    let mut dnu = zero();
    for i in 0..3 {
        dnu[i][i] = (M_NU_EV[i], 0.0);
    }
    let mmat = mat_mul(&mat_mul(&u, &dnu), &dag(&u));
    let mut tf = mmat;
    for i in 0..3 {
        tf[i][i] = (tf[i][i].0 - M_NU_EV[i], tf[i][i].1);
    }
    let norm_t = norm2(&tf).sqrt();
    let ts = mat_scale(&mat_mul(&mat_mul(&f, &tf), &dag(&f)), 1.0 / norm_t);
    let (eig_t, _) = hermitian_eig(&ts);
    let tr3 = trace(&mat_mul(&mat_mul(&ts, &ts), &ts)).0;
    let ptp = trace(&mat_mul(&ts, &shift_p()));
    let q2p = trace(&mat_mul(&mat_mul(&ts, &ts), &shift_p()));
    let abs_p = (ptp.0 * ptp.0 + ptp.1 * ptp.1).sqrt();
    let abs_q = (q2p.0 * q2p.0 + q2p.1 * q2p.1).sqrt();
    let ts_f = mat_mul(&mat_mul(&dag(&f), &ts), &f);
    println!(
        "C,target,eig1={:.6},eig2={:.6},eig3={:.6},TrTs3={:.6},abs_TrTsP={:.6},abs_TrTs2P={:.6}",
        eig_t[0], eig_t[1], eig_t[2], tr3, abs_p, abs_q
    );
    println!(
        "C,target_diag,comp1={:.6},comp2={:.6},comp3={:.6},fdiag1={:.6},fdiag2={:.6},fdiag3={:.6}",
        ts[0][0].0, ts[1][1].0, ts[2][2].0, ts_f[0][0].0, ts_f[1][1].0, ts_f[2][2].0
    );
    // tangent gradients (Hermitian part first)
    let g1 = tangent(&herm_part(&grad_tr3(&ts)), &ts);
    let g2 = tangent(&herm_part(&grad_abs_tp2(&ts)), &ts);
    let g3 = tangent(&herm_part(&grad_abs_tp2_sq(&ts)), &ts);
    let mut cols: Vec<[f64; 9]> = Vec::new();
    for g in [&g1, &g2, &g3] {
        let v = pack_metric(g);
        let n = norm9(&v);
        let mut w = [0.0_f64; 9];
        for k in 0..9 {
            w[k] = v[k] / n;
        }
        cols.push(w);
    }
    let mut gram = zero();
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0_f64;
            for k in 0..9 {
                s += cols[i][k] * cols[j][k];
            }
            gram[i][j] = (s, 0.0);
        }
    }
    let (geig, gvec) = hermitian_eig(&gram);
    let sv: Vec<f64> = geig.iter().map(|x| if *x > 0.0 { x.sqrt() } else { 0.0 }).collect();
    // geig ascending -> sv ascending; smallest right singular vector = gvec column 0
    // (a column is defined up to a complex phase; renormalise its real parts)
    let rn = (gvec[0][0].0 * gvec[0][0].0 + gvec[1][0].0 * gvec[1][0].0 + gvec[2][0].0 * gvec[2][0].0).sqrt();
    let va = gvec[0][0].0 / rn;
    let vg = gvec[1][0].0 / rn;
    let vh = gvec[2][0].0 / rn;
    println!(
        "C,gradients,sv1={:.6},sv2={:.6},sv3={:.6},smallest_sv={:.6},v_a={:.4},v_g={:.4},v_h={:.4}",
        sv[0], sv[1], sv[2], sv[0], va, vg, vh
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn target_and_gradient_identities() {
        let f = dft();
        let u = pmns_matrix();
        let mut dnu = zero();
        for i in 0..3 {
            dnu[i][i] = (M_NU_EV[i], 0.0);
        }
        let mmat = mat_mul(&mat_mul(&u, &dnu), &dag(&u));
        let mut tf = mmat;
        for i in 0..3 {
            tf[i][i] = (tf[i][i].0 - M_NU_EV[i], tf[i][i].1);
        }
        let norm_t = norm2(&tf).sqrt();
        assert!((norm_t - 0.04624).abs() < 2e-4, "norm_t {norm_t}");
        let ts = mat_scale(&mat_mul(&mat_mul(&f, &tf), &dag(&f)), 1.0 / norm_t);
        let tr2 = trace(&mat_mul(&ts, &ts)).0;
        assert!((tr2 - 1.0).abs() < 1e-12, "Tr Ts^2 {tr2}");
        let tr3 = trace(&mat_mul(&mat_mul(&ts, &ts), &ts)).0;
        assert!((tr3 + 0.105924).abs() < 1e-4, "Tr Ts^3 {tr3}");
        // the tangent gradient is orthogonal to Ts: Tr(G_t Ts) = 0
        for g in [
            herm_part(&grad_tr3(&ts)),
            herm_part(&grad_abs_tp2(&ts)),
            herm_part(&grad_abs_tp2_sq(&ts)),
        ] {
            let gt = tangent(&g, &ts);
            let c = trace(&mat_mul(&gt, &ts)).0;
            assert!(c.abs() < 1e-10, "tangent orthogonality {c}");
            // tangent gradient is Hermitian
            let d = mat_add(&gt, &dag(&gt));
            let e = mat_scale(&d, 0.5);
            let mut worst = 0.0_f64;
            for i in 0..3 {
                for j in 0..3 {
                    worst = worst.max((e[i][j].0 - gt[i][j].0).abs());
                }
            }
            assert!(worst < 1e-10, "tangent gradient not Hermitian {worst}");
        }
        // finite-difference check of |Tr(M P)|^2 gradient on an off-sphere point
        let p = shift_p();
        let m = unpack(&[0.3, -0.2, 0.5, 0.1, 0.4, -0.3, 0.2, 0.7, -0.1]);
        let g = herm_part(&grad_abs_tp2(&m));
        let eps = 1e-6;
        let mut worst = 0.0_f64;
        let f_of = |mat: &Mat| -> f64 {
            let t = trace(&mat_mul(mat, &p));
            t.0 * t.0 + t.1 * t.1
        };
        for i in 0..9 {
            let mut pp = [0.3, -0.2, 0.5, 0.1, 0.4, -0.3, 0.2, 0.7, -0.1];
            let mut pm = pp;
            pp[i] += eps;
            pm[i] -= eps;
            let fd = (f_of(&unpack(&pp)) - f_of(&unpack(&pm))) / (2.0 * eps);
            let gv = pack_metric(&g)[i];
            worst = worst.max((fd - gv).abs());
        }
        assert!(worst < 1e-5, "|Tr MP|^2 gradient vs fd {worst}");
    }

    #[test]
    fn gram_eigenvector_is_unit() {
        let f = dft();
        let u = pmns_matrix();
        let mut dnu = zero();
        for i in 0..3 {
            dnu[i][i] = (M_NU_EV[i], 0.0);
        }
        let mmat = mat_mul(&mat_mul(&u, &dnu), &dag(&u));
        let mut tf = mmat;
        for i in 0..3 {
            tf[i][i] = (tf[i][i].0 - M_NU_EV[i], tf[i][i].1);
        }
        let norm_t = norm2(&tf).sqrt();
        let ts = mat_scale(&mat_mul(&mat_mul(&f, &tf), &dag(&f)), 1.0 / norm_t);
        let g1 = tangent(&herm_part(&grad_tr3(&ts)), &ts);
        let g2 = tangent(&herm_part(&grad_abs_tp2(&ts)), &ts);
        let g3 = tangent(&herm_part(&grad_abs_tp2_sq(&ts)), &ts);
        let mut cols: Vec<[f64; 9]> = Vec::new();
        for g in [&g1, &g2, &g3] {
            let v = pack_metric(g);
            let n = norm9(&v);
            let mut w = [0.0_f64; 9];
            for k in 0..9 {
                w[k] = v[k] / n;
            }
            cols.push(w);
        }
        let mut gram = zero();
        for i in 0..3 {
            for j in 0..3 {
                let mut s = 0.0_f64;
                for k in 0..9 {
                    s += cols[i][k] * cols[j][k];
                }
                gram[i][j] = (s, 0.0);
            }
        }
        let (geig, gvec) = hermitian_eig(&gram);
        // check eigenvectors are unit and G v = lambda v
        for col in 0..3 {
            let mut n2 = 0.0_f64;
            for r in 0..3 {
                n2 += gvec[r][col].0 * gvec[r][col].0 + gvec[r][col].1 * gvec[r][col].1;
            }
            assert!((n2 - 1.0).abs() < 1e-9, "col {col} norm^2 {n2}");
            for r in 0..3 {
                let mut s = (0.0, 0.0);
                for k in 0..3 {
                    s = add(s, mul(gram[r][k], gvec[k][col]));
                }
                let lam = mul((geig[col], 0.0), gvec[r][col]);
                assert!((s.0 - lam.0).abs() + (s.1 - lam.1).abs() < 1e-9, "Gv-lv col {col} row {r}");
            }
        }
        let (_, _) = (f, u);
    }

    #[test]
    fn sphere_normalises() {
        let x = [0.3, -0.2, 0.5, 0.1, 0.4, -0.3, 0.2, 0.7, -0.1];
        let m = sphere(&x);
        let tr2 = trace(&mat_mul(&m, &m)).0;
        assert!((tr2 - 1.0).abs() < 1e-12, "Tr Phi^2 {tr2}");
        // eigenvalues of a Hermitian matrix are real and sum to the trace
        let (eig, _) = hermitian_eig(&m);
        let s: f64 = eig.iter().sum();
        assert!((s - trace(&m).0).abs() < 1e-9, "eig trace {s} vs {}", trace(&m).0);
    }
}
