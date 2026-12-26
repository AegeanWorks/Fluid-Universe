//! Degree-4 Z3-invariant trace-ring potential with the PMNS spurion as a
//! local minimum (wave 37, ADR-406; follow-up to ADR-405).
//!
//! ADR-405 showed that a free Hermitian spurion fits the mass-preserving
//! lepton PMNS exactly (the orientation is the normalized target Ts), but the
//! target was not a critical point of any combination of the three natural
//! Z3-breaking terms (Tr Phi^3, |Tr(Phi P)|^2, |Tr(Phi^2 P)|^2). Here the
//! potential is allowed to be a general Z3-invariant polynomial of degree <= 4
//! in the trace-invariant generators, in the F-basis where P_F = F^dag P F is
//! diagonal:
//!   generators (8): L1 = Tr Phi, L2 = Re Tr(Phi P), L3 = Im Tr(Phi P),
//!     x1 = |(Phi_F)_01|^2, x2 = |(Phi_F)_02|^2, x3 = |(Phi_F)_12|^2,
//!     u = Re((Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02)),
//!     v = Im((Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02)).
//! These generate the ring of invariants of conjugation by the circulant
//! group (which contains P); all are exactly invariant under the torus of
//! F-basis diagonal phase rotations (the U(1)^2 rephasing symmetry), so
//! every 9-dim gradient has rank <= 7 on the unit sphere Tr Phi^2 = 1.
//!
//! The monomial basis of degree <= 4 (L degree 1, x degree 2, u,v degree 3)
//! has 78 terms; the example
//!   (1) builds G = d(monomial)/du at Ts (78 x 9, central differences),
//!       computes its rank, kernel dim and singular values (9 x 9 Gram);
//!   (2) loads the recorded coefficient vector a (examples/z3_potential_coeffs.txt)
//!       and verifies that the potential
//!         Vtotal(Phi) = sum_i a_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2
//!       has zero gradient at Ts, a Hessian with two zero eigenvalues (the
//!       torus) and seven positive eigenvalues (coordinates u in the
//!       orthonormal Hermitian basis, Tr A B = u_A . u_B);
//!   (3) checks the torus invariance of the potential explicitly;
//!   (4) checks that gradient flow from a fixed perturbation returns to the
//!       torus orbit of Ts (same invariant values);
//!   (5) checks quartic growth at radius 20 along deterministic directions.
//!
//! Usage: z3_invariant_potential (stdout is results/z3_invariant_potential.csv)

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const M_NU_EV: [f64; 3] = [6.49218001e-7, 8.61394221e-3, 5.01697120e-2];
const FLOW_DIR: [f64; 9] = [
    -0.52247809728322314,
    0.46373003942257746,
    -0.31949268806150982,
    -0.095104619730836296,
    -0.027647517554476617,
    -0.27187048507863926,
    -0.50191681562568358,
    0.23811372040120837,
    0.13249166933271819,
];
const FLOW_PERT: f64 = 0.05;
const FLOW_STEPS: usize = 4000;
const FLOW_LR: f64 = 0.05;
const GROWTH_R: f64 = 20.0;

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

fn load_coeffs() -> [f64; 78] {
    let raw = include_str!("z3_potential_coeffs.txt");
    let mut a = [0.0_f64; 78];
    let mut seen = [false; 78];
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let p: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(p.len(), 3, "fixture line width");
        let idx: usize = p[0].parse().expect("fixture index");
        let val: f64 = p[2].parse().expect("fixture value");
        assert!(idx < 78 && !seen[idx], "fixture index {idx}");
        a[idx] = val;
        seen[idx] = true;
    }
    for i in 0..78 {
        assert!(seen[i], "missing fixture coefficient {i}");
    }
    a
}

fn vpoly(u: &[f64; 9], a: &[f64; 78]) -> f64 {
    let g = generators(u);
    let m = monomials(&g);
    let mut s = 0.0;
    for i in 0..78 {
        s += a[i] * m[i];
    }
    s
}

fn vtotal(u: &[f64; 9], a: &[f64; 78]) -> f64 {
    let s: f64 = u.iter().map(|x| x * x).sum();
    vpoly(u, a) - 0.5 * s + 0.25 * s * s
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

/// Row-echelon rank of an m x 9 matrix with partial pivoting; tol is absolute.
fn matrix_rank(rows: &[[f64; 9]], tol: f64) -> usize {
    let mut a: Vec<[f64; 9]> = rows.to_vec();
    let mut rank = 0usize;
    for col in 0..9 {
        let mut piv = rank;
        let mut best = 0.0_f64;
        for r in rank..a.len() {
            if a[r][col].abs() > best {
                best = a[r][col].abs();
                piv = r;
            }
        }
        if best <= tol {
            continue;
        }
        a.swap(rank, piv);
        let pv = a[rank][col];
        for r in (rank + 1)..a.len() {
            let factor = a[r][col] / pv;
            if factor == 0.0 {
                continue;
            }
            for c in col..9 {
                a[r][c] -= factor * a[rank][c];
            }
        }
        rank += 1;
        if rank == 9 {
            break;
        }
    }
    rank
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

fn main() {
    let a = load_coeffs();
    let norm_a = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    let u0 = build_target();
    let s0: f64 = u0.iter().map(|x| x * x).sum();
    let g0 = generators(&u0);
    println!("# Degree-4 Z3-invariant trace-ring potential with the PMNS spurion as a local minimum (ADR-406).");
    println!("# Generators: L1=Tr Phi, L2=Re Tr(Phi P), L3=Im Tr(Phi P), x1..x3 = |(Phi_F)_01|^2, |(Phi_F)_02|^2, |(Phi_F)_12|^2, u+iv = (Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02); Phi_F = F^dag Phi F.");
    println!("# 78 monomials of degree <= 4 (L deg 1, x deg 2, u,v deg 3): 3 L, 6 LL, 3 x, 10 LLL, 9 Lx, u, v, 15 LLLL, 18 LLx, 6 xx, 6 Lu/Lv.");
    println!("# Vtotal(Phi) = sum_i a_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; a from examples/z3_potential_coeffs.txt (normalised, ||a|| = 1).");
    println!("# coordinates: orthonormal Hermitian u (Tr A B = u_A . u_B); Ts = F (U_PMNS diag(m_nu) U_PMNS^dag - diag(m_nu)) F^dag / ||T||.");
    println!("section,item,v1,v2,v3,v4,v5");
    // print target scalars via a summary row
    println!(
        "target,summary,norm_u0={:.12},s0={:.12},vpoly={:.9},vtotal={:.9},norm_a={:.12}",
        (s0).sqrt(), s0, vpoly(&u0, &a), vtotal(&u0, &a), norm_a
    );
    println!(
        "target,generators,L1={:.9},L2={:.9},L3={:.9},x1={:.9},x2={:.9},x3={:.9}",
        g0[0], g0[1], g0[2], g0[3], g0[4], g0[5]
    );
    println!("target,holonomy,u={:.9},v={:.9}", g0[6], g0[7]);

    // (1) gradient matrix of the 78 monomials at Ts
    let mut rows: Vec<[f64; 9]> = Vec::with_capacity(78);
    for k in 0..78 {
        let fk = |u: &[f64; 9]| -> f64 {
            let g = generators(u);
            monomials(&g)[k]
        };
        rows.push(grad_fd(&fk, &u0, 1e-6));
    }
    let max_abs = rows
        .iter()
        .flat_map(|r| r.iter())
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let rank = matrix_rank(&rows, 1e-6 * max_abs.max(1.0));
    let kernel_dim = 78 - rank;
    let mut gram = vec![vec![0.0_f64; 9]; 9];
    for r in &rows {
        for i in 0..9 {
            for j in 0..9 {
                gram[i][j] += r[i] * r[j];
            }
        }
    }
    let gev = sym_eig(gram);
    let mut sv: Vec<f64> = gev.iter().map(|x| if *x > 0.0 { x.sqrt() } else { 0.0 }).collect();
    sv.reverse();
    println!("grad,matrix,rank={},kernel_dim={},max_abs={:.6}", rank, kernel_dim, max_abs);
    println!(
        "grad,singular_values,sv1={:.8},sv2={:.8},sv3={:.8},sv4={:.8},sv5={:.8}",
        sv[0], sv[1], sv[2], sv[3], sv[4]
    );
    println!(
        "grad,singular_values2,sv6={:.8},sv7={:.8},sv8={:.8},sv9={:.8}",
        sv[5], sv[6], sv[7], sv[8]
    );

    // waveform: grad Vpoly = sum a_k rows[k]
    let mut gv = [0.0_f64; 9];
    for k in 0..78 {
        for i in 0..9 {
            gv[i] += a[k] * rows[k][i];
        }
    }
    let gv_norm = gv.iter().map(|x| x * x).sum::<f64>().sqrt();
    let gv_radial: f64 = gv.iter().zip(u0.iter()).map(|(x, y)| x * y).sum();
    println!(
        "critical,grad_vpoly,norm={:.3e},radial={:.3e},vpoly={:.9},vtotal={:.9}",
        gv_norm, gv_radial, vpoly(&u0, &a), vtotal(&u0, &a)
    );

    // (2) Hessian of Vtotal at Ts
    let f_vt = |u: &[f64; 9]| -> f64 { vtotal(u, &a) };
    let hmat = hess_fd(&f_vt, &u0, 1e-4);
    let hev = sym_eig(hmat);
    println!(
        "hessian,eigenvalues,ev1={:.9},ev2={:.9},ev3={:.9},ev4={:.9},ev5={:.9}",
        hev[0], hev[1], hev[2], hev[3], hev[4]
    );
    println!(
        "hessian,eigenvalues2,ev6={:.9},ev7={:.9},ev8={:.9},ev9={:.9}",
        hev[5], hev[6], hev[7], hev[8]
    );
    let min_pos = hev.iter().copied().filter(|&x| x > 0.01).fold(f64::INFINITY, |m, x| m.min(x));

    // (3) torus invariance: S = F diag(e^{i theta}) F^dag, M' = S Ts S^dag
    let f = dft();
    let thetas = [0.7_f64, -0.4, -0.3];
    let mut dphase = zero();
    for i in 0..3 {
        dphase[i][i] = (thetas[i].cos(), thetas[i].sin());
    }
    let smat = mat_mul(&mat_mul(&f, &dphase), &dag(&f));
    let ts = from_u(&u0);
    let mrot = mat_mul(&mat_mul(&smat, &ts), &dag(&smat));
    let urot = to_u(&mrot);
    let srot: f64 = urot.iter().map(|x| x * x).sum();
    let dv_poly = (vpoly(&urot, &a) - vpoly(&u0, &a)).abs();
    let dv_tot = (vtotal(&urot, &a) - vtotal(&u0, &a)).abs();
    let groot = generators(&urot);
    let mut gdist_rot = 0.0_f64;
    for i in 0..8 {
        gdist_rot = gdist_rot.max((groot[i] - g0[i]).abs());
    }
    println!(
        "torus,invariance,srot={:.12},dv_poly={:.3e},dv_total={:.3e},max_gen_diff={:.3e}",
        srot, dv_poly, dv_tot, gdist_rot
    );

    // (4) gradient flow from a fixed perturbation
    let d: f64 = FLOW_DIR.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut u = [0.0_f64; 9];
    for i in 0..9 {
        u[i] = u0[i] + FLOW_PERT * FLOW_DIR[i] / d;
    }
    let un: f64 = u.iter().map(|x| x * x).sum::<f64>().sqrt();
    for x in u.iter_mut() {
        *x /= un;
    }
    let v_start = vtotal(&u, &a);
    let mut iters = FLOW_STEPS;
    for it in 0..FLOW_STEPS {
        let g = grad_fd(&f_vt, &u, 1e-6);
        let gu: f64 = g.iter().zip(u.iter()).map(|(x, y)| x * y).sum();
        let mut gt = [0.0_f64; 9];
        for i in 0..9 {
            gt[i] = g[i] - gu * u[i];
        }
        let gn = gt.iter().map(|x| x * x).sum::<f64>().sqrt();
        if gn < 1e-12 {
            iters = it;
            break;
        }
        let step = FLOW_LR / gn.max(1.0);
        for i in 0..9 {
            u[i] -= step * gt[i];
        }
        let nn: f64 = u.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in u.iter_mut() {
            *x /= nn;
        }
    }
    let v_end = vtotal(&u, &a);
    let gend = generators(&u);
    let mut gdist = 0.0_f64;
    for i in 0..8 {
        gdist = gdist.max((gend[i] - g0[i]).abs());
    }
    println!(
        "flow,recovery,iters={},v_start={:.9},v_end={:.9},dv={:.3e},max_gen_diff={:.3e}",
        iters, v_start, v_end, (v_end - vtotal(&u0, &a)).abs(), gdist
    );

    // (5) quartic growth at radius 20 along deterministic directions
    let mut rng = Rng::new(0x5EED_2026_1237);
    let mut vmin = f64::INFINITY;
    let mut vmax = f64::NEG_INFINITY;
    for _k in 0..16 {
        let mut dir = [0.0_f64; 9];
        for x in dir.iter_mut() {
            *x = 2.0 * rng.next() - 1.0;
        }
        let dn: f64 = dir.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in dir.iter_mut() {
            *x *= GROWTH_R / dn;
        }
        let v = vtotal(&dir, &a);
        vmin = vmin.min(v);
        vmax = vmax.max(v);
    }
    println!("growth,radius20,min={:.3e},max={:.3e},directions=16", vmin, vmax);

    // summary in one line for quick reading
    let zeros = hev.iter().filter(|&&x| x.abs() < 1e-6).count();
    let pos = hev.iter().filter(|&&x| x > 0.01).count();
    println!(
        "summary,verdict,zeros={},positive={},min_positive={:.6},rank={},kernel_dim={}",
        zeros, pos, min_pos, rank, kernel_dim
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mat_close(a: &Mat, b: &Mat, tol: f64) -> bool {
        let mut worst = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                worst = worst.max((a[i][j].0 - b[i][j].0).abs()).max((a[i][j].1 - b[i][j].1).abs());
            }
        }
        worst < tol
    }

    #[test]
    fn monomial_ring_and_torus_invariance() {
        // torus rotation S = F diag(e^{i theta}) F^dag leaves every generator invariant
        let f = dft();
        let thetas = [0.9_f64, -0.2, -0.7];
        let mut dph = zero();
        for i in 0..3 {
            dph[i][i] = (thetas[i].cos(), thetas[i].sin());
        }
        let s = mat_mul(&mat_mul(&f, &dph), &dag(&f));
        assert!(mat_close(&mat_mul(&s, &dag(&s)), &{
            let mut id = zero();
            for i in 0..3 {
                id[i][i] = (1.0, 0.0);
            }
            id
        }, 1e-12), "S not unitary");
        let u0 = build_target();
        let m = from_u(&u0);
        let mrot = mat_mul(&mat_mul(&s, &m), &dag(&s));
        let urot = to_u(&mrot);
        let g0 = generators(&u0);
        let gr = generators(&urot);
        for i in 0..8 {
            assert!((g0[i] - gr[i]).abs() < 1e-10, "generator {i}: {} vs {}", g0[i], gr[i]);
        }
        // generator identities on the target: L1 = Tr Ts = 0 (traceless target)
        assert!(g0[0].abs() < 1e-12, "Tr Ts {}", g0[0]);
        // monomial count and spot values
        let mm = monomials(&g0);
        assert_eq!(mm.len(), 78);
        assert!((mm[0] - g0[0]).abs() < 1e-15);
        assert!((mm[3] - g0[0] * g0[0]).abs() < 1e-15);
        assert!((mm[9] - g0[3]).abs() < 1e-15);
        assert!((mm[31] - g0[6]).abs() < 1e-15);
        assert!((mm[32] - g0[7]).abs() < 1e-15);
        assert!((mm[77] - g0[2] * g0[7]).abs() < 1e-15);
    }

    #[test]
    fn fixture_potential_is_critical_with_positive_definite_hessian() {
        let a = load_coeffs();
        let na = a.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((na - 1.0).abs() < 1e-10, "norm a {na}");
        let u0 = build_target();
        let f = |u: &[f64; 9]| -> f64 { vtotal(u, &a) };
        let g = grad_fd(&f, &u0, 1e-6);
        let gn = g.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!(gn < 1e-8, "grad at target {gn}");
        let h = hess_fd(&f, &u0, 1e-4);
        let ev = sym_eig(h);
        let zeros = ev.iter().filter(|&&x| x.abs() < 1e-5).count();
        let pos = ev.iter().filter(|&&x| x > 0.05).count();
        assert_eq!(zeros, 2, "torus zeros: {:?}", ev);
        assert_eq!(pos, 7, "positive eigenvalues: {:?}", ev);
        assert!(ev[2] > 0.09 && ev[2] < 0.11, "min positive {}", ev[2]);
        assert!((ev[8] - 3.0245).abs() < 0.01, "max eigenvalue {}", ev[8]);
        let vp = vpoly(&u0, &a);
        assert!((vp + 0.1519265387).abs() < 1e-7, "vpoly {}", vp);
    }
}
