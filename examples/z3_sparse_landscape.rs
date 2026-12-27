//! Basin and landscape tests of the recorded SPARSE cubic Z3-invariant
//! trace-ring potentials: the 9-term Ts potential (ADR-409) and the 10-term
//! joint-optimal u_j potential (ADR-410) (wave 42, ADR-411).
//!
//! ADR-410 showed via 200 gradient flows that the full 33-term Ts cubic has
//! no deeper minimum (192/200 flows within 1e-4 of V(Ts)). ADR-406's 78-term
//! quartic potential had a deeper minimum at V = -0.50119, and ADR-411 found
//! that the full 33-term joint u_j cubic has deeper minima too. This example
//! applies the same flow test to the two recorded sparse cubic potentials,
//! whose coefficient vectors are read from the recorded result files:
//!   results/z3_cubic_sparse.csv        (final,coeffs: 9 terms, Ts target)
//!   results/z3_joint_cubic_sparse.csv  (final,coeffs: 10 terms, u_j target)
//! The CSV coefficients are rounded to 6 decimals; they are renormalised to
//! ||b|| = 1 here (their raw norms are 0.99999998 and 1.00000027). Because of
//! the rounding the recorded b is a very slightly perturbed potential: the
//! FD gradient at the target orientation is ~5e-7 (Ts9) and ~1.6e-7 (u_j10),
//! not zero.
//!
//! Protocol (identical to ADR-410/411): N_STARTS = 200 xorshift starts
//! (uniform [-1,1]^9 normalised), ITERS = 3000 normalised tangential-gradient
//! steps, lr = 0.05, FD tangential gradient (h = 1e-6), stop if |g_t| < 1e-12.
//! Seeds: 0x5EED_2026_1245 for Ts9, 0x5EED_2026_1246 for u_j10.
//!
//! Usage: z3_sparse_landscape (stdout is results/z3_sparse_landscape.csv)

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
const CLUSTER_TOL: f64 = 5e-4;
const SEED_TS9: u64 = 0x5EED_2026_1245;
const SEED_J10: u64 = 0x5EED_2026_1246;

/// Parse a `final,coeffs,idx:val ...` row from a sparse-search result CSV.
/// Returns the full 33-entry coefficient vector as recorded (unnormalised)
/// and the number of recorded terms.
fn parse_sparse_csv(path: &str) -> ([f64; N3], usize) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("read {path}: {e}"));
    let mut b = [0.0_f64; N3];
    let mut terms = 0usize;
    for line in text.lines() {
        let line = line.trim();
        if !line.starts_with("final,coeffs,") {
            continue;
        }
        let body = line["final,coeffs,".len()..].trim();
        for tok in body.split_whitespace() {
            let mut it = tok.split(':');
            let idx: usize = it.next().expect("coeff index").parse().expect("idx");
            let val: f64 = it.next().expect("coeff value").parse().expect("val");
            assert!(idx < N3, "coeff index {idx}");
            b[idx] = val;
            terms += 1;
        }
    }
    assert!(terms > 0, "no final,coeffs row in {path}");
    (b, terms)
}

/// The orientation u_j from examples/z3_joint_cubic_fixture.txt.
fn load_uj() -> [f64; 9] {
    let raw = include_str!("z3_joint_cubic_fixture.txt");
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts[0] == "u" {
            assert_eq!(parts.len(), 10, "u row width");
            let mut u = [0.0_f64; 9];
            for i in 0..9 {
                u[i] = parts[1 + i].parse().expect("u entry");
            }
            return u;
        }
    }
    panic!("u row missing in z3_joint_cubic_fixture.txt");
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

fn run_landscape(label: &str, u0: &[f64; 9], braw: &[f64; N3], terms: usize, seed: u64) {
    let raw_norm = braw.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut b = *braw;
    for x in b.iter_mut() {
        *x /= raw_norm;
    }
    let v0 = vtotal(u0, &b);
    let g0 = grad_fd(&|u: &[f64; 9]| vtotal(u, &b), u0, FD_H);
    let gn0 = norm9(&g0);
    let gens0 = generators(u0);
    println!(
        "{label},target,terms={},raw_norm={:.12},v0={:.9},grad_norm={:.3e},iters={},starts={},lr={}",
        terms, raw_norm, v0, gn0, ITERS, N_STARTS, LR
    );
    let mut rng = Rng::new(seed);
    let f = |u: &[f64; 9]| vtotal(u, &b);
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
    let mut all_v: Vec<f64> = Vec::with_capacity(N_STARTS);
    let mut outliers: Vec<(usize, f64, f64, f64)> = Vec::new();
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
        "{label},flows,n_lt_1e4={},n_lt_1e3={},n_deeper={},min_v={:.9},max_v={:.9},v0={:.9}",
        n_close_1e4, n_close_1e3, n_deeper, min_v, max_v, v0
    );
    println!(
        "{label},orbit,n_dist_lt_1e3={},n_dist_lt_1e2={},outliers={}",
        n_dist_1e3, n_dist_1e2, outliers.len()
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
    for (s, v, gap, dist) in outliers.iter().take(8) {
        println!("{label},outlier,start={},v={:.9},gap={:.3e},dist={:.6}", s, v, gap, dist);
    }
    println!(
        "{label},summary,n_deeper={},min_v={:.9},v0={:.9},dominant={}",
        n_deeper,
        min_v,
        v0,
        if n_close_1e4 >= 180 { 1 } else { 0 }
    );
}

fn main() {
    let (b_ts9_raw, t_ts9) = parse_sparse_csv("results/z3_cubic_sparse.csv");
    let (b_j10_raw, t_j10) = parse_sparse_csv("results/z3_joint_cubic_sparse.csv");
    let u_ts = build_target();
    let u_j = load_uj();
    println!("# Basin and landscape tests of the recorded sparse cubic Z3-invariant trace-ring potentials (ADR-411): 9-term Ts (results/z3_cubic_sparse.csv) and 10-term u_j (results/z3_joint_cubic_sparse.csv).");
    println!("# Vtotal(Phi) = sum_i b_i M_i(Phi) - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; CSV coefficients are rounded to 6 decimals and renormalised to ||b|| = 1 (raw norms reported); the FD gradient at the target is not exactly zero because of the rounding.");
    println!("# Gradient flow on the unit sphere: N=200 xorshift starts, ITERS=3000 steps, lr=0.05, FD tangential gradient (h=1e-6), stop if |g_t|<1e-12; seeds 0x5EED_2026_1245 (Ts9), 0x5EED_2026_1246 (u_j10).");
    println!("# Endpoint diagnostics: Vtotal, generator distance |gens(u)-gens(target)| (8 invariants), final tangential gradient |g_t|; endpoint V values clustered at 5e-4.");
    println!("section,item,v1,v2,v3,v4,v5,v6,v7");
    run_landscape("ts9", &u_ts, &b_ts9_raw, t_ts9, SEED_TS9);
    run_landscape("uj10", &u_j, &b_j10_raw, t_j10, SEED_J10);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_csvs_are_parsed_and_perturbations_are_tiny() {
        let (b_ts9, t9) = parse_sparse_csv("results/z3_cubic_sparse.csv");
        let (b_j10, t10) = parse_sparse_csv("results/z3_joint_cubic_sparse.csv");
        assert_eq!(t9, 9, "ts9 term count");
        assert_eq!(t10, 10, "uj10 term count");
        let n9 = b_ts9.iter().map(|x| x * x).sum::<f64>().sqrt();
        let n10 = b_j10.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!((n9 - 1.0).abs() < 1e-6, "ts9 raw norm {n9}");
        assert!((n10 - 1.0).abs() < 1e-6, "uj10 raw norm {n10}");
        // normalised: gradients at the target orientations are tiny (rounding only)
        let mut b = b_ts9;
        for x in b.iter_mut() {
            *x /= n9;
        }
        let u_ts = build_target();
        let g = grad_fd(&|u: &[f64; 9]| vtotal(u, &b), &u_ts, 1e-6);
        assert!(norm9(&g) < 1e-5, "ts9 grad at Ts {}", norm9(&g));
        let v0 = vtotal(&u_ts, &b);
        assert!((v0 + 0.261713676).abs() < 1e-6, "ts9 V0 {v0}");
        let mut b = b_j10;
        for x in b.iter_mut() {
            *x /= n10;
        }
        let u_j = load_uj();
        let g = grad_fd(&|u: &[f64; 9]| vtotal(u, &b), &u_j, 1e-6);
        assert!(norm9(&g) < 1e-5, "uj10 grad at u_j {}", norm9(&g));
        let v0 = vtotal(&u_j, &b);
        assert!((v0 + 0.263064576).abs() < 1e-6, "uj10 V0 {v0}");
    }
}
