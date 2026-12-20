//! Quartic-potential invariant audit of the strict spurion multiplet
//! (route 4, follow-up to ADR-378).
//!
//! The strict trace-zero Hermitian family-spurion space is the 8-dimensional
//! S3 representation A1 + A2 + 3E (strict basis without diag_A1). This example:
//!
//! (a) builds the S3 representation on the 8-dimensional trace-zero space and
//!     on the full 9-dimensional Hermitian space for the stated permutation
//!     action, checks the characters, and counts the S3-invariant polynomials
//!     of degrees 1-4 (via characters of Sym^d) together with the CP-even /
//!     CP-odd split of the quartic invariants;
//! (b) measures the CP-odd fraction of the exact up and down spurions in the
//!     strict basis (A2 and the two E imaginary copies);
//! (c) extracts the three E-copy orientation angles (diag, realoff, imag) in
//!     the strict basis and tests the "single S3-breaking parameter" hypothesis
//!     (a common E orientation angle for all three copies);
//! (d) records the strict-irrep scale ratios of the exact spurions as the
//!     reference for the two-tensor projection audit in spurion_two_tensor.
//!
//! Usage: spurion_potential (stdout is results/spurion_potential.csv)

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const S12: f64 = 0.2243;
const S13: f64 = 0.00394;
const S23: f64 = 0.0422;
const DELTA: f64 = 1.144;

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
fn zero() -> Mat {
    [[(0.0, 0.0); 3]; 3]
}
fn diag(d: [f64; 3]) -> Mat {
    let mut m = zero();
    for i in 0..3 {
        m[i][i] = (d[i], 0.0);
    }
    m
}
fn mm(a: &Mat, b: &Mat) -> Mat {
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
fn sub_m(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sub(a[i][j], b[i][j]);
        }
    }
    out
}
fn scale_m(a: &Mat, s: f64) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = (a[i][j].0 * s, a[i][j].1 * s);
        }
    }
    out
}
fn inner(a: &Mat, b: &Mat) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            s += mul(conj(a[i][j]), b[i][j]).0;
        }
    }
    s
}
fn ckm(s12: f64, s13: f64, s23: f64, delta: f64) -> Mat {
    let c12 = (1.0 - s12 * s12).sqrt();
    let c13 = (1.0 - s13 * s13).sqrt();
    let c23 = (1.0 - s23 * s23).sqrt();
    let e = (delta.cos(), delta.sin());
    let em = (delta.cos(), -delta.sin());
    let mut v = zero();
    v[0][0] = (c12 * c13, 0.0);
    v[0][1] = (s12 * c13, 0.0);
    v[0][2] = (s13 * em.0, s13 * em.1);
    v[1][0] = (-s12 * c23 - c12 * s23 * s13 * e.0, -c12 * s23 * s13 * e.1);
    v[1][1] = (c12 * c23 - s12 * s23 * s13 * e.0, -s12 * s23 * s13 * e.1);
    v[1][2] = (s23 * c13, 0.0);
    v[2][0] = (s12 * s23 - c12 * c23 * s13 * e.0, -c12 * c23 * s13 * e.1);
    v[2][1] = (-c12 * s23 - s12 * c23 * s13 * e.0, -s12 * c23 * s13 * e.1);
    v[2][2] = (c23 * c13, 0.0);
    v
}
fn spurion_up(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(&dag(v), &dd), v), &dd)
}
fn spurion_down(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(v, &dd), &dag(v)), &dd)
}
fn sym_pairs(x: f64, y: f64, z: f64) -> Mat {
    let mut m = zero();
    m[0][1] = (x, 0.0);
    m[1][0] = (x, 0.0);
    m[0][2] = (y, 0.0);
    m[2][0] = (y, 0.0);
    m[1][2] = (z, 0.0);
    m[2][1] = (z, 0.0);
    m
}
fn im_pairs(x: f64, y: f64, z: f64) -> Mat {
    let mut m = zero();
    m[0][1] = (0.0, x);
    m[1][0] = (0.0, -x);
    m[0][2] = (0.0, y);
    m[2][0] = (0.0, -y);
    m[1][2] = (0.0, z);
    m[2][1] = (0.0, -z);
    m
}
fn strict_basis() -> [Mat; 9] {
    let mut b = [zero(); 9];
    b[0] = scale_m(&diag([1.0, 1.0, 1.0]), 1.0 / 3.0_f64.sqrt());
    b[1] = scale_m(&sym_pairs(1.0, 1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[2] = scale_m(&im_pairs(1.0, -1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[3] = scale_m(&diag([1.0, 1.0, -2.0]), 1.0 / 6.0_f64.sqrt());
    b[4] = scale_m(&diag([1.0, -1.0, 0.0]), 1.0 / 2.0_f64.sqrt());
    b[5] = scale_m(&sym_pairs(1.0, 1.0, -2.0), 1.0 / (2.0 * 3.0_f64.sqrt()));
    b[6] = scale_m(&sym_pairs(1.0, -1.0, 0.0), 0.5);
    b[7] = scale_m(&im_pairs(1.0, 1.0, 0.0), 0.5);
    b[8] = scale_m(&im_pairs(1.0, -1.0, -2.0), 1.0 / 12.0_f64.sqrt());
    b
}
fn coeffs(h: &Mat, b: &[Mat; 9]) -> [f64; 9] {
    std::array::from_fn(|k| inner(&b[k], h))
}
fn perm_matrix(m: &Mat, p: [usize; 3]) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[p[i]][p[j]] = m[i][j];
        }
    }
    out
}
fn all_perms() -> [[usize; 3]; 6] {
    [
        [0, 1, 2],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
        [1, 2, 0],
        [2, 0, 1],
    ]
}
fn rep_matrix(b: &[Mat; 9], p: [usize; 3], idxs: &[usize]) -> Vec<Vec<f64>> {
    let n = idxs.len();
    let mut r = vec![vec![0.0; n]; n];
    for (l, &li) in idxs.iter().enumerate() {
        let t = perm_matrix(&b[li], p);
        for (k, &ki) in idxs.iter().enumerate() {
            r[k][l] = inner(&b[ki], &t);
        }
    }
    r
}
fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut out = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in 0..n {
                s += a[i][k] * b[k][j];
            }
            out[i][j] = s;
        }
    }
    out
}
fn mat_trace(a: &[Vec<f64>]) -> f64 {
    (0..a.len()).map(|i| a[i][i]).sum()
}
fn trace_power(a: &[Vec<f64>], k: usize) -> f64 {
    if k == 0 {
        return a.len() as f64;
    }
    let mut p = a.to_vec();
    for _ in 1..k {
        p = mat_mul(&p, a);
    }
    mat_trace(&p)
}
/// Complete homogeneous symmetric polynomial h_d of the eigenvalues of A.
fn h_d(a: &[Vec<f64>], d: usize) -> f64 {
    let ps: Vec<f64> = (1..=d).map(|k| trace_power(a, k)).collect();
    let mut h = vec![0.0; d + 1];
    h[0] = 1.0;
    for k in 1..=d {
        let mut s = 0.0;
        for j in 1..=k {
            s += ps[j - 1] * h[k - j];
        }
        h[k] = s / k as f64;
    }
    h[d]
}
fn invariant_dim(reps: &[Vec<Vec<f64>>], d: usize) -> f64 {
    reps.iter().map(|r| h_d(r, d)).sum::<f64>() / reps.len() as f64
}
fn left_diag(diag: &[f64], a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = diag.len();
    let mut out = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            out[i][j] = diag[i] * a[i][j];
        }
    }
    out
}
fn cp_trace_invariants(reps: &[Vec<Vec<f64>>], cp: &[f64], d: usize) -> f64 {
    reps.iter()
        .map(|r| h_d(&left_diag(cp, r), d))
        .sum::<f64>()
        / reps.len() as f64
}
fn angle_deg(y: f64, x: f64) -> f64 {
    y.atan2(x).to_degrees()
}
fn mod180(a: f64) -> f64 {
    let mut m = a % 180.0;
    if m < -90.0 {
        m += 180.0;
    }
    if m >= 90.0 {
        m -= 180.0;
    }
    m
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);
    let sb = strict_basis();
    let cu = coeffs(&hu, &sb);
    let cd = coeffs(&hd, &sb);

    let mut gram = 0.0_f64;
    for i in 0..9 {
        for j in 0..9 {
            let want = if i == j { 1.0 } else { 0.0 };
            gram = gram.max((inner(&sb[i], &sb[j]) - want).abs());
        }
    }

    println!("# Quartic-potential invariant audit of the strict spurion multiplet (route 4, follow-up to ADR-378).");
    println!("# Strict basis S (9): 0 diag_A1, 1 realoff_A1, 2 A2_imag, 3 diag_E1, 4 diag_E2, 5 realoff_E1, 6 realoff_E2, 7 E_imag1, 8 E_imag2.");
    println!("# Trace-zero 8-space drops index 0 (diag_A1); CP signs (8): + - + + + + - - (A2 and E imaginary copies are CP-odd).");
    println!("# H_u = V^dag D_u V - D_u; H_d = V D_d V^dag - D_d; PDG CKM s12=0.2243 s13=0.00394 s23=0.0422 delta=1.144 rad; M_Z masses.");
    println!("# cols: kind,name,fields...");
    println!("check,gram,strict,{gram:.3e}");

    let perms = all_perms();
    let idx8: Vec<usize> = (1..9).collect();
    let idx9: Vec<usize> = (0..9).collect();
    let reps8: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx8)).collect();
    let reps9: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx9)).collect();
    let char8_t = mat_trace(&reps8[1]);
    let char8_c = mat_trace(&reps8[4]);
    let char9_t = mat_trace(&reps9[1]);
    let char9_c = mat_trace(&reps9[4]);
    println!(
        "check,char,tracezero8_transposition,{char8_t:.9},tracezero8_3cycle,{char8_c:.9},full9_transposition,{char9_t:.9},full9_3cycle,{char9_c:.9}"
    );

    let cp8 = [1.0, -1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0];
    let cp9 = [1.0, 1.0, -1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0];
    let mut cp_commute = 0.0_f64;
    for i in 0..8 {
        for j in 0..8 {
            cp_commute = cp_commute
                .max((cp8[i] * reps8[1][i][j] - reps8[1][i][j] * cp8[j]).abs());
            cp_commute = cp_commute
                .max((cp8[i] * reps8[4][i][j] - reps8[4][i][j] * cp8[j]).abs());
        }
    }
    for i in 0..9 {
        for j in 0..9 {
            cp_commute = cp_commute
                .max((cp9[i] * reps9[1][i][j] - reps9[1][i][j] * cp9[j]).abs());
            cp_commute = cp_commute
                .max((cp9[i] * reps9[4][i][j] - reps9[4][i][j] * cp9[j]).abs());
        }
    }
    println!("check,cp_commute,{cp_commute:.3e}");

    let d1_8 = invariant_dim(&reps8, 1);
    let d2_8 = invariant_dim(&reps8, 2);
    let d3_8 = invariant_dim(&reps8, 3);
    let d4_8 = invariant_dim(&reps8, 4);
    let d1_9 = invariant_dim(&reps9, 1);
    let d2_9 = invariant_dim(&reps9, 2);
    let d3_9 = invariant_dim(&reps9, 3);
    let d4_9 = invariant_dim(&reps9, 4);
    println!(
        "invariant,tracezero8,d1,{d1_8:.6},d2,{d2_8:.6},d3,{d3_8:.6},d4,{d4_8:.6}"
    );
    println!(
        "invariant,full9,d1,{d1_9:.6},d2,{d2_9:.6},d3,{d3_9:.6},d4,{d4_9:.6}"
    );
    let tr_cp_q = cp_trace_invariants(&reps8, &cp8, 4);
    println!(
        "invariant,cp_tracezero8_quartic,total,{d4_8:.6},trace_cp,{tr_cp_q:.6},even,{:.6},odd,{:.6}",
        (d4_8 + tr_cp_q) / 2.0,
        (d4_8 - tr_cp_q) / 2.0
    );

    // CP-odd fractions of the exact spurions
    for (name, c) in [("up", cu), ("down", cd)] {
        let tot: f64 = (1..9).map(|k| c[k] * c[k]).sum();
        let odd = c[2] * c[2] + c[7] * c[7] + c[8] * c[8];
        let even = tot - odd;
        println!(
            "cpfraction,{name},cp_odd,{odd:.9},total,{tot:.9},frac,{:.9},cp_even_frac,{:.9}",
            odd / tot,
            even / tot
        );
    }

    // E-copy orientation angles in the strict basis
    for (name, c) in [("up", cu), ("down", cd)] {
        let a_diag = angle_deg(c[4], c[3]);
        let a_real = angle_deg(c[6], c[5]);
        let a_imag = angle_deg(c[8], c[7]);
        let rd = mod180(a_diag - a_real);
        let rr = 0.0;
        let ri = mod180(a_imag - a_real);
        let spread = rd.max(rr).max(ri) - rd.min(rr).min(ri);
        println!(
            "angle,{name},diag,{a_diag:.6},realoff,{a_real:.6},imag,{a_imag:.6},rel_diag,{rd:.6},rel_realoff,{rr:.6},rel_imag,{ri:.6},spread_mod180,{spread:.6}"
        );
    }
    // per-copy down-up offsets (mod 180)
    let off = |i1: usize, i2: usize| -> f64 {
        mod180(angle_deg(cd[i2], cd[i1]) - angle_deg(cu[i2], cu[i1]))
    };
    let off_d = off(3, 4);
    let off_r = off(5, 6);
    let off_i = off(7, 8);
    println!(
        "angle,down_minus_up_mod180,diag,{off_d:.6},realoff,{off_r:.6},imag,{off_i:.6},spread,{:.6}",
        off_d.max(off_r).max(off_i) - off_d.min(off_r).min(off_i)
    );

    // Exact strict scale ratios (reference)
    let scale = |idx: &[usize]| -> (f64, f64, f64) {
        let vu: Vec<f64> = idx.iter().map(|&k| cu[k]).collect();
        let vd: Vec<f64> = idx.iter().map(|&k| cd[k]).collect();
        let nu: f64 = vu.iter().map(|x| x * x).sum::<f64>().sqrt();
        let nd: f64 = vd.iter().map(|x| x * x).sum::<f64>().sqrt();
        let c = vu.iter().zip(vd.iter()).map(|(a, b)| a * b).sum::<f64>() / (nu * nu);
        (c, nu, nd)
    };
    let (ca1, nu1, nd1) = scale(&[1]);
    let (ca2, nu2, nd2) = scale(&[2]);
    let (ce, nne, nde) = scale(&[3, 4, 5, 6, 7, 8]);
    println!(
        "scale,strict,A1,c,{ca1:.9},norm_up,{nu1:.9},norm_down,{nd1:.9},A2,c,{ca2:.9},norm_up,{nu2:.9},norm_down,{nd2:.9},E,c,{ce:.9},norm_up,{nne:.9},norm_down,{nde:.9}"
    );
    println!(
        "ratio,strict,A1_over_E,{:.9},A2_over_E,{:.9},A1_over_A2,{:.9}",
        ca1 / ce,
        ca2 / ce,
        ca1 / ca2
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn invariant_audit_and_angles() {
        let sb = strict_basis();
        let idx8: Vec<usize> = (1..9).collect();
        let idx9: Vec<usize> = (0..9).collect();
        let perms = all_perms();
        let reps8: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx8)).collect();
        let reps9: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx9)).collect();
        assert!((mat_trace(&reps8[1]) - 0.0).abs() < 1e-12);
        assert!((mat_trace(&reps8[4]) + 1.0).abs() < 1e-12);
        assert!((invariant_dim(&reps8, 1) - 1.0).abs() < 1e-9);
        assert!((invariant_dim(&reps8, 2) - 8.0).abs() < 1e-9);
        assert!((invariant_dim(&reps8, 3) - 21.0).abs() < 1e-9);
        assert!((invariant_dim(&reps8, 4) - 59.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 1) - 2.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 2) - 10.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 3) - 31.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 4) - 90.0).abs() < 1e-9);
        let cp8 = [1.0, -1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0];
        let tr = cp_trace_invariants(&reps8, &cp8, 4);
        assert!((((invariant_dim(&reps8, 4) + tr) / 2.0) - 36.0).abs() < 1e-9);
        assert!((((invariant_dim(&reps8, 4) - tr) / 2.0) - 23.0).abs() < 1e-9);
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let cu = coeffs(&spurion_up(&v, up), &sb);
        let cd = coeffs(&spurion_down(&v, down), &sb);
        let tot_u: f64 = (1..9).map(|k| cu[k] * cu[k]).sum();
        let odd_u = cu[2] * cu[2] + cu[7] * cu[7] + cu[8] * cu[8];
        assert!((odd_u / tot_u - 0.007196879).abs() < 1e-6);
        let tot_d: f64 = (1..9).map(|k| cd[k] * cd[k]).sum();
        let odd_d = cd[2] * cd[2] + cd[7] * cd[7] + cd[8] * cd[8];
        assert!((odd_d / tot_d - 0.007335432).abs() < 1e-6);
        // E-copy orientation spread in up
        let a_diag = angle_deg(cu[4], cu[3]);
        let a_real = angle_deg(cu[6], cu[5]);
        let a_imag = angle_deg(cu[8], cu[7]);
        let rd = mod180(a_diag - a_real);
        let ri = mod180(a_imag - a_real);
        let spread = rd.max(0.0).max(ri) - rd.min(0.0).min(ri);
        assert!((spread - 32.355393).abs() < 1e-4, "spread {spread}");
    }
}
