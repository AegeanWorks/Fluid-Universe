//! Two-flavon model with charges fixed by the Z3 family symmetry.
//!
//! Three family-breaking fields chi_j carry Z3 charges i_j, and two flavons
//! Phi_1, Phi_2 carry charges q1, q2. A coupling chi_j Phi_1^p Phi_2^r is
//! allowed when p q1 + r q2 + i_j = 0 (mod 3). The symmetry therefore fixes the
//! exponents only modulo 3; this example enumerates every allowed assignment
//! (charges and exponent choices), solves for the two complex VEVs by linear
//! least squares in (ln|Phi|, arg Phi) and reports the best residual against
//! the six required couplings.

type C = (f64, f64);

const COUPLINGS: [C; 3] = [
    (-0.408176, -0.666138),
    (0.815769, -0.138611),
    (-0.307391, -0.496381),
];

fn main() {
    let m: [f64; 3] = [
        (COUPLINGS[0].0.powi(2) + COUPLINGS[0].1.powi(2)).sqrt(),
        (COUPLINGS[1].0.powi(2) + COUPLINGS[1].1.powi(2)).sqrt(),
        (COUPLINGS[2].0.powi(2) + COUPLINGS[2].1.powi(2)).sqrt(),
    ];
    let phi: [f64; 3] = [
        COUPLINGS[0].1.atan2(COUPLINGS[0].0),
        COUPLINGS[1].1.atan2(COUPLINGS[1].0),
        COUPLINGS[2].1.atan2(COUPLINGS[2].0),
    ];
    println!("# required moduli {:?}", m);
    println!("# required phases {:?}", phi);

    let mut best = (f64::INFINITY, 0i32, 0i32, [0i32; 3], [(0i32, 0i32); 3], 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut allowed_total = 0usize;
    for q1 in 0..3i32 {
        for q2 in 0..3i32 {
            if q1 == 0 && q2 == 0 { continue; }
            for i1 in 0..3i32 {
                for i2 in 0..3i32 {
                    for i3 in 0..3i32 {
                        let charges = [i1, i2, i3];
                        // allowed exponents per field
                        let mut allowed: [Vec<(i32, i32)>; 3] = [Vec::new(), Vec::new(), Vec::new()];
                        for j in 0..3 {
                            for p in 0..3i32 {
                                for r in 0..3i32 {
                                    if (p * q1 + r * q2 + charges[j]).rem_euclid(3) == 0 {
                                        allowed[j].push((p, r));
                                    }
                                }
                            }
                        }
                        // enumerate one choice per field
                        for a0 in &allowed[0] {
                            for a1 in &allowed[1] {
                                for a2 in &allowed[2] {
                                    allowed_total += 1;
                                    let exps = [*a0, *a1, *a2];
                                    // six linear equations in (u1, u2, th1, th2)
                                    // ln m_j = p_j u1 + r_j u2 ; phi_j = p_j th1 + r_j th2
                                    let mut ata = [[0.0_f64; 4]; 4];
                                    let mut atb = [0.0_f64; 4];
                                    for j in 0..3 {
                                        // modulus equation
                                        let row = [exps[j].0 as f64, exps[j].1 as f64, 0.0, 0.0];
                                        let rhs = m[j].ln();
                                        for a in 0..4 {
                                            for b in 0..4 { ata[a][b] += row[a] * row[b]; }
                                            atb[a] += row[a] * rhs;
                                        }
                                        // phase equation
                                        let rowp = [0.0, 0.0, exps[j].0 as f64, exps[j].1 as f64];
                                        let rhsp = phi[j];
                                        for a in 0..4 {
                                            for b in 0..4 { ata[a][b] += rowp[a] * rowp[b]; }
                                            atb[a] += rowp[a] * rhsp;
                                        }
                                    }
                                    // solve 4x4 by Gaussian elimination
                                    let sol = solve4(ata, atb);
                                    if sol.is_none() { continue; }
                                    let s = sol.unwrap();
                                    let (u1, u2, th1, th2) = (s[0], s[1], s[2], s[3]);
                                    let mut res = 0.0;
                                    for j in 0..3 {
                                        let model_m = ((exps[j].0 as f64) * u1 + (exps[j].1 as f64) * u2).exp();
                                        let model_p = (exps[j].0 as f64) * th1 + (exps[j].1 as f64) * th2;
                                        res += ((model_m - m[j]) / m[j]).powi(2);
                                        let d = wrap(model_p - phi[j]);
                                        res += d * d;
                                    }
                                    if res < best.0 {
                                        best = (res, q1, q2, charges, exps, u1, u2, th1, th2);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    println!("# symmetry-allowed assignments enumerated: {allowed_total}");
    println!("# best: flavon charges ({},{}) field charges {:?} exponents {:?} residual {:.4e}",
        best.1, best.2, best.3, best.4, best.0);
    println!("# |Phi1|={:.5} arg1={:.5} |Phi2|={:.5} arg2={:.5}", best.5.exp(), best.7, best.6.exp(), best.8);
    for j in 0..3 {
        let model_m = ((best.4[j].0 as f64) * best.5 + (best.4[j].1 as f64) * best.6).exp();
        let model_p = (best.4[j].0 as f64) * best.7 + (best.4[j].1 as f64) * best.8;
        println!("# coupling {} model |.|={:.6} arg={:+.6} vs data |.|={:.6} arg={:+.6}",
            j, model_m, wrap(model_p), m[j], phi[j]);
    }
}

fn wrap(x: f64) -> f64 {
    let tau = std::f64::consts::TAU;
    let mut y = x.rem_euclid(tau);
    if y > std::f64::consts::PI { y -= tau; }
    y
}

fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let mut piv = col;
        for r in (col + 1)..4 { if a[r][col].abs() > a[piv][col].abs() { piv = r; } }
        if a[piv][col].abs() < 1e-12 { return None; }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        for r in (col + 1)..4 {
            let f = a[r][col] / d;
            for c in col..4 { a[r][c] -= f * a[col][c]; }
            b[r] -= f * b[col];
        }
    }
    let mut x = [0.0_f64; 4];
    for i in (0..4).rev() {
        let mut s = b[i];
        for j in (i + 1)..4 { s -= a[i][j] * x[j]; }
        x[i] = s / a[i][i];
    }
    Some(x)
}
