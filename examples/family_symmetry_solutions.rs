//! Uniqueness of the six-parameter family embedding.
//!
//! Model 2 (A and B both circulants, a = 1) fits the six flavour numbers
//! exactly. This example runs the optimiser from many random starts, keeps
//! every solution with residual < 1e-9 and clusters them by parameter
//! distance, to see whether the embedding is unique.

use std::f64::consts::TAU;

const TARGET_RHO2: [f64; 3] = [1.0, 5.0 / 4.0, 5.0 / 3.0];
const TARGET_DELTA: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn residual(x: &[f64; 6], perm: [usize; 3], sign: f64) -> f64 {
    let b = (x[0], x[1]);
    let c = (x[2], x[3]);
    let d = (x[4], x[5]);
    let mut total = 0.0;
    for k in 0..3 {
        let ang = TAU * k as f64 / 3.0;
        let (ca, sa) = (ang.cos(), ang.sin());
        let ak = (1.0 + ca * b.0 - sa * b.1, ca * b.1 + sa * b.0);
        let ck = (c.0 + ca * d.0 - sa * d.1, c.1 + ca * d.1 + sa * d.0);
        let a2 = ak.0 * ak.0 + ak.1 * ak.1;
        let c2 = ck.0 * ck.0 + ck.1 * ck.1;
        if a2 < 1e-12 { return 1e6; }
        let rho2 = 2.0 * c2 / a2;
        let delta = sign * (ck.1.atan2(ck.0) - ak.1.atan2(ak.0));
        let tr = TARGET_RHO2[perm[k]];
        let td = TARGET_DELTA[perm[k]];
        total += (rho2 / tr - 1.0) * (rho2 / tr - 1.0);
        total += 50.0 * (delta - td) * (delta - td);
    }
    total
}

fn main() {
    let perms: [[usize; 3]; 6] = [
        [0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0],
    ];
    // Evaluate the model-2 solution first.
    let known = [-0.40817611919216235_f64, -0.6661379835859673, 0.8157687341937793, -0.13861076298407665, -0.3073910412899868, -0.4963812056215025];
    println!("# residual at the model-2 solution: {:.3e}", residual(&known, [2, 1, 0], -1.0));
    let mut state = 0x123456789ABCDEF_u64;
    let mut solutions: Vec<([f64; 6], usize, f64)> = Vec::new();
    for (pi, perm) in perms.iter().enumerate() {
        for sign in [1.0_f64, -1.0] {
            for _ in 0..80 {
                let mut x = [0.0_f64; 6];
                for j in 0..6 {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    x[j] = -2.0 + 4.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
                }
                let mut val = residual(&x, *perm, sign);
                let mut step = 0.05;
                for _ in 0..60_000 {
                    let mut g = [0.0_f64; 6];
                    for j in 0..6 {
                        let h = 1e-6;
                        let mut xp = x;
                        let mut xm = x;
                        xp[j] += h;
                        xm[j] -= h;
                        g[j] = (residual(&xp, *perm, sign) - residual(&xm, *perm, sign)) / (2.0 * h);
                    }
                    let gn: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
                    if gn < 1e-13 { break; }
                    for j in 0..6 { x[j] -= step * g[j] / (1.0 + gn); }
                    let nv = residual(&x, *perm, sign);
                    if nv > val { step *= 0.7; } else { val = nv; step *= 1.02; }
                    if step < 1e-11 { break; }
                }
                if val < 1e-9 {
                    let mut is_new = true;
                    for (s, _, _) in &solutions {
                        let dist: f64 = (0..6).map(|j| (s[j] - x[j]) * (s[j] - x[j])).sum::<f64>().sqrt();
                        if dist < 1e-3 { is_new = false; break; }
                    }
                    if is_new { solutions.push((x, pi, val)); }
                }
            }
        }
    }
    println!("# distinct exact solutions found: {}", solutions.len());
    for (x, pi, val) in &solutions {
        println!(
            "  assignment {:?} residual {:.1e}  b=({:.4},{:.4}) c=({:.4},{:.4}) d=({:.4},{:.4})",
            perms[*pi], val, x[0], x[1], x[2], x[3], x[4], x[5]
        );
    }
}
