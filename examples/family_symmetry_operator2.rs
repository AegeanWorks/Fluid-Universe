//! Cross-sector model 2: B also carries a generation coupling.
//!
//! A = a I + c (P + P^dag),  B = b I + d (P + P^dag)  with a = 1 (global scale
//! and phase fixed), so the free parameters are b, c, d complex: six real
//! numbers. Each family mode gives  a_k = 1 + omega^k b,  c_k = c + omega^k d,
//! and hence rho_k^2 = 2|c_k|^2/|a_k|^2 and delta_k = arg(c_k) - arg(a_k).
//! Six shape parameters against six observables means a solution generically
//! exists; the question is whether the residual can be driven to zero, which
//! would show the family-symmetric structure is consistent with the data (not
//! that it predicts it).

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
        // a_k = 1 + omega^k b
        let ak = (1.0 + ca * b.0 - sa * b.1, ca * b.1 + sa * b.0);
        // c_k = c + omega^k d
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
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut best = (f64::INFINITY, [0.0_f64; 6], 0usize, 1.0_f64);
    for (pi, perm) in perms.iter().enumerate() {
        for sign in [1.0_f64, -1.0] {
            for _ in 0..24 {
                let mut x = [0.0_f64; 6];
                for j in 0..6 {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    x[j] = -2.0 + 4.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
                }
                let mut val = residual(&x, *perm, sign);
                let mut step = 0.05;
                for _ in 0..40_000 {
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
                    if gn < 1e-12 { break; }
                    for j in 0..6 { x[j] -= step * g[j] / (1.0 + gn); }
                    let nv = residual(&x, *perm, sign);
                    if nv > val { step *= 0.7; } else { val = nv; step *= 1.02; }
                    if step < 1e-10 { break; }
                }
                if val < best.0 { best = (val, x, pi, sign); }
            }
        }
    }
    let (val, x, pi, sign) = best;
    println!("# best residual {:.3e} at assignment {:?} sign {:+.0}", val, perms[pi], sign);
    println!("# parameters b={:?} c={:?} d={:?}", (x[0], x[1]), (x[2], x[3]), (x[4], x[5]));
    println!("# k  rho^2_model  rho^2_target  delta_model  delta_target");
    for k in 0..3 {
        let ang = TAU * k as f64 / 3.0;
        let (ca, sa) = (ang.cos(), ang.sin());
        let ak = (1.0 + ca * x[0] - sa * x[1], ca * x[1] + sa * x[0]);
        let ck = (x[2] + ca * x[4] - sa * x[5], x[3] + ca * x[5] + sa * x[4]);
        let a2 = ak.0 * ak.0 + ak.1 * ak.1;
        let c2 = ck.0 * ck.0 + ck.1 * ck.1;
        println!(
            "  {k}  {:.6}     {:.6}     {:.6}     {:.6}",
            2.0 * c2 / a2,
            TARGET_RHO2[perms[pi][k]],
            sign * (ck.1.atan2(ck.0) - ak.1.atan2(ak.0)),
            TARGET_DELTA[perms[pi][k]]
        );
    }
}
