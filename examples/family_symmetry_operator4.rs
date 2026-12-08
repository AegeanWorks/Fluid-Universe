//! Cross-sector model 4: five parameters (b and d share a phase).
//!
//! Model 2 fitted b and d with the same phase, suggesting the reduction
//!   b = rb e^{i phi},  d = rd e^{i phi},  c = rc e^{i psi},  a = 1,
//! five real parameters against six observables. An exact fit would leave one
//! genuine prediction; a residual means the shared phase was accidental.

use std::f64::consts::TAU;

const TARGET_RHO2: [f64; 3] = [1.0, 5.0 / 4.0, 5.0 / 3.0];
const TARGET_DELTA: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn residual(x: &[f64; 5], perm: [usize; 3], sign: f64) -> f64 {
    let (rb, rd, rc, phi, psi) = (x[0], x[1], x[2], x[3], x[4]);
    let b = (rb * phi.cos(), rb * phi.sin());
    let d = (rd * phi.cos(), rd * phi.sin());
    let c = (rc * psi.cos(), rc * psi.sin());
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
    let mut state = 0xA5A5A5A5DEADBEEF_u64;
    let mut best = (f64::INFINITY, [0.0_f64; 5], 0usize, 1.0_f64);
    for (pi, perm) in perms.iter().enumerate() {
        for sign in [1.0_f64, -1.0] {
            for _ in 0..40 {
                let mut x = [0.0_f64; 5];
                for j in 0..5 {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    x[j] = -2.0 + 4.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
                }
                let mut val = residual(&x, *perm, sign);
                let mut step = 0.05;
                for _ in 0..80_000 {
                    let mut g = [0.0_f64; 5];
                    for j in 0..5 {
                        let h = 1e-6;
                        let mut xp = x;
                        let mut xm = x;
                        xp[j] += h;
                        xm[j] -= h;
                        g[j] = (residual(&xp, *perm, sign) - residual(&xm, *perm, sign)) / (2.0 * h);
                    }
                    let gn: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
                    if gn < 1e-13 { break; }
                    for j in 0..5 { x[j] -= step * g[j] / (1.0 + gn); }
                    let nv = residual(&x, *perm, sign);
                    if nv > val { step *= 0.7; } else { val = nv; step *= 1.02; }
                    if step < 1e-11 { break; }
                }
                if val < best.0 { best = (val, x, pi, sign); }
            }
        }
    }
    let (val, x, pi, sign) = best;
    println!("# five-parameter model: residual {:.4e} assignment {:?} sign {:+.0}", val, perms[pi], sign);
    println!("# rb={:.5} rd={:.5} rc={:.5} phi={:.5} psi={:.5}", x[0], x[1], x[2], x[3], x[4]);
    let b = (x[0] * x[3].cos(), x[0] * x[3].sin());
    let d = (x[1] * x[3].cos(), x[1] * x[3].sin());
    let c = (x[2] * x[4].cos(), x[2] * x[4].sin());
    println!("# k  rho^2_model  rho^2_target  delta_model  delta_target");
    for k in 0..3 {
        let ang = TAU * k as f64 / 3.0;
        let (ca, sa) = (ang.cos(), ang.sin());
        let ak = (1.0 + ca * b.0 - sa * b.1, ca * b.1 + sa * b.0);
        let ck = (c.0 + ca * d.0 - sa * d.1, c.1 + ca * d.1 + sa * d.0);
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
