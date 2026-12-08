//! Cross-sector model 3: constrained family alignment, three parameters.
//!
//! The six-parameter fit of model 2 produced b and d with the same phase,
//! -2.12 rad, close to -2 pi/3 = arg(omega^2). This example fixes that
//! structure:  b = rb omega^2,  d = rd omega^2,  c = rc real,  a = 1.
//! Three real parameters against six observables, so a match would be a
//! genuine prediction rather than a fit.

use std::f64::consts::TAU;

const TARGET_RHO2: [f64; 3] = [1.0, 5.0 / 4.0, 5.0 / 3.0];
const TARGET_DELTA: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn residual(x: &[f64; 3], perm: [usize; 3], sign: f64) -> f64 {
    // omega^2 = exp(-2 pi i / 3)
    let (w2r, w2i) = ((-TAU / 3.0).cos(), (-TAU / 3.0).sin());
    let b = (x[0] * w2r, x[0] * w2i);
    let d = (x[1] * w2r, x[1] * w2i);
    let c = (x[2], 0.0);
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
    let mut state = 0x243F6A8885A308D3_u64;
    let mut best = (f64::INFINITY, [0.0_f64; 3], 0usize, 1.0_f64);
    for (pi, perm) in perms.iter().enumerate() {
        for sign in [1.0_f64, -1.0] {
            for _ in 0..40 {
                let mut x = [0.0_f64; 3];
                for j in 0..3 {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    x[j] = -1.5 + 3.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
                }
                let mut val = residual(&x, *perm, sign);
                let mut step = 0.05;
                for _ in 0..60_000 {
                    let mut g = [0.0_f64; 3];
                    for j in 0..3 {
                        let h = 1e-6;
                        let mut xp = x;
                        let mut xm = x;
                        xp[j] += h;
                        xm[j] -= h;
                        g[j] = (residual(&xp, *perm, sign) - residual(&xm, *perm, sign)) / (2.0 * h);
                    }
                    let gn: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
                    if gn < 1e-13 { break; }
                    for j in 0..3 { x[j] -= step * g[j] / (1.0 + gn); }
                    let nv = residual(&x, *perm, sign);
                    if nv > val { step *= 0.7; } else { val = nv; step *= 1.02; }
                    if step < 1e-11 { break; }
                }
                if val < best.0 { best = (val, x, pi, sign); }
            }
        }
    }
    let (val, x, pi, sign) = best;
    println!("# constrained 3-parameter model: residual {:.4e} at assignment {:?} sign {:+.0}", val, perms[pi], sign);
    println!("# rb={:.6} rd={:.6} rc={:.6}", x[0], x[1], x[2]);
    let (w2r, w2i) = ((-TAU / 3.0).cos(), (-TAU / 3.0).sin());
    let b = (x[0] * w2r, x[0] * w2i);
    let d = (x[1] * w2r, x[1] * w2i);
    let c = (x[2], 0.0);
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
