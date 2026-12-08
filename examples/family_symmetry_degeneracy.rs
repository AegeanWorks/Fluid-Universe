//! Is the six-parameter family embedding unique, or a family?
//!
//! The optimiser found several distinct parameter sets fitting the six
//! observables with the same mode assignment. This example interpolates
//! between two of them and checks whether the interpolation also fits: a
//! continuously degenerate embedding would mean the data do not fix the
//! couplings at all.

use std::f64::consts::TAU;

const TARGET_RHO2: [f64; 3] = [1.0, 5.0 / 4.0, 5.0 / 3.0];
const TARGET_DELTA: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn residual(x: &[f64], perm: [usize; 3], sign: f64) -> f64 {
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
    let s1 = [-0.3728_f64, -0.6866, 0.8158, 0.1386, -0.2762, -0.5144];
    let s2 = [-0.6108_f64, -1.1249, 0.7473, -0.0035, -0.6542, -0.8330];
    for sign in [1.0_f64, -1.0] {
        println!("# sign {:+.0}: residual s1={:.2e} s2={:.2e}",
            sign, residual(&s1, [0, 1, 2], sign), residual(&s2, [0, 1, 2], sign));
        let mut worst = 0.0_f64;
        for i in 0..=20 {
            let t = i as f64 / 20.0;
            let mut x = [0.0_f64; 6];
            for j in 0..6 { x[j] = (1.0 - t) * s1[j] + t * s2[j]; }
            worst = worst.max(residual(&x, [0, 1, 2], sign));
        }
        println!("  worst residual along the interpolation: {:.2e}", worst);
        let mut x = [0.0_f64; 6];
        for j in 0..6 { x[j] = 0.5 * (s1[j] + s2[j]); }
        let mut step = 0.01;
        let mut val = residual(&x, [0, 1, 2], sign);
        for _ in 0..20_000 {
            let mut g = [0.0_f64; 6];
            for j in 0..6 {
                let h = 1e-6;
                let mut xp = x;
                let mut xm = x;
                xp[j] += h;
                xm[j] -= h;
                g[j] = (residual(&xp, [0, 1, 2], sign) - residual(&xm, [0, 1, 2], sign)) / (2.0 * h);
            }
            let gn: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if gn < 1e-13 { break; }
            for j in 0..6 { x[j] -= step * g[j] / (1.0 + gn); }
            let nv = residual(&x, [0, 1, 2], sign);
            if nv > val { step *= 0.7; } else { val = nv; step *= 1.02; }
            if step < 1e-11 { break; }
        }
        println!("  midpoint re-optimised: residual {:.2e} at b=({:.4},{:.4})", val, x[0], x[1]);
    }
}
