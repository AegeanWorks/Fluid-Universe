//! Cross-sector model 5: natural reductions to a single shared coupling.
//!
//! The six-parameter family operator (A and B both circulants) fits all six
//! observables. This example tests whether natural reductions still fit:
//!   A. b = d
//!   B. c = d
//!   C. b = c
//!   D. b = c = d   (a single shared complex coupling)
//! A fit at D would be maximally predictive: two real parameters against six
//! observables.

use std::f64::consts::TAU;

const TARGET_RHO2: [f64; 3] = [1.0, 5.0 / 4.0, 5.0 / 3.0];
const TARGET_DELTA: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn params(x: &[f64], pattern: usize) -> ((f64, f64), (f64, f64), (f64, f64)) {
    // returns (b, c, d)
    match pattern {
        0 => ((x[0], x[1]), (x[2], x[3]), (x[0], x[1])), // b = d
        1 => ((x[0], x[1]), (x[2], x[3]), (x[2], x[3])), // c = d
        2 => ((x[0], x[1]), (x[0], x[1]), (x[2], x[3])), // b = c
        _ => ((x[0], x[1]), (x[0], x[1]), (x[0], x[1])), // b = c = d
    }
}

fn nparams(pattern: usize) -> usize {
    if pattern == 3 { 2 } else { 4 }
}

fn residual(x: &[f64], pattern: usize, perm: [usize; 3], sign: f64) -> f64 {
    let (b, c, d) = params(x, pattern);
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
    let names = ["b = d", "c = d", "b = c", "b = c = d"];
    let mut state = 0xDEADBEEFCAFEBABE_u64;
    for pattern in 0..4usize {
        let np = nparams(pattern);
        let mut best = (f64::INFINITY, vec![0.0_f64; np], 0usize, 1.0_f64);
        for (pi, perm) in perms.iter().enumerate() {
            for sign in [1.0_f64, -1.0] {
                for _ in 0..40 {
                    let mut x = vec![0.0_f64; np];
                    for j in 0..np {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                        x[j] = -2.0 + 4.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
                    }
                    let mut val = residual(&x, pattern, *perm, sign);
                    let mut step = 0.05;
                    for _ in 0..40_000 {
                        let mut g = vec![0.0_f64; np];
                        for j in 0..np {
                            let h = 1e-6;
                            let mut xp = x.clone();
                            let mut xm = x.clone();
                            xp[j] += h;
                            xm[j] -= h;
                            g[j] = (residual(&xp, pattern, *perm, sign) - residual(&xm, pattern, *perm, sign)) / (2.0 * h);
                        }
                        let gn: f64 = g.iter().map(|v| v * v).sum::<f64>().sqrt();
                        if gn < 1e-13 { break; }
                        for j in 0..np { x[j] -= step * g[j] / (1.0 + gn); }
                        let nv = residual(&x, pattern, *perm, sign);
                        if nv > val { step *= 0.7; } else { val = nv; step *= 1.02; }
                        if step < 1e-11 { break; }
                    }
                    if val < best.0 { best = (val, x.clone(), pi, sign); }
                }
            }
        }
        let (val, x, pi, sign) = best;
        let (b, c, d) = params(&x, pattern);
        println!("# {:<9} params={np} residual={:.3e} assignment={:?} sign={:+.0}", names[pattern], val, perms[pi], sign);
        println!("   b={:?} c={:?} d={:?}", b, c, d);
        let mut worst_rho = 0.0_f64;
        let mut worst_del = 0.0_f64;
        for k in 0..3 {
            let ang = TAU * k as f64 / 3.0;
            let (ca, sa) = (ang.cos(), ang.sin());
            let ak = (1.0 + ca * b.0 - sa * b.1, ca * b.1 + sa * b.0);
            let ck = (c.0 + ca * d.0 - sa * d.1, c.1 + ca * d.1 + sa * d.0);
            let a2 = ak.0 * ak.0 + ak.1 * ak.1;
            let c2 = ck.0 * ck.0 + ck.1 * ck.1;
            let rho2 = 2.0 * c2 / a2;
            let delta = sign * (ck.1.atan2(ck.0) - ak.1.atan2(ak.0));
            worst_rho = worst_rho.max((rho2 / TARGET_RHO2[perms[pi][k]] - 1.0).abs());
            worst_del = worst_del.max((delta - TARGET_DELTA[perms[pi][k]]).abs());
        }
        println!("   worst amplitude error {:.3e}, worst phase error {:.3e} rad", worst_rho, worst_del);
    }
}
