//! Discrete-charge flavon model: are the couplings powers of one VEV?
//!
//! Exact family fit: b = (-0.408176,-0.666138), c = (0.815769,-0.138611),
//! d = (-0.307391,-0.496381). If the couplings were Phi^q_i (charges q_i fixed
//! by a symmetry, so discrete and not tunable), the six numbers would follow
//! from two continuous parameters |Phi| and arg Phi. This example scans charges
//! q_i in [-5,5] and conjugation signs, fits the two parameters and reports the
//! best assignment.

use std::f64::consts::TAU;

type C = (f64, f64);

const COUPLINGS: [C; 3] = [
    (-0.408176, -0.666138),
    (0.815769, -0.138611),
    (-0.307391, -0.496381),
];

fn wrap(x: f64) -> f64 {
    let mut y = x.rem_euclid(TAU);
    if y > std::f64::consts::PI { y -= TAU; }
    y
}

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
    println!("# couplings: moduli {:?} phases {:?}", m, phi);
    let mut best = (f64::INFINITY, [0i32; 3], [0i32; 3], 0.0_f64, 0.0_f64);
    // charge range and conjugation signs
    let qmax = 5i32;
    let mut q = [-qmax; 3];
    while q[0] <= qmax {
        q[1] = -qmax;
        while q[1] <= qmax {
            q[2] = -qmax;
            while q[2] <= qmax {
                if q[0] == 0 || q[1] == 0 || q[2] == 0 {
                    q[2] += 1;
                    continue;
                }
                for signs in 0..8u32 {
                    let s = [
                        if signs & 1 == 0 { 1.0 } else { -1.0 },
                        if signs & 2 == 0 { 1.0 } else { -1.0 },
                        if signs & 4 == 0 { 1.0 } else { -1.0 },
                    ];
                    // fit ln r from q_i ln r = ln m_i
                    let num: f64 = (0..3).map(|i| q[i] as f64 * m[i].ln()).sum();
                    let den: f64 = (0..3).map(|i| (q[i] as f64).powi(2)).sum();
                    let lnr = num / den;
                    let r = lnr.exp();
                    // scan theta for the phase fit
                    let mut best_theta = (f64::INFINITY, 0.0_f64);
                    for it in 0..4000 {
                        let th = TAU * it as f64 / 4000.0;
                        let mut e = 0.0;
                        for i in 0..3 {
                            let d = wrap(s[i] * q[i] as f64 * th - phi[i]);
                            e += d * d;
                        }
                        if e < best_theta.0 { best_theta = (e, th); }
                    }
                    let mut res = 0.0;
                    for i in 0..3 {
                        let model = r.powi(q[i]);
                        res += ((model - m[i]) / m[i]).powi(2);
                    }
                    res += best_theta.0;
                    if res < best.0 {
                        best = (res, q, [
                            if s[0] > 0.0 { 1 } else { -1 },
                            if s[1] > 0.0 { 1 } else { -1 },
                            if s[2] > 0.0 { 1 } else { -1 },
                        ], r, best_theta.1);
                    }
                }
                q[2] += 1;
            }
            q[1] += 1;
        }
        q[0] += 1;
    }
    println!("# best charge assignment q={:?} signs={:?} |Phi|={:.6} arg={:.6} residual={:.4e}",
        best.1, best.2, best.3, best.4, best.0);
    let r = best.3;
    for i in 0..3 {
        let model_mod = r.powi(best.1[i]);
        let model_ph = best.2[i] as f64 * best.1[i] as f64 * best.4;
        println!("# coupling {} model |.|={:.6} arg={:+.6} vs data |.|={:.6} arg={:+.6}",
            i, model_mod, model_ph, m[i], phi[i]);
    }

    // Two flavons: b and d share Phi1 with charges (p, r) (the near-alignment
    // suggests it), c = Phi2^q fits with the second flavon for any q. The test
    // is whether Phi1 can satisfy both b and d exactly: four numbers from two
    // parameters.
    let mut best2 = (f64::INFINITY, 0i32, 0i32, 0.0_f64, 0.0_f64);
    for pch in -12..=12i32 {
        for rch in -12..=12i32 {
            if pch == 0 || rch == 0 || pch == rch { continue; }
            // moduli: minimise (p ln rho - ln|b|)^2 + (r ln rho - ln|d|)^2
            let num = pch as f64 * m[0].ln() + rch as f64 * m[2].ln();
            let den = (pch * pch + rch * rch) as f64;
            let lnrho = num / den;
            let rho = lnrho.exp();
            let mut e_mod = 0.0;
            for (q, mi) in [(pch, m[0]), (rch, m[2])] {
                let model = rho.powi(q);
                e_mod += ((model - mi) / mi).powi(2);
            }
            let mut best_th = (f64::INFINITY, 0.0_f64);
            for it in 0..8000 {
                let th = TAU * it as f64 / 8000.0;
                let e = wrap(pch as f64 * th - phi[0]).powi(2)
                    + wrap(rch as f64 * th - phi[2]).powi(2);
                if e < best_th.0 { best_th = (e, th); }
            }
            let res = e_mod + best_th.0;
            if res < best2.0 { best2 = (res, pch, rch, rho, best_th.1); }
        }
    }
    println!("# two-flavon b,d sharing: best charges p={} r={} |Phi1|={:.6} arg={:.6} residual={:.4e}",
        best2.1, best2.2, best2.3, best2.4, best2.0);
    for (q, mi, pi_) in [(best2.1, m[0], phi[0]), (best2.2, m[2], phi[2])] {
        let model_mod = best2.3.powi(q);
        let model_ph = q as f64 * best2.4;
        println!("# charge {} model |.|={:.6} arg={:+.6} vs data |.|={:.6} arg={:+.6}",
            q, model_mod, wrap(model_ph), mi, pi_);
    }
}
