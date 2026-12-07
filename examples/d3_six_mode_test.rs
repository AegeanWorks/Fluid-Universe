//! Can a Z3/6-mode operator with fewer parameters than data points derive the
//! three Koide quotients (and the lepton phase)?
//!
//! Model: two orbitals per site (six modes) with the Z3-invariant Hamiltonian
//!   H = (P e^{i phi} + P^dag e^{-i phi}) (x) I_2 + r sigma_z,
//! eigenvalues 2 cos(2 pi k/3 + phi) +- r, and mass matrix H^2 (masses = lambda^2).
//! A sector is a 3-multiset of the six masses.
//!
//! Parameter counting for the simplest case phi = 0: one coupling r against
//! three Q values, so the model is overdetermined by two. A general
//! Z3-invariant two-orbital Hamiltonian has 12 real parameters (4 on-site,
//! 8 hopping); the three Q values impose three conditions, leaving a
//! nine-parameter family, so matching the values would not be evidence.
//!
//! This example scans both cases and also tests the lepton phase: tune r so
//! that some triple has Q = 2/3 exactly, then read off the phase it predicts.

use std::f64::consts::PI;

fn q3(m: [f64; 3]) -> f64 {
    let s: f64 = m.iter().sum();
    let r: f64 = m.iter().map(|v| v.sqrt()).sum();
    s / (r * r)
}

fn koide_phase(mut m: [f64; 3]) -> (f64, f64) {
    m.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let x: Vec<f64> = m.iter().map(|v| v.sqrt()).collect();
    let mean = (x[0] + x[1] + x[2]) / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in x.iter().enumerate() {
        let th = -2.0 * PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let rho2 = (re * re + im * im) / 2.0 / (mean * mean);
    let mut d = im.atan2(re);
    while d > PI / 3.0 { d -= 2.0 * PI / 3.0; }
    while d <= -PI / 3.0 { d += 2.0 * PI / 3.0; }
    (rho2, d.abs())
}

fn spectrum(phi: f64, r: f64) -> [f64; 6] {
    let mut lam = [0.0_f64; 6];
    for k in 0..3 {
        let c = 2.0 * (2.0 * PI * k as f64 / 3.0 + phi).cos();
        lam[2 * k] = c + r;
        lam[2 * k + 1] = c - r;
    }
    lam
}

fn scan(phi_max: f64, phi_steps: usize, r_steps: usize) -> (f64, f64, [f64; 3], f64) {
    let targets = [2.0 / 3.0, 3.0 / 4.0, 8.0 / 9.0];
    let mut best = (0.0_f64, 0.0_f64, [9.0_f64; 3], 9.0_f64);
    for ip in 0..=phi_steps {
        let phi = phi_max * ip as f64 / phi_steps as f64;
        for ir in 0..=r_steps {
            let r = 0.01 * ir as f64;
            let lam = spectrum(phi, r);
            let m: [f64; 6] = [lam[0] * lam[0], lam[1] * lam[1], lam[2] * lam[2],
                               lam[3] * lam[3], lam[4] * lam[4], lam[5] * lam[5]];
            let mut devs = [9.0_f64; 3];
            for i in 0..6 {
                for j in i..6 {
                    for k in j..6 {
                        let q = q3([m[i], m[j], m[k]]);
                        for (t, target) in targets.iter().enumerate() {
                            let d = (q / target - 1.0).abs();
                            if d < devs[t] { devs[t] = d; }
                        }
                    }
                }
            }
            let mx = devs.iter().cloned().fold(0.0_f64, f64::max);
            if mx < best.3 {
                best = (phi, r, devs, mx);
            }
        }
    }
    best
}

fn main() {
    let (phi, r, devs, mx) = scan(2.0 * PI / 3.0, 300, 300);
    println!("# two parameters (flux phi, splitting r)");
    println!("best phi={phi:.5} r={r:.2}");
    println!("devs vs 2/3, 3/4, 8/9: {:.2e} {:.2e} {:.2e} (max {:.2e})", devs[0], devs[1], devs[2], mx);
    let (_, r1, devs1, mx1) = scan(0.0, 1, 400);
    println!("# one parameter (r only)");
    println!("best r={r1:.2}");
    println!("devs vs 2/3, 3/4, 8/9: {:.2e} {:.2e} {:.2e} (max {:.2e})", devs1[0], devs1[1], devs1[2], mx1);
    // Lepton phase test: tune r so some triple has Q = 2/3, then read delta.
    let mut best = (9.0_f64, 0.0_f64, 0.0_f64);
    for ir in 0..=200_000 {
        let r = ir as f64 * 1.0e-5;
        let lam = spectrum(0.0, r);
        let m: [f64; 6] = [lam[0] * lam[0], lam[1] * lam[1], lam[2] * lam[2],
                           lam[3] * lam[3], lam[4] * lam[4], lam[5] * lam[5]];
        for i in 0..6 {
            for j in i..6 {
                for k in j..6 {
                    let t = [m[i], m[j], m[k]];
                    let q = q3(t);
                    if (q - 2.0 / 3.0).abs() < 2.0e-6 {
                        let (rho2, delta) = koide_phase(t);
                        if (rho2 - 1.0).abs() < 0.1 {
                            let err = (delta - 2.0 / 9.0).abs();
                            if err < best.0 {
                                best = (err, r, delta);
                            }
                        }
                    }
                }
            }
        }
    }
    println!("# lepton phase (Q fixed to 2/3 by tuning r)");
    println!(
        "best delta={:.6} vs 2/9={:.6} error={:.2e} (at r={:.5})",
        best.2, 2.0 / 9.0, best.0, best.1
    );
    println!(
        "lepton Q precision ~1e-5; best two-parameter Q miss {:.1e} is {:.0}x that",
        devs[0], devs[0] / 1.0e-5
    );
}
