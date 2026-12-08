//! Can a principled U(1)-breaking term put the vacua at the flavour phases?
//!
//! The model potential V0 = mu rho^2 (1 - cos 3 phi) has vacua at 0, +-2 pi/3.
//! The Koide phases are delta(n) = 2/9, 1/10, 2/39 for n = 1,2,3. Natural
//! mechanisms for a shift are:
//!
//!   F1  charge-n cosine:  V = (1 - cos 3phi) + b (1 - cos(n phi - psi))
//!   F2  linear tilt scaling with n:  V = (1 - cos 3phi) - c n cos phi
//!   F3  Z_(3m) potential:  V = 1 - cos(3 m phi), vacua 2 pi k/(3m)
//!   F4  phase-current term, linear in d(phi): a total derivative on a
//!       periodic box, so it cannot shift a uniform vacuum
//!
//! Parameter counts: F1 has two (b, psi), F2 one (c), F3 one integer (m), all
//! against three targets, so F2 and F3 are overdetermined and only F1 could in
//! principle fit. The vacua are found by gradient-descent dynamics from many
//! random starts, not by assuming them.

use std::f64::consts::TAU;

const TARGET: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];

fn dv(phi: f64, n: u32, b: f64, psi: f64) -> f64 {
    3.0 * (3.0 * phi).sin() + b * (n as f64) * ((n as f64) * phi - psi).sin()
}

fn dv_f2(phi: f64, n: u32, c: f64) -> f64 {
    3.0 * (3.0 * phi).sin() + c * (n as f64) * phi.sin()
}

fn vacua<F: Fn(f64) -> f64>(grad: F, eta: f64, starts: usize) -> Vec<f64> {
    let mut out: Vec<f64> = Vec::new();
    let mut state = 0x2545F4914F6CDD1D_u64;
    for _ in 0..starts {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let mut phi = ((state >> 11) as f64 / (1u64 << 53) as f64) * TAU;
        for _ in 0..20000 {
            phi -= eta * grad(phi);
        }
        phi = phi.rem_euclid(TAU);
        if !out.iter().any(|p| (p - phi).abs() < 1e-6) {
            out.push(phi);
        }
    }
    out.sort_by(|a, b| a.partial_cmp(b).unwrap());
    out
}

fn nearest(xs: &[f64], target: f64) -> f64 {
    let mut best = f64::INFINITY;
    for x in xs {
        for k in -1..=1 {
            let d = (x + k as f64 * TAU - target).abs();
            if d < best { best = d; }
        }
    }
    best
}

fn minima_grid_amp(n: u32, b: f64, psi: f64) -> Vec<f64> {
    // Same as minima_grid but the breaking term is weighted by the amplitude
    // rule rho^2(n) = 5/(6-n).
    let rho2 = match n { 1 => 1.0, 2 => 5.0 / 4.0, _ => 5.0 / 3.0 };
    let m = 1440usize;
    let vals: Vec<f64> = (0..=m).map(|k| TAU * k as f64 / m as f64).collect();
    let f: Vec<f64> = vals.iter().map(|p| (1.0 - (3.0 * p).cos()) + b * rho2 * (1.0 - (p - psi).cos())).collect();
    let mut out = Vec::new();
    for k in 1..m {
        if f[k] <= f[k - 1] && f[k] <= f[k + 1] { out.push(vals[k]); }
    }
    out
}

fn minima_grid(n: u32, b: f64, psi: f64) -> Vec<f64> {
    let m = 1440usize;
    let vals: Vec<f64> = (0..=m).map(|k| TAU * k as f64 / m as f64).collect();
    let f: Vec<f64> = vals.iter().map(|p| (1.0 - (3.0 * p).cos()) + b * (1.0 - ((n as f64) * p - psi).cos())).collect();
    let mut out = Vec::new();
    for k in 1..m {
        if f[k] <= f[k - 1] && f[k] <= f[k + 1] {
            out.push(vals[k]);
        }
    }
    out
}

fn main() {
    // F1: two parameters against three targets.
    let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64);
    let mut b = -20.0_f64;
    while b <= 20.0 {
        let mut psi = 0.0_f64;
        while psi < TAU {
            let mut worst = 0.0_f64;
            for n in 1..=3u32 {
                let vs = minima_grid(n, b, psi);
                worst = worst.max(nearest(&vs, TARGET[(n - 1) as usize]));
            }
            if worst < best.0 { best = (worst, b, psi); }
            psi += 0.05;
        }
        b += 0.1;
    }
    println!("# F1 charge-n cosine: best max deviation {:.4} at b={:.2} psi={:.3}", best.0, best.1, best.2);
    for n in 1..=3u32 {
        let vs = minima_grid(n, best.1, best.2);
        let g = |phi: f64| dv(phi, n, best.1, best.2);
        let dyn_vs = vacua(g, 0.02 / (1.0 + best.1.abs()), 8);
        println!("  n={n} grid_minima={:?} target={:.6} nearest_dev={:.4}", vs, TARGET[(n - 1) as usize], nearest(&vs, TARGET[(n - 1) as usize]));
        println!("      dynamics_reached={:?}", dyn_vs);
    }
    // F5: breaking term weighted by the amplitude rule rho^2(n).
    let mut best5 = (f64::INFINITY, 0.0_f64, 0.0_f64);
    let mut b5 = -20.0_f64;
    while b5 <= 20.0 {
        let mut psi5 = 0.0_f64;
        while psi5 < TAU {
            let mut worst = 0.0_f64;
            for n in 1..=3u32 {
                let vs = minima_grid_amp(n, b5, psi5);
                worst = worst.max(nearest(&vs, TARGET[(n - 1) as usize]));
            }
            if worst < best5.0 { best5 = (worst, b5, psi5); }
            psi5 += 0.05;
        }
        b5 += 0.1;
    }
    println!("# F5 amplitude-coupled breaking: best max deviation {:.4} at b={:.2} psi={:.3}", best5.0, best5.1, best5.2);
    // F2: one parameter against three targets.
    let mut best2 = (f64::INFINITY, 0.0_f64);
    let mut c = -6.0_f64;
    while c <= 6.0 {
        let mut worst = 0.0_f64;
        for n in 1..=3u32 {
            let g = |phi: f64| dv_f2(phi, n, c);
            let vs = vacua(g, 0.02 / (1.0 + c.abs()), 8);
            worst = worst.max(nearest(&vs, TARGET[(n - 1) as usize]));
        }
        if worst < best2.0 { best2 = (worst, c); }
        c += 0.1;
    }
    println!("# F2 tilt c*n: best max deviation {:.4} at c={:.2}", best2.0, best2.1);
    // F3: Z_(3m) vacua.
    println!("# F3 Z_(3m) vacua 2 pi k/(3m)");
    for m in 1..=8u32 {
        let vs: Vec<f64> = (0..(3 * m)).map(|k| TAU * k as f64 / (3 * m) as f64).collect();
        let devs: Vec<String> = (1..=3).map(|n| format!("{:.4}", nearest(&vs, TARGET[(n - 1) as usize]))).collect();
        println!("  m={m} deviations {}", devs.join(" "));
    }
    // Large-b limit: the charge-n cosine dominates and the vacua approach
    // (psi + 2 pi k)/n, so a single psi would need n*delta_n congruent for
    // n = 1,2,3.
    let residues = [2.0 / 9.0, 0.2, 2.0 / 13.0];
    println!("# large-|b| limit: n*delta_n = {:?}", residues);
    println!("  difference 2/9 - 1/5 = {:.6} (need a multiple of 2pi)", residues[0] - residues[1]);
    println!("  difference 1/5 - 2/13 = {:.6} (need a multiple of 2pi)", residues[1] - residues[2]);
    // F4: a term linear in d(phi) is a total derivative; its integral over a
    // period vanishes.
    let n = 32usize;
    let mut integral = 0.0;
    for i in 0..n {
        integral += ((i + 1) as f64 * TAU / n as f64).sin() - (i as f64 * TAU / n as f64).sin();
    }
    // Holonomy check: quantised phases are 2 pi p/q, so delta/(2 pi) must be
    // rational. Report the best p/q with q <= 50 for each phase.
    println!("# holonomy check: best p/q with q <= 50");
    for delta in TARGET {
        let x = delta / TAU;
        let mut best = (f64::INFINITY, 0i64, 1i64);
        for q in 1..=50i64 {
            let p = (x * q as f64).round() as i64;
            let e = (x - p as f64 / q as f64).abs();
            if e < best.0 { best = (e, p, q); }
        }
        println!("  delta={:.6} delta/(2pi)={:.6} best p/q={}/{} err={:.2e} angle_err={:.2e} rad",
            delta, x, best.1, best.2, best.0, best.0 * TAU);
    }
    println!("# F4 total derivative check: sum over one period = {:.3e} (zero)", integral);
}
