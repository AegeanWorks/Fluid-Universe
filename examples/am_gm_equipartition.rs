//! Equipartition test of the AM-GM amplitude form rho^2(n) = (n + 1/n)/2.
//!
//! Two conjugate isotypic directions (q, p) on the Z3 isotypic space of
//! dimension 6 (three copies of the 2-dimensional irrep). The normalisation is
//! q p = 1, parametrised exactly as q = e^s, p = e^{-s}, so the equipartition
//! amplitude is
//!   rho^2(s) = (q^2 + p^2)/2 = cosh(2s).
//! The example minimises rho^2 over s numerically, then imposes the sector
//! constraint q/p = n (n slots of the six constrained), which fixes
//! s = (1/2) ln n and hence rho^2 = (n + 1/n)/2. The same configuration has
//! relative angle theta = atan(p/q) = atan(1/n), compared with the Koide
//! phases 2/9, 1/10, 2/39.

const TARGET_PHASE: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
const MEASURED_RHO2: [f64; 3] = [0.9999937, 1.2441948, 1.6627080];

fn rho2(s: f64) -> f64 {
    // (e^{2s} + e^{-2s})/2
    (2.0 * s).cosh()
}

fn minimise(starts: usize) -> (f64, f64) {
    // Golden-section search on [-10, 10]; rho^2 is even and convex here, so the
    // minimiser is s = 0 for every n. Random starts are used to seed the
    // bracketing intervals and confirm the same minimum.
    let mut state = 0x243F6A8885A308D3_u64;
    let mut best = (f64::INFINITY, 0.0_f64);
    for _ in 0..starts {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        // Bracket [lo - 2.5, lo + 2.5] with lo drawn from [-2.5, 2.5], so every
        // bracket contains the minimum at s = 0.
        let lo = -2.5 + 5.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
        let hi = lo + 2.5;
        let lo = lo - 2.5;
        let (mut a, mut b) = (lo, hi);
        let phi = 0.6180339887498949_f64;
        let mut c = b - phi * (b - a);
        let mut d = a + phi * (b - a);
        for _ in 0..200 {
            if rho2(c) < rho2(d) { b = d; } else { a = c; }
            c = b - phi * (b - a);
            d = a + phi * (b - a);
        }
        let s = 0.5 * (a + b);
        if rho2(s) < best.0 { best = (rho2(s), s); }
    }
    best
}

fn main() {
    let (min_val, min_s) = minimise(8);
    println!("# unconstrained minimisation: rho^2_min={min_val:.6} at s={min_s:+.2e} (all n)");
    println!("# n  rho^2_constrained  (n+1/n)/2  5/(6-n)  measured   theta=atan(1/n)  Koide_phase");
    for n in 1..=3usize {
        let nf = n as f64;
        let s = 0.5 * nf.ln();
        let constrained = rho2(s);
        let theta = (1.0 / nf).atan();
        println!(
            "{n}  {constrained:.6}          {:.6}   {:.6}  {:.4}   {theta:.6}        {:.6}",
            constrained,
            5.0 / (6.0 - nf),
            MEASURED_RHO2[n - 1],
            TARGET_PHASE[n - 1]
        );
    }
    println!("# the AM-GM values are the constrained values at q/p = n, not minima:");
    println!("# the unconstrained minimum is {min_val:.6} for every n, so the sector index is an input.");
}
