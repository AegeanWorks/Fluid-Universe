//! ES-19 "The refused cosmology": can an inside observer reconstruct the origin?
//!
//! Source: Rgveda 10.129 (*Nasadiya*), which ends by declining to say how the
//! world began ("who really knows?"). The mathematical translation tested here is
//! the reconstruction bound of a gradient flow: an observer who knows the present
//! to precision `eps` and integrates backwards recovers an earlier state with
//! error `eps * A * exp(lambda T)`.
//!
//! The result is a **failure recorded**, not a confirmation. The exponential law
//! holds at fixed grid, but its rate falls with resolution while the short-time
//! amplification does not, so the horizon `T* = ln(1/eps)/lambda` grows as
//! `N^2.72` and diverges in the continuum. The refusal is therefore a
//! discretisation artefact in this model, and the item is classified
//! *illustrative only*. This reproduces the earlier Z3 lesson: an apparent law
//! that weakens as the grid refines was not a law.
//!
//! Specification: `paper/esoteric_results.md` (ES-19).

use fluid_universe::esoteric::refused_cosmology::{amplitude_at, error_at, rate_at, DT};

fn main() {
    let eps = 1e-6;
    println!("# ES-19 reconstruction bound, mu=20, dt=5e-4, precision 1e-6");
    println!("# grid  m(T=0.02)   m(T=0.16)   lambda   A      T*(1e-6)");
    let mut lams = Vec::new();
    let mut ns = Vec::new();
    for &n in &[24usize, 32, 40, 48] {
        let short = 40usize;
        let long = 320usize;
        let m1 = error_at(n, short, eps);
        let m2 = error_at(n, long, eps);
        let lambda = rate_at(n, short, long, eps);
        let amp = amplitude_at(n, long, eps, lambda);
        let t_star = long as f64 * DT + (1.0 / m2).ln() / lambda;
        println!("n={n} m_short={m1:.4e} m_long={m2:.4e} lambda={lambda:.3} A={amp:.3} T_star={t_star:.3}");
        lams.push(lambda.ln());
        ns.push((n as f64).ln());
    }
    // Power law in the rate, and therefore in the horizon.
    let m = lams.len() as f64;
    let (sx, sy) = (ns.iter().sum::<f64>(), lams.iter().sum::<f64>());
    let (sxx, sxy) = (
        ns.iter().map(|x| x * x).sum::<f64>(),
        ns.iter().zip(lams.iter()).map(|(x, y)| x * y).sum::<f64>(),
    );
    let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
    println!("# lambda ~ N^{slope:.3}  =>  T* ~ N^{:.3}", -slope);
    println!("# conclusion: the horizon diverges with resolution, so the");
    println!("# reconstruction refusal is a discretisation artefact here (illustrative only).");
}