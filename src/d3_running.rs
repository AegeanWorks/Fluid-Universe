//! Crossing of an input-calibrated one-loop gauge curve with sin^2(theta)=3/13.
//!
//! The recorded couplings and slopes determine the entire curve. Its 3/13
//! crossing happens near the W mass, but the calculation supplies no relation
//! identifying that crossing with the W mass. The nonzero local slope also
//! means it is not a fixed point of this one-loop flow. Evaluating the same
//! input-calibrated curve at M_Z is not an independent prediction of the
//! weak angle, nor does its difference from a reference identify the cause.

use crate::Check;

pub const A1: f64 = -0.05193;
pub const B1: f64 = 4.9354;
pub const A2: f64 = 0.04011;
pub const B2: f64 = 2.1786;
pub const M_W: f64 = 80.379;
pub const M_Z: f64 = 91.1876;
pub const TARGET: f64 = 3.0/13.0;
pub const PDG_MSBAR: f64 = 0.23122;

pub fn sin2_at(mu: f64) -> f64 {
    let t=mu.ln();
    let g1sq=1.0/(B1+A1*t); let g2sq=1.0/(B2+A2*t);
    (3.0/5.0*g1sq)/(g2sq+3.0/5.0*g1sq)
}

/// mu where the recorded curve crosses 3/13, found by bisection.
pub fn crossing_scale() -> f64 {
    let (mut lo,mut hi)=(10.0_f64,200.0_f64);
    for _ in 0..200 {
        let mid=(lo+hi)/2.0;
        if sin2_at(mid)>TARGET { hi=mid; } else { lo=mid; }
    }
    (lo+hi)/2.0
}

/// Derivative of the recorded curve with respect to ln(mu).
pub fn log_scale_slope(mu: f64) -> f64 {
    let t = mu.ln();
    let denominator = B1 + A1*t + (3.0/5.0)*(B2 + A2*t);
    (3.0/5.0)*(A2*B1 - A1*B2)/(denominator*denominator)
}

pub fn checks() -> Vec<Check> {
    vec![
        Check::new("d3run.mu_star", crossing_scale(), "input-calibrated scale where sin2=3/13 (GeV)"),
        Check::new("d3run.mu_over_mw", crossing_scale()/M_W, "crossing/W mass comparison; not a W-mass prediction"),
        Check::new("d3run.sin2_mz", sin2_at(M_Z), "sin2(MZ) from input-calibrated gauge curve"),
        Check::new("d3run.vs_pdg", sin2_at(M_Z)/PDG_MSBAR - 1.0,
                   "input-calibrated curve vs PDG MS-bar (~+0.001)"),
        Check::new("d3run.crossing_slope", log_scale_slope(crossing_scale()),
                   "nonzero d(sin2)/d ln(mu) at the 3/13 crossing"),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_is_not_an_rg_fixed_point_or_an_independent_prediction() {
        let scale = crossing_scale();
        let h = 1e-3_f64;
        let slope = (sin2_at(scale*h.exp()) - sin2_at(scale*(-h).exp()))/(2.0*h);
        assert!(slope.abs() > 1e-5, "slope={slope}");
        assert!((slope-log_scale_slope(scale)).abs() < 1e-10);
        let checks = checks();
        let mz = checks.iter().find(|row| row.id == "d3run.sin2_mz").unwrap();
        assert!(mz.detail.contains("input-calibrated"), "{}", mz.detail);
    }

    #[test]
    fn crossing_is_near_w_mass() {
        let mu=crossing_scale();
        assert!((mu/M_W-1.0).abs()<0.02, "mu*={mu}");
    }

    #[test]
    fn running_does_not_reproduce_pdg_msbar() {
        // This compares two inputs; it does not identify the source of their difference.
        let err=(sin2_at(M_Z)/PDG_MSBAR-1.0).abs();
        assert!(err>5e-4 && err<2e-3, "err={err}");
    }
}
