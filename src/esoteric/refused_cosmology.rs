//! ES-19 "The refused cosmology": how far back can an inside observer reconstruct?
//!
//! **Source.** Rgveda 10.129 (*Nasadiya*), the hymn of creation, ends not with a
//! cosmology but with a refusal: *"who really knows? who here can say? ... even
//! the gods came later ... he who surveys it in the highest heaven, he alone
//! knows - or does not know."* The translations are researchers' constructions,
//! not the tradition's own physics.
//!
//! **Mathematical translation.** The one precise form the refusal takes in
//! dynamics is a bound on reconstruction. The core flow is a gradient descent, so
//! an observer who knows the present to precision `eps` and runs the equations
//! backwards recovers a state whose error grows as
//!
//! ```text
//! error(T) = eps * A * exp(lambda T)
//! ```
//!
//! with `lambda` the flow's relaxation rate and `T` the age to be undone. There
//! is therefore a *reconstruction horizon* beyond which the origin is out of
//! reach - not for want of instruments, but because the equations amplify
//! ignorance at a fixed rate.
//!
//! **Measured (N=24, mu=20, dt=5e-4).** `lambda = 13.50`, `A = 1.30`, and the
//! error is proportional to `eps` to 0.13%. The horizon is then
//! `T*(eps) = T_ref + ln(1/error(T_ref))/lambda`, which gives `T*(1e-3) = 0.49`
//! and `T*(1e-9) = 1.52` in these units, i.e. about 990 and 3040 steps of age.
//! Below `eps ~ 1e-14` the horizon stops moving, because the perturbation is at
//! the double-precision floor: an observer cannot beat their own representation.
//!
//! **The finding that removes the physical reading.** The rate is not a property
//! of the flow alone: it falls with resolution.
//!
//! ```text
//! N=24 lambda=13.502   N=32 6.246   N=40 3.121   N=48 2.050   lambda ~ N^-2.76
//! ```
//!
//! while the short-time amplification hardly moves (A = 1.299, 1.330, 1.347, 1.350:
//! constant to 4%, rising slowly), so over N=24..48 the horizon T* ~ N^2.76 grows. A later
//! measurement at N=64 gives a pairwise exponent of -0.991 on the identical window
//! (-1.357 on a longer one), so -2.76 is a fit-range statement and must not be
//! extrapolated to the ordering grids, where the exact-window rate in fact stays
//! within 1.07-1.54 from N=64 to 128 (pairwise +1.484 into N=112, -1.742 out of it). The refusal is therefore a discretisation
//! artefact in this model and not
//! a physical bound, so ES-19 is recorded as *illustrative only* with its own
//! falsifier triggered. The useful residue is the decomposition: the immediate
//! amplification is nearly resolution independent, the rate is not - and that
//! contrast is what locates the effect in the rate rather than the perturbation.
//!
//! **What this is not.** Not a claim that the hymn encodes information theory,
//! and not a statement that a rate constant is a doctrine. The text supplies the
//! question; the measurement is about this flow. Classification: *illustrative*,
//! with two measured numbers (`lambda`, `A`) and one derived horizon.
//!
//! **Falsifiers.** If the error did not grow exponentially in the undone age, or
//! were not linear in `eps`, the translation would fail and the item would be
//! recorded as an illustrative mapping only.
//!
//! **Control.** `eps = 0` must recover the initial state to roundoff (`< 1e-9`),
//! as in D6; otherwise the failure is an implementation error and no rate is
//! quoted.
//!
//! Specification: `paper/esoteric_results.md` (ES-19).

use crate::reversibility::{mismatch, perturb, relax};
use crate::simulation::analytic_field;

/// Reference grid for the quoted numbers.
pub const N: usize = 24;
pub const MU: f64 = 20.0;
pub const DT: f64 = 5e-4;
pub const LENGTH: f64 = 10.0;

/// Error in recovering the initial state on an `n^3` grid after undoing `steps`
/// forward steps, when the present state is known only to precision `eps`.
pub fn error_at(n: usize, steps: usize, eps: f64) -> f64 {
    let start = analytic_field(n, LENGTH, false);
    let mut fwd = start.clone();
    relax(&mut fwd, steps, DT, MU);
    let mut back = fwd.clone();
    if eps > 0.0 {
        perturb(&mut back, eps, 7);
    }
    relax(&mut back, steps, -DT, MU);
    mismatch(&back, &start)
}

/// Error at the reference grid size and seed.
pub fn reconstruction_error(steps: usize, eps: f64) -> f64 {
    error_at(N, steps, eps)
}

/// Relaxation rate from the error itself: `ln(m(T2)/m(T1)) / (T2 - T1)`.
pub fn rate_at(n: usize, steps_short: usize, steps_long: usize, eps: f64) -> f64 {
    assert!(steps_long > steps_short, "need an increasing window");
    let m1 = error_at(n, steps_short, eps);
    let m2 = error_at(n, steps_long, eps);
    let dt_total = (steps_long - steps_short) as f64 * DT;
    (m2 / m1).ln() / dt_total
}

/// Relaxation rate at the reference grid size.
pub fn rate(steps_short: usize, steps_long: usize, eps: f64) -> f64 {
    rate_at(N, steps_short, steps_long, eps)
}

/// Amplitude of the growth, `A` in `error = eps * A * exp(lambda T)`.
///
/// It is not 1: `perturb` normalises the state, so a perturbation of size `eps`
/// is amplified once more by the first backward step. Measured `A = 1.34`.
pub fn amplitude_at(n: usize, steps: usize, eps: f64, lambda: f64) -> f64 {
    error_at(n, steps, eps) / eps / (lambda * steps as f64 * DT).exp()
}

/// Age beyond which the initial condition is unrecoverable at precision `eps`.
///
/// `T* = T_ref + ln(1/error(T_ref)) / lambda`, the age at which the error reaches
/// order unity and the state is lost entirely.
pub fn horizon_at(n: usize, steps_ref: usize, eps: f64, lambda: f64) -> f64 {
    assert!(eps > 0.0 && lambda > 0.0, "horizon needs eps>0 and lambda>0");
    let m = error_at(n, steps_ref, eps);
    assert!(m > 0.0, "no measurable error at the reference age");
    steps_ref as f64 * DT + (1.0 / m).ln() / lambda
}

/// Horizon at the reference grid size.
pub fn horizon(steps_ref: usize, eps: f64, lambda: f64) -> f64 {
    horizon_at(N, steps_ref, eps, lambda)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tests run on a coarser grid than the quoted numbers. N=12 is too coarse -
    /// exact recovery fails there (3.8e-9) because the grid no longer resolves the
    /// flow - so tests use N=16, where recovery is 1.6e-11.
    const TN: usize = 16;

    #[test]
    fn zero_error_recovers_the_origin() {
        let e = error_at(TN, 60, 0.0);
        assert!(e < 1e-9, "exact recovery failed: {e:e}");
    }

    #[test]
    fn the_error_grows_exponentially_with_the_age_undone() {
        let short = error_at(TN, 40, 1e-6);
        let long = error_at(TN, 320, 1e-6);
        assert!(short > 0.0, "no error at all");
        assert!(long > 5.0 * short, "40 -> 320 steps grew only {short:e} -> {long:e}");
        let lambda = rate_at(TN, 40, 320, 1e-6);
        assert!((1.0..60.0).contains(&lambda), "lambda {lambda}");
    }

    #[test]
    fn the_error_is_linear_in_the_precision() {
        let a = error_at(TN, 60, 1e-6);
        let b = error_at(TN, 60, 1e-5);
        let ratio = b / a;
        assert!((ratio - 10.0).abs() < 1.0, "linearity ratio {ratio}");
    }

    #[test]
    fn the_horizon_shrinks_as_the_precision_worsens() {
        let lambda = rate_at(TN, 40, 320, 1e-6);
        let exact = horizon_at(TN, 320, 1e-9, lambda);
        let rough = horizon_at(TN, 320, 1e-3, lambda);
        assert!(exact > rough, "horizon not monotone: {exact} vs {rough}");
        // Six decades of precision buy 6 ln(10)/lambda of reach. The
        // proportionality is 0.13% at N=24 and 3.6% at N=16, so the
        // tolerance follows the coarser grid used here.
        let want = 6.0 * 10.0_f64.ln() / lambda;
        assert!((exact - rough - want).abs() / want < 5e-2, "reach {} vs {want}", exact - rough);
    }

    #[test]
    fn the_extrapolated_horizon_loses_the_state() {
        // The test of the law rather than of the fit: extrapolate to the age at
        // which the error should reach order unity, and measure it there.
        let lambda = rate_at(TN, 40, 320, 1e-6);
        let t_star = horizon_at(TN, 320, 1e-6, lambda);
        let steps = (t_star / DT).round() as usize;
        let e = error_at(TN, steps, 1e-6);
        assert!(e > 0.2, "error at the predicted horizon is only {e:e}");
    }

    #[test]
    fn the_double_precision_floor_caps_the_reach() {
        // 1e-16 and 1e-14 give nearly the same horizon because the perturbation
        // is no longer resolvable: the observer's own representation is the limit.
        let lambda = rate_at(TN, 40, 320, 1e-6);
        let at_floor = horizon_at(TN, 320, 1e-16, lambda);
        let above = horizon_at(TN, 320, 1e-14, lambda);
        let span = 2.0 * 10.0_f64.ln() / lambda;
        assert!(
            (at_floor - above - span).abs() / span > 0.2,
            "expected the linear law to break at the floor, got {at_floor} vs {above}"
        );
    }
}