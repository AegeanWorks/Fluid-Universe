//! D8 Flatness: how much tuning observed flatness requires.
//!
//! With matter, radiation, curvature and a cosmological constant,
//!   H^2 = H0^2 [ Om a^-3 + Or a^-4 + Ok a^-2 + OL ],
//!   Omega(a) - 1 = Ok a^-2 H0^2 / H^2,
//! so the deviation is closed-form and its local slope against `ln a` is exact:
//! `+2` in the radiation era, `+1` in the matter era, `-2` once Lambda dominates.
//! The interesting output is not the slope but the **tuning**: how small the
//! deviation had to be at `a = 1e-30` to be below 1% today.
//!
//! Specification: `paper/flatness_spec.md`.

/// A Friedmann model with four components.
pub struct Cosmos {
    pub omega_m: f64,
    pub omega_r: f64,
    pub omega_k: f64,
    pub omega_l: f64,
}

impl Cosmos {
    /// `H^2 / H0^2`.
    pub fn h2(&self, a: f64) -> f64 {
        self.omega_m / (a * a * a) + self.omega_r / (a * a * a * a)
            + self.omega_k / (a * a)
            + self.omega_l
    }

    /// `Omega(a) - 1`, signed.
    pub fn omega_minus_one(&self, a: f64) -> f64 {
        self.omega_k / (a * a * self.h2(a))
    }

    /// Local slope `d ln|Omega-1| / d ln a`, by central difference.
    pub fn slope(&self, a: f64) -> f64 {
        let h = 1e-4 * a;
        let up = self.omega_minus_one(a + h).abs();
        let dn = self.omega_minus_one(a - h).abs();
        (up / dn).ln() / ((a + h) / (a - h)).ln()
    }

    /// The curvature parameter that gives `|Omega-1| = target` at `a = a_now`.
    pub fn omega_k_for(&self, target: f64, a_now: f64) -> f64 {
        // |Ok| / (a^2 h2(a)) = target, with `Ok` appearing in `h2`; solve by
        // iteration, which converges because the curvature term is linear in Ok.
        let mut ok = target * a_now * a_now * self.h2(a_now);
        for _ in 0..50 {
            let mut probe = Cosmos { omega_k: ok, ..*self };
            let got = probe.omega_minus_one(a_now).abs();
            ok *= target / got.max(1e-300);
            probe.omega_k = ok;
        }
        ok
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcdm() -> Cosmos {
        Cosmos { omega_m: 0.3, omega_r: 9.0e-5, omega_k: 1e-4, omega_l: 0.7 }
    }

    #[test]
    fn the_deviation_grows_in_the_radiation_era() {
        let s = lcdm().slope(1e-6);
        assert!((s - 2.0).abs() < 0.05, "slope {s}");
    }

    #[test]
    fn the_deviation_grows_in_the_matter_era() {
        let s = lcdm().slope(1e-2);
        assert!((s - 1.0).abs() < 0.05, "slope {s}");
    }

    #[test]
    fn the_deviation_decays_in_the_lambda_era() {
        let s = lcdm().slope(10.0);
        assert!((s + 2.0).abs() < 0.05, "slope {s}");
    }

    #[test]
    fn the_tuning_is_exponential_in_the_scale_factor() {
        // Between the radiation era and matter-radiation equality the deviation
        // grows by ~a^2; normalising to 1% today must then be ~1e-60 at a=1e-30.
        let c = lcdm();
        let ok = c.omega_k_for(0.01, 1.0);
        let probe = Cosmos { omega_k: ok, ..c };
        let early = probe.omega_minus_one(1e-30).abs();
        assert!(
            (probe.omega_minus_one(1.0).abs() / 0.01 - 1.0).abs() < 0.05,
            "normalisation failed"
        );
        assert!(early < 1e-50, "early deviation {early:e}");
    }
}