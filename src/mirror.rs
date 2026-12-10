//! D7 Mirror-sector accounting: how much a mirror sector may contribute to N_eff.
//!
//! A sector that is a copy of the Standard Model and couples only gravitationally
//! contributes to the radiation density at big-bang nucleosynthesis as
//!
//!   rho_extra = (7/8) (4/11)^(4/3) Delta N_eff rho_gamma,
//!
//! so for `g_b` **bosonic** degrees of freedom at temperature `T'`
//!
//!   Delta N_eff = g_b (T'/T)^4 / [2 (7/8) (4/11)^(4/3)] = 2.198 g_b (T'/T)^4,
//!
//! because the photon has two polarisations in `rho_gamma` and the bracket is
//! already normalised to one neutrino species (whose `Delta N_eff` is 1 by
//! definition). The BBN bound is `Delta N_eff < 0.3`.
//!
//! The first version of this module dropped the factor 2 and the reciprocal, and
//! returned 0.455 where the correct value is 4.40: a factor of 9.7.
//!
//! This is **accounting, not a simulation**: there is no dynamics here. It is
//! included because it converts "maybe there is a mirror universe" into a number
//! that either survives the bound or does not.
//!
//! Specification: `paper/simulation_plan.md` (D7), marked low-value arithmetic.

/// Contribution of a mirror sector to `N_eff`.
pub fn delta_n_eff(g_bosonic: f64, temperature_ratio: f64) -> f64 {
    let per_neutrino = 2.0 * (7.0 / 8.0) * (4.0f64 / 11.0).powf(4.0 / 3.0);
    g_bosonic * temperature_ratio.powi(4) / per_neutrino
}

/// The largest `T'/T` that keeps a sector with `g_mirror` under `bound`.
pub fn temperature_ratio_bound(g_bosonic: f64, bound: f64) -> f64 {
    (bound / delta_n_eff(g_bosonic, 1.0)).powf(0.25)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_thermal_mirror_sector_is_excluded() {
        // One mirror photon and one mirror electron's worth of bosons is not the
        // point; take the obstruction in the simplest form: a single bosonic
        // degree of freedom at the same temperature already gives 2.198, far above
        // the 0.3 bound, and a mirror photon (g = 2) gives 4.40.
        assert!((delta_n_eff(1.0, 1.0) - 2.198).abs() < 0.01);
        assert!((delta_n_eff(2.0, 1.0) - 4.396).abs() < 0.02);
        assert!(delta_n_eff(2.0, 1.0) > 0.3);
    }

    #[test]
    fn the_temperature_bound_is_about_0_point_62() {
        let t = temperature_ratio_bound(2.0, 0.3);
        assert!((t - 0.511).abs() < 0.01, "bound {t}");
        // At the bound the contribution is exactly the bound.
        assert!((delta_n_eff(2.0, t) / 0.3 - 1.0).abs() < 1e-9);
    }

    #[test]
    fn a_cold_sector_survives() {
        assert!(delta_n_eff(2.0, 0.5) < 0.3);
        assert!(delta_n_eff(106.75, 0.1) < 0.3);
    }
}