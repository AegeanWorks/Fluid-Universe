//! Source comparison for Loginov, Eur. Phys. J. C73 (2013) 2293,
//! https://arxiv.org/abs/1109.2052. The paper uses noncanonical gauge
//! normalization and imposes a matching relation at M0=v; its eq. (22)
//! gives a running angle of 3/13 at that boundary. This alone does not
//! establish an RG fixed point or validate a different d=3 framework.
//!
//! The running angle in eq. (22) and the on-shell angle defined by the mass
//! ratio in eq. (25) are distinct quantities. With the paper's stated inputs,
//! they evaluate to approximately 0.2238 and 0.2229 respectively. Neither
//! should be directly compared with an MS-bar angle without matching schemes.

use crate::Check;

pub const M0: f64 = 246.2204;
pub const ALPHA0_INV: f64 = 127.726;
pub const FOUR_THIRTEEN: f64 = 3.0 / 13.0;

/// Loginov eq (28): M_W = M0 sqrt(13 pi alpha0 / 3), in GeV.
pub fn m_w_gev() -> f64 {
    let a0 = 1.0 / ALPHA0_INV;
    M0 * (13.0 * std::f64::consts::PI * a0 / 3.0).sqrt()
}

/// Loginov eq (22), the noncanonically normalized running angle at M_Z.
pub fn sin2_mz_loginov() -> f64 {
    let mu = 91.1876_f64;
    let alpha_inv = 127.937_f64;
    FOUR_THIRTEEN - 110.0/(39.0*std::f64::consts::PI) / alpha_inv * (M0/mu).ln()
}

/// On-shell angle from the paper's M_W formula and its M_Z input.
pub fn on_shell_sin2_mz() -> f64 {
    1.0 - (m_w_gev()/91.1876).powi(2)
}

/// Recorded input-derived M_Z angle; it is not the paper's on-shell angle.
pub fn observed_sin2_mz() -> f64 { 0.231453 }

pub fn checks() -> Vec<Check> {
    vec![
        Check::new("peer37.fixed_point", FOUR_THIRTEEN, "legacy ID: 3/13 matching boundary at M0, not shown to be an RG fixed point"),
        Check::new("peer37.mw", m_w_gev(), "Loginov eq(28) M_W (GeV, paper 80.3841)"),
        Check::new("peer37.eq22", sin2_mz_loginov(), "Loginov eq(22) running angle at MZ, noncanonical normalization"),
        Check::new("peer37.on_shell", on_shell_sin2_mz(), "Loginov on-shell mass-ratio angle using eq(28) and MZ input"),
        Check::new("peer37.fixed_vs_obs", FOUR_THIRTEEN/observed_sin2_mz() - 1.0,
                   "legacy cross-scale, cross-scheme comparison; not a prediction test"),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paper_running_angle_and_on_shell_angle_are_distinct() {
        let rows = checks();
        let boundary = rows.iter().find(|row| row.id == "peer37.fixed_point").unwrap();
        assert!(boundary.detail.contains("boundary"), "{}", boundary.detail);
        let running = rows.iter().find(|row| row.id == "peer37.eq22").unwrap();
        let on_shell = rows.iter().find(|row| row.id == "peer37.on_shell").unwrap();
        assert!((running.value - 0.223798696925).abs() < 1e-11);
        assert!((on_shell.value - 0.222913878402).abs() < 1e-11);
        assert!((running.value - on_shell.value).abs() > 5e-4);
    }

    #[test]
    fn loginov_mw_formula_reproduced() {
        assert!((m_w_gev() - 80.3841).abs() < 1e-3, "M_W = {}", m_w_gev());
    }

    #[test]
    fn loginov_eq22_reproduced() {
        // Preserve the historical broad bound; the distinct angle test above
        // checks the actual equation and on-shell values separately.
        assert!((sin2_mz_loginov() - 0.2229).abs() < 2e-3,
                "eq22 = {}", sin2_mz_loginov());
    }

    #[test]
    fn three_thirteenths_matches_recorded_within_half_percent() {
        assert!((FOUR_THIRTEEN/observed_sin2_mz() - 1.0).abs() < 0.005);
    }
}
