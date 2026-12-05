//! Partial two-loop lepton flavor insertion, not a complete two-loop SM flow.
//! Luo and Xiao, hep-ph/0207271, Eqs. 5, 8 and 9; lambda/2 * (H^dagger H)^2.
use std::f64::consts::PI;

type State = [f64; 9]; // e, mu, tau, top, bottom, g1, g2, g3, lambda
const LOOP: f64 = 1.0 / (16.0 * PI * PI);

fn physical_beta(s: State, insertion: f64) -> State {
    let [e, mu, tau, top, bottom, g1, g2, g3, lambda] = s;
    let trace = e*e + mu*mu + tau*tau + 3.0*(top*top + bottom*bottom);
    let fourth = e.powi(4) + mu.powi(4) + tau.powi(4) + 3.0*(top.powi(4) + bottom.powi(4));
    let lepton_common = trace - 2.25*(g1*g1 + g2*g2);
    let split_coefficient = -2.25*trace - 6.0*lambda + 387.0/80.0*g1*g1 + 135.0/16.0*g2*g2;
    let lepton = |y: f64| {
        let one = LOOP * y * (lepton_common + 1.5*y*y);
        let two = LOOP*LOOP * y * (1.5*y.powi(4) + split_coefficient*y*y);
        one + insertion * two
    };
    let higgs = 12.0*lambda*lambda - (1.8*g1*g1 + 9.0*g2*g2)*lambda
        + 0.27*g1.powi(4) + 0.9*g1*g1*g2*g2 + 2.25*g2.powi(4)
        + 4.0*trace*lambda - 4.0*fourth;
    [lepton(e), lepton(mu), lepton(tau),
     LOOP*top*(1.5*(top*top-bottom*bottom)+trace-8.0*g3*g3-2.25*g2*g2-0.85*g1*g1),
     LOOP*bottom*(1.5*(bottom*bottom-top*top)+trace-8.0*g3*g3-2.25*g2*g2-0.25*g1*g1),
     LOOP*4.1*g1.powi(3), LOOP*(-19.0/6.0)*g2.powi(3), LOOP*(-7.0)*g3.powi(3), LOOP*higgs]
}

fn derivative(state: State, insertion: f64, logarithmic: bool) -> State {
    let mut physical = state;
    if logarithmic { for value in physical.iter_mut().take(8) { *value = value.exp(); } }
    let mut out = physical_beta(physical, insertion);
    if logarithmic { for i in 0..8 { out[i] /= physical[i]; } }
    out
}

fn evolve(steps: usize, insertion: f64, logarithmic: bool, higgs_mass: f64) -> [f64; 3] {
    assert!(steps > 0 && steps <= 3200);
    let factor = 2.0_f64.sqrt()/246.0;
    let mut s: State = [factor*0.00048307, factor*0.101766, factor*1.72856,
        factor*168.26, factor*2.839, (5.0_f64/3.0).sqrt()*0.357254, 0.651, 1.2104,
        (higgs_mass/246.0).powi(2)];
    if logarithmic { for value in s.iter_mut().take(8) { *value = value.ln(); } }
    let h = (1e16_f64/91.1876).ln() / steps as f64;
    let shift = |x: State, k: State, h: f64| std::array::from_fn(|i| x[i] + h*k[i]);
    for _ in 0..steps {
        let a = derivative(s, insertion, logarithmic);
        let b = derivative(shift(s, a, h/2.0), insertion, logarithmic);
        let c = derivative(shift(s, b, h/2.0), insertion, logarithmic);
        let d = derivative(shift(s, c, h), insertion, logarithmic);
        s = std::array::from_fn(|i| s[i] + h*(a[i]+2.0*b[i]+2.0*c[i]+d[i])/6.0);
    }
    let y = if logarithmic { [s[0].exp(), s[1].exp(), s[2].exp()] } else { [s[0], s[1], s[2]] };
    assert!(y.iter().all(|v| v.is_finite() && *v > 0.0) && s[8].is_finite());
    y
}

fn q(y: [f64; 3]) -> f64 {
    y.iter().sum::<f64>() / y.iter().map(|v| v.sqrt()).sum::<f64>().powi(2)
}

struct Comparison {
    baseline_q_drift: f64,
    insertion_shift: f64,
    linear_log_error: f64,
    nonlinear_control: f64,
}

fn compare(steps: usize, higgs_mass: f64) -> Comparison {
    let factor = 2.0_f64.sqrt()/246.0;
    let initial = [factor*0.00048307, factor*0.101766, factor*1.72856];
    let base = evolve(steps, 0.0, false, higgs_mass);
    let insert = evolve(steps, 1.0, false, higgs_mass);
    let reverse = evolve(steps, -1.0, false, higgs_mass);
    let log_base = evolve(steps, 0.0, true, higgs_mass);
    let log_insert = evolve(steps, 1.0, true, higgs_mass);
    Comparison {
        baseline_q_drift: q(base) - q(initial),
        insertion_shift: q(insert) - q(base),
        linear_log_error: (q(base) - q(log_base)).abs().max((q(insert) - q(log_insert)).abs()),
        nonlinear_control: (q(insert) + q(reverse) - 2.0*q(base)).abs(),
    }
}

fn main() {
    for higgs_mass in [120.0, 125.25, 130.0] {
        let coarse = compare(800, higgs_mass);
        let fine = compare(1600, higgs_mass);
        assert!((fine.baseline_q_drift - 3.119505226135e-6).abs() < 1e-11);
        assert!((coarse.insertion_shift - fine.insertion_shift).abs() < 1e-11);
        assert!(fine.linear_log_error < 1e-11 && fine.nonlinear_control < 1e-12);
        println!("higgs_proxy={higgs_mass:.2} baseline_delta_q={:.15e} insertion_delta_q={:.15e} refinement={:.3e} linear_log_error={:.3e} nonlinear_control={:.3e}",
            fine.baseline_q_drift, fine.insertion_shift,
            (coarse.insertion_shift - fine.insertion_shift).abs(), fine.linear_log_error, fine.nonlinear_control);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insertion_has_audited_baseline_and_refines_in_two_state_representations() {
        let coarse = compare(800, 125.25);
        let fine = compare(1600, 125.25);
        assert!((fine.baseline_q_drift - 3.119505226135e-6).abs() < 1e-11);
        assert!((coarse.insertion_shift - fine.insertion_shift).abs() < 1e-11);
        assert!(fine.linear_log_error < 1e-11);
        assert!(fine.insertion_shift.abs() > 1e-12);
        assert!(fine.insertion_shift.abs() < 1e-5);
        assert!(fine.nonlinear_control < 1e-12);
        let low = compare(1600, 120.0).insertion_shift;
        let high = compare(1600, 130.0).insertion_shift;
        assert!((low-high).abs() > 1e-10);
    }

    #[test]
    fn two_loop_flavor_difference_matches_source_coefficients() {
        let s: State = [0.2, 0.6, 1.1, 0.8, 0.1, 0.46, 0.65, 1.2, 0.26];
        let with = physical_beta(s, 1.0);
        let without = physical_beta(s, 0.0);
        let observed = (with[0]-without[0])/s[0] - (with[1]-without[1])/s[1];
        let trace = s[0]*s[0] + s[1]*s[1] + s[2]*s[2] + 3.0*(s[3]*s[3]+s[4]*s[4]);
        let bracket = 1.5*(s[0]*s[0]+s[1]*s[1]) - 2.25*trace - 6.0*s[8]
            + 387.0/80.0*s[5]*s[5] + 135.0/16.0*s[6]*s[6];
        let expected = LOOP*LOOP*(s[0]*s[0]-s[1]*s[1])*bracket;
        assert!((observed - expected).abs() < 1e-17);
    }
}
