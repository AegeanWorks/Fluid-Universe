//! Independent log-state reconstruction of the truncated lepton running.
//! Uses SU(5)-normalized hypercharge and diagonal top/bottom Yukawas.

use std::f64::consts::{PI, TAU};

fn derivative(logs: [f64; 8]) -> [f64; 8] {
    let [e, m, t, top, bottom, g1, g2, g3] = logs.map(f64::exp);
    let trace = e*e + m*m + t*t + 3.0*(top*top + bottom*bottom);
    let gauge = 9.0/4.0*(g1*g1 + g2*g2);
    let unit = 1.0/(16.0*PI*PI);
    [
        (1.5*e*e + trace - gauge)*unit,
        (1.5*m*m + trace - gauge)*unit,
        (1.5*t*t + trace - gauge)*unit,
        (1.5*(top*top-bottom*bottom)+trace-8.0*g3*g3-2.25*g2*g2-0.85*g1*g1)*unit,
        (1.5*(bottom*bottom-top*top)+trace-8.0*g3*g3-2.25*g2*g2-0.25*g1*g1)*unit,
        4.1*g1*g1*unit, (-19.0/6.0)*g2*g2*unit, -7.0*g3*g3*unit,
    ]
}

fn observables(logs: [f64; 8]) -> (f64, f64, f64) {
    let masses = [logs[0].exp(), logs[1].exp(), logs[2].exp()];
    let sum = masses.iter().map(|m| m.sqrt()).sum::<f64>();
    let q = masses.iter().sum::<f64>() / (sum*sum);
    let roots = masses.map(f64::sqrt);
    let re = roots[0] - (roots[1] + roots[2])/2.0;
    let im = 3.0_f64.sqrt()*(roots[2] - roots[1])/2.0;
    let phase = im.atan2(re).rem_euclid(TAU).rem_euclid(TAU/3.0);
    (q, ((3.0*q-1.0)/2.0).sqrt(), phase)
}

fn integrate(steps: usize, mut visit: impl FnMut([f64; 8])) -> [[f64; 8]; 2] {
    assert!(steps > 0 && steps <= 3200);
    let scale = 2.0_f64.sqrt()/246.0;
    let mut state = [scale*0.00048307, scale*0.101766, scale*1.72856,
        scale*168.26, scale*2.839, (5.0_f64/3.0).sqrt()*0.357254, 0.651, 1.2104].map(f64::ln);
    let initial = state;
    visit(state);
    let h = (1e16_f64/91.1876).ln()/steps as f64;
    for _ in 0..steps {
        let k1 = derivative(state);
        let k2 = derivative(std::array::from_fn(|i| state[i]+h*k1[i]/2.0));
        let k3 = derivative(std::array::from_fn(|i| state[i]+h*k2[i]/2.0));
        let k4 = derivative(std::array::from_fn(|i| state[i]+h*k3[i]));
        state = std::array::from_fn(|i| state[i]+h*(k1[i]+2.0*k2[i]+2.0*k3[i]+k4[i])/6.0);
        visit(state);
    }
    [initial, state]
}

/// Return initial and final (Q, r, phase) using bounded RK4 log-state integration.
pub(crate) fn trajectory(steps: usize) -> [(f64, f64, f64); 2] {
    integrate(steps, |_| {}).map(observables)
}

/// Return positive lepton Yukawas at each bounded integration step, including endpoints.
#[allow(dead_code, reason = "used by the standalone sign-branch diagnostic")]
pub(crate) fn sample_leptons(steps: usize) -> Vec<[f64; 3]> {
    let mut samples = Vec::with_capacity(steps.saturating_add(1).min(3201));
    integrate(steps, |state| samples.push([state[0].exp(), state[1].exp(), state[2].exp()]));
    samples
}
