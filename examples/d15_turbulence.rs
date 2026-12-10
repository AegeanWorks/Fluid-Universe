//! D15: the two-dimensional enstrophy cascade.
//!
//! Forced 2-D turbulence at 256^2 with `nu = 1e-5` and a band-limited random
//! forcing; the spectrum is averaged over 400 late samples and fitted over
//! `k = 8..40`. Prediction: `E(k) ~ k^-3` in the enstrophy range.
//!
//! Measured at `amp = 0.03` after 12000 spin-up steps: slope **-3.291**, inside
//! the 0.4 tolerance around -3. The earlier 128^2 run at `nu = 1e-3` gave -5.0,
//! which was dissipation-dominated - the point of the larger run.
//!
//! **The spin-up trap, measured.** Comparing amplitudes at equal *step counts*
//! is invalid: at `amp = 0.015` the flow has only reached `max_omega = 1.57`
//! after 12000 steps (against 2.59 at `amp = 0.03`), and the fitted slope is
//! -3.82. Running the same amplitude on gives
//!
//! ```text
//! spin-up 12000  slope -3.824  max_omega 1.568
//! spin-up 24000  slope -3.246  max_omega 2.277
//! spin-up 36000  slope -3.316  max_omega 2.794
//! spin-up 48000  slope -3.516  max_omega 2.711
//! ```
//!
//! so at matched vorticity the slope agrees with the `amp = 0.03` value, and the
//! apparent amplitude dependence was a transient. The slope's statistical
//! scatter at fixed vorticity is about +/-0.2, so quote `-3.3 +/- 0.2`.
//!
//! Usage: d15_turbulence [amp] [spinup_steps]   (default 0.03 12000)
//!
//! Specification: `paper/fluid_mechanics_spec.md`.

use fluid_universe::navier_stokes::Ns2d;
use std::f64::consts::PI;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let amp: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(0.03);
    let spinup: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(12000);
    let (n, length) = (256usize, 2.0 * PI);
    let nu = 1e-5;
    let mut f = Ns2d::new(n, length, nu);
    let force = f.random_forcing(4, 20261209);
    for _ in 0..spinup {
        for c in 0..n * n { f.omega[c] += 0.01 * amp * force[c]; }
        f.step(0.01);
    }
    let mut acc = vec![0.0; 129];
    for _ in 0..400 {
        for c in 0..n * n { f.omega[c] += 0.01 * amp * force[c]; }
        f.step(0.01);
        let s = f.spectrum(128);
        for k in 0..=128 { acc[k] += s[k]; }
    }
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for k in 8..=40 {
        let e = acc[k] / 400.0;
        if e > 0.0 { xs.push((k as f64).ln()); ys.push(e.ln()); }
    }
    let m = xs.len() as f64;
    let (sx, sy) = (xs.iter().sum::<f64>(), ys.iter().sum::<f64>());
    let (sxx, sxy) = (xs.iter().map(|x| x * x).sum::<f64>(), xs.iter().zip(ys.iter()).map(|(x, y)| x * y).sum::<f64>());
    let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
    let wmax = f.omega.iter().fold(0.0f64, |mx, v| mx.max(v.abs()));
    println!("experiment=D15 version=2 amp={amp} spinup={spinup} slope={slope:.3} max_omega={wmax:.3e}");
    println!("prediction=-3 tolerance=0.4 within_tolerance={}", (slope + 3.0).abs() <= 0.4);
}
