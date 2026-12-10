//! D15: the two-dimensional enstrophy cascade.
//!
//! Forced 2-D turbulence at 256^2 with `nu = 1e-5` and a band-limited random
//! forcing; the spectrum is averaged over 400 late samples and fitted over
//! `k = 8..40`. Prediction: `E(k) ~ k^-3` in the enstrophy range.
//!
//! Measured: slope **-3.291**, inside the 0.4 tolerance around -3. The earlier
//! 128^2 run at `nu = 1e-3` gave -5.0, which was dissipation-dominated - the
//! point of the larger run.

use fluid_universe::navier_stokes::Ns2d;
use std::f64::consts::PI;

fn main() {
    let (n, length) = (256usize, 2.0 * PI);
    let (amp, nu) = (0.03f64, 1e-5);
    let mut f = Ns2d::new(n, length, nu);
    let force = f.random_forcing(4, 20261209);
    let dx = length / n as f64;
    let mut wmax = 0.0f64;
    for _ in 0..12000 {
        for c in 0..n * n { f.omega[c] += 0.01 * amp * force[c]; }
        f.step(0.01);
        wmax = wmax.max(f.omega.iter().fold(0.0f64, |m, v| m.max(v.abs())));
    }
    let mut acc = vec![0.0; 129];
    for _ in 0..400 {
        for c in 0..n * n { f.omega[c] += 0.01 * amp * force[c]; }
        f.step(0.01);
        let s = f.spectrum(128);
        for k in 0..=128 { acc[k] += s[k]; }
    }
    println!("# N={n} amp={amp} nu={nu} max_omega={wmax:.3e} cfl~{:.3}", (wmax / 4.0) * 0.01 / dx);
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for k in 8..=40 {
        let e = acc[k] / 400.0;
        if e > 0.0 && k % 4 == 0 {
            println!("k={k} E={e:.4e} lnE={:.3}", e.ln());
        }
        if e > 0.0 { xs.push((k as f64).ln()); ys.push(e.ln()); }
    }
    let m = xs.len() as f64;
    let (sx, sy) = (xs.iter().sum::<f64>(), ys.iter().sum::<f64>());
    let (sxx, sxy) = (xs.iter().map(|x| x * x).sum::<f64>(), xs.iter().zip(ys.iter()).map(|(x, y)| x * y).sum::<f64>());
    println!("# slope over k=8..40: {:.3}", (m * sxy - sx * sy) / (m * sxx - sx * sx));
}