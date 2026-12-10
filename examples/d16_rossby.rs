//! D16: Rossby wave dispersion on a beta-plane.

use fluid_universe::rossby::{rossby_frequency, Rossby};
use std::f64::consts::PI;

fn main() {
    let (n, length, beta) = (64usize, 2.0 * PI, 1.0);
    println!("# D16 Rossby waves N={n} beta={beta}");
    for &(mi, mj) in &[(2usize, 1usize), (1, 1), (3, 2)] {
        let mut m = Rossby::new(n, length, beta);
        m.single_mode(mi, mj);
        let (r0, i0) = m.mode_amplitude(mi, mj);
        // Short enough that |omega t| < pi: at t = 8 the phase of the (2,1) mode
        // is -3.2 rad, wraps, and loses its sign (measured +0.385 instead of -0.4).
        let t = 2.0;
        m.run(t, 0.01);
        let (r1, i1) = m.mode_amplitude(mi, mj);
        let mut dphi = i1.atan2(r1) - i0.atan2(r0);
        while dphi > PI { dphi -= 2.0 * PI; }
        while dphi <= -PI { dphi += 2.0 * PI; }
        let measured = dphi / t;
        let exact = rossby_frequency(beta, m.kx(mi), m.kx(mj));
        println!(
            "experiment=D16 version=1 kx={} ky={} omega_measured={measured:.6} omega_exact={exact:.6}",
            m.kx(mi),
            m.kx(mj)
        );
    }
    println!("chi2_kind=rossby_dispersion beta={beta}");
}