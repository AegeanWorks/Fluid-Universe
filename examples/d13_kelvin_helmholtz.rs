//! D13: Kelvin-Helmholtz growth rate against gamma = k DeltaU / 2.

use fluid_universe::navier_stokes::{kh_growth, Ns2d};
use std::f64::consts::PI;

fn measure(delta: f64, m: usize) -> f64 {
    let (n, length) = (128usize, 2.0 * PI);
    let du = 1.0;
    let mut f = Ns2d::new(n, length, 0.0);
    f.shear_layers(du, delta);
    let base = f.omega.clone();
    f.perturb(1e-4, m, delta);
    let dx = length / n as f64;
    let ep = |w: &[f64], b: &[f64]| {
        w.iter().zip(b.iter()).map(|(a, c)| (a - c) * (a - c)).sum::<f64>() * dx * dx
    };
    let (mut ts, mut es) = (Vec::new(), Vec::new());
    for k in 0..8 {
        f.run(1.0, 0.01);
        ts.push((k + 1) as f64);
        es.push(ep(&f.omega, &base).ln());
    }
    let mt = ts.iter().sum::<f64>() / ts.len() as f64;
    let me = es.iter().sum::<f64>() / es.len() as f64;
    let (mut num, mut den) = (0.0, 0.0);
    for (t, e) in ts.iter().zip(es.iter()) {
        num += (t - mt) * (e - me);
        den += (t - mt) * (t - mt);
    }
    0.5 * num / den
}

fn main() {
    println!("# D13 Kelvin-Helmholtz N=128 DeltaU=1");
    for &(delta, m) in &[(0.2f64, 1usize), (0.1, 1), (0.2, 2)] {
        let g = measure(delta, m);
        let k = m as f64;
        let want = kh_growth(1.0, k);
        println!(
            "experiment=D13 version=1 delta={delta} k={k} kdelta={:.2} gamma_measured={g:.4} gamma_exact={want:.4} ratio={:.4}",
            delta * k,
            g / want
        );
    }
    println!("chi2_kind=kelvin_helmholtz analytic=k*DeltaU/2");
}