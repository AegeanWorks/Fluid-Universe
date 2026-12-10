//! D14: Rayleigh-Taylor growth rate against gamma = sqrt(A g k).

use fluid_universe::navier_stokes::{rt_growth, RayleighTaylor};
use std::f64::consts::PI;

fn measure(atwood: f64, g: f64, k: usize) -> f64 {
    let (n, length) = (128usize, 2.0 * PI);
    let mut f = RayleighTaylor::new(n, length, 1e-3, g, 1e-3);
    f.seed(atwood, 0.1);
    f.perturb(1e-4, k, 0.2);
    let dx = length / n as f64;
    let en = |w: &[f64]| w.iter().map(|x| x * x).sum::<f64>() * dx * dx;
    f.run(4.0, 0.01);
    let (mut ts, mut es) = (Vec::new(), Vec::new());
    for j in 0..8 {
        f.run(1.0, 0.01);
        ts.push((j + 1) as f64);
        es.push(en(&f.ns.omega).ln());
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
    println!("# D14 Rayleigh-Taylor N=128 g=1 k=1");
    for &a in &[0.05f64, 0.1, 0.2] {
        let g = measure(a, 1.0, 1);
        let want = rt_growth(a, 1.0, 1.0);
        println!(
            "experiment=D14 version=1 atwood={a} gamma_measured={g:.4} gamma_exact={want:.4} ratio={:.4}",
            g / want
        );
    }
    println!("chi2_kind=rayleigh_taylor analytic=sqrt(A g k)");
}