//! ES-01 Primordial potential: spectral dimension of three graph families.
//!
//! The estimator must recover d_s = 1 on a ring and d_s = 2 on a torus before
//! its value on an Erdos-Renyi graph means anything.

use fluid_universe::esoteric::primordial_potential::{eigenvalues, spectral_dimension, Graph};

fn main() {
    let n = 256;
    let graphs = [
        ("ring", Graph::ring(n)),
        ("torus", Graph::torus(n)),
        ("erdos_p005", Graph::erdos(n, 0.05, 20261209)),
    ];
    let mut s_values = Vec::new();
    let mut s = 0.05f64;
    while s <= 200.0 {
        s_values.push(s);
        s *= 1.6;
    }
    println!("# ES-01 primordial potential N={n}");
    for (name, g) in graphs {
        let ev = eigenvalues(g.laplacian());
        let d = spectral_dimension(&ev, &s_values);
        let mid: Vec<f64> = d.iter().skip(3).take(6).cloned().collect();
        let mean_mid = mid.iter().sum::<f64>() / mid.len() as f64;
        for (si, di) in s_values.iter().zip(d.iter()) {
            println!("experiment=ES-01 version=1 graph={name} N={n} s={si:.4} d_s={di:.4}");
        }
        println!(
            "chi2_kind=spectral_dimension graph={name} N={n} d_s_mid={mean_mid:.4} "
        );
    }
}