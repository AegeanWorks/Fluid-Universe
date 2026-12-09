//! ES-01 Primordial potential: spectral dimension of three graph families.
//!
//! The estimator must recover d_s = 1 on a ring and d_s = 2 on a torus before
//! its value on an Erdos-Renyi graph means anything.

use fluid_universe::esoteric::primordial_potential::{eigenvalues, spectral_dimension, Graph};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(256);
    let ensembles: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(0);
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
    if ensembles > 0 {
        // Ensemble spread: is the Erdos value a property of the family?
        let mut vals = Vec::new();
        for e in 0..ensembles {
            let g = Graph::erdos(n, 0.05, 20261209u64.wrapping_add(101 * e as u64));
            let ev = eigenvalues(g.laplacian());
            let d = spectral_dimension(&ev, &s_values);
            let mid: Vec<f64> = d.iter().skip(3).take(6).cloned().collect();
            vals.push(mid.iter().sum::<f64>() / mid.len() as f64);
        }
        let mean = vals.iter().sum::<f64>() / vals.len() as f64;
        let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / vals.len() as f64;
        let lo = vals.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        println!(
            "chi2_kind=ensemble graph=erdos_p005 N={n} runs={ensembles} mean={mean:.4} sd={:.4} min={lo:.4} max={hi:.4}",
            var.sqrt()
        );
    }
}