//! ES-05 Dependent origination: community persistence against three nulls.
//!
//! Entities are label-propagation communities, matched between samples by
//! Jaccard overlap >= 0.5. The model (preferential rewiring) is only
//! interesting if communities persist longer than under random rewiring and
//! less trivially than in a static graph.

use fluid_universe::esoteric::dependent_origination::{community_ages, Mode};

fn stats(mut v: Vec<usize>) -> (f64, usize, usize, f64) {
    v.sort_unstable();
    let n = v.len();
    let mean = v.iter().sum::<usize>() as f64 / n as f64;
    let p50 = v[n / 2];
    let p90 = v[(n * 9) / 10];
    let long = v.iter().filter(|x| **x >= 5).count() as f64 / n as f64;
    (mean, p50, p90, long)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(512);
    let steps = 5000;
    let sample = 20;
    let modes = [
        ("static", Mode::Static),
        ("random", Mode::Random),
        ("swap", Mode::Swap),
        ("preferential", Mode::Preferential),
    ];
    println!("# ES-05 dependent origination N={n} steps={steps} sample={sample}");
    for (name, mode) in modes {
        let (mean, p50, p90, long) = stats(community_ages(n, steps, sample, mode, 20261209));
        println!(
            "experiment=ES-05 version=1 mode={name} N={n} steps={steps} sample={sample} mean_age={mean:.2} p50={p50} p90={p90} frac_age_ge_5={long:.4}"
        );
    }
}