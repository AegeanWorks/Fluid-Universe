//! ES-12 seven-level emergence: a collective ascent with an edge correction.

use fluid_universe::esoteric::seven_level::{mean_field_order, threshold_mean_field, Ladder};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let layers: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(7);
    let (n, dt, time, seed) = (96usize, 0.025, 12.0, 20261209u64);
    let kc = threshold_mean_field();
    println!("# ES-12 seven-level emergence Kuramoto {layers} identical layers N={n} Kc={kc:.4}");

    for &k in &[2.0f64, 4.0] {
        let r = Ladder::new(3, n, k, 0.0, seed).coherent_start().settled_order(time, dt);
        let m: f64 = r.iter().sum::<f64>() / r.len() as f64;
        println!(
            "experiment=ES-12 version=1 K={k} r_measured={m:.6} r_mean_field={:.6}",
            mean_field_order(k)
        );
    }

    let isolated: f64 = {
        let r = Ladder::new(3, n, 0.5, 0.0, seed).settled_order(time, dt);
        r.iter().sum::<f64>() / r.len() as f64
    };
    let up = Ladder::new(layers, n, 0.5, 0.6, seed).settled_order(time, dt);
    let down = Ladder::new(layers, n, 0.5, -0.6, seed).settled_order(time, dt);
    println!(
        "experiment=ES-12 version=2 K=0.5 isolated_r={isolated:.6} chain_attractive={up:?}"
    );
    println!("experiment=ES-12 version=3 K=0.5 chain_repulsive={down:?}");

    let grid: Vec<f64> = (0..12).map(|i| 0.2 + 0.3 * i as f64).collect();
    let up_cross = fluid_universe::esoteric::seven_level::ascent(&grid, layers, 0.6, n, time, dt, seed);
    println!("experiment=ES-12 version=4 crossing_k_interior_lead={up_cross:?}");
    println!(
        "chi2_kind=kuramoto Kc={kc:.4} layers={layers} isolated_K05={isolated:.6} interior_K05={:.6} end_K05={:.6}",
        up[layers / 2], up[0]
    );
}