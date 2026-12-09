//! ES-04 Vessel fragmentation: percolation, the analytic curve and repair.

use fluid_universe::esoteric::vessel_fragmentation::{scan, Network, Rng};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(4000);
    let c: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(4.0);
    let pts = scan(n, c, 10, 20261209);
    println!("# ES-04 vessel fragmentation ER N={n} c={c}");
    for (f, measured, analytic) in &pts {
        println!(
            "experiment=ES-04 version=1 f={f:.2} measured_giant={measured:.6} analytic_giant={analytic:.6}"
        );
    }
    let (mut worst, mut at) = (0.0f64, 0.0f64);
    for (f, measured, analytic) in &pts {
        let d = (measured - analytic).abs();
        if d > worst { worst = d; at = *f; }
    }
    println!("chi2_kind=percolation worst_abs_diff={worst:.6} at_f={at:.2}");

    // Repair: break half the edges, then put them back.
    let mut net = Network::erdos(n, c, 99);
    let total = net.edges.len();
    let mut r = Rng::new(1234);
    let mut order: Vec<usize> = (0..total).collect();
    for i in (1..total).rev() {
        let j = r.below(i + 1);
        order.swap(i, j);
    }
    let before = net.giant_fraction();
    let cut = (total as f64 * 0.8) as usize;
    for k in order.iter().take(cut) { net.remove(*k); }
    let broken = net.giant_fraction();
    for k in order.iter().take(cut) { net.add(*k); }
    let repaired = net.giant_fraction();
    println!(
        "repair before={before:.6} broken={broken:.6} repaired={repaired:.6} restored={}",
        (repaired - before).abs() < 1e-9
    );
}