//! D20: walking droplets - the threshold between resting and walking.

use fluid_universe::walker::Walker;

fn speed_at(impact: f64) -> f64 {
    let mut w = Walker::new(128, 40.0);
    w.impact = impact;
    w.x = [20.05, 20.02];
    w.run(40.0, 0.01);
    w.speed()
}

fn main() {
    println!("# D20 walking droplet, threshold scan");
    for &impact in &[0.02f64, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0] {
        let s = speed_at(impact);
        println!(
            "experiment=D20 version=1 impact={impact} speed={s:.6} walks={}",
            s > 0.05
        );
    }
    // Bisect the threshold between rest and walking.
    let (mut lo, mut hi) = (0.02f64, 0.05f64);
    for _ in 0..10 {
        let mid = 0.5 * (lo + hi);
        if speed_at(mid) > 0.05 { hi = mid; } else { lo = mid; }
    }
    println!(
        "experiment=D20 version=2 threshold_impact={hi:.5} speed_below={:.6} speed_above={:.6}",
        speed_at(lo),
        speed_at(hi * 1.05)
    );
    println!("chi2_kind=walker_threshold threshold={hi:.5}");
}