//! D8: flatness of the present universe and the tuning it requires.

use fluid_universe::flatness::Cosmos;

fn main() {
    let base = Cosmos { omega_m: 0.3, omega_r: 9.0e-5, omega_k: 1e-4, omega_l: 0.7 };
    println!("# D8 flatness Om=0.3 Or=9e-5 OL=0.7");
    for &(a, name) in &[(1e-6f64, "radiation"), (1e-2, "matter"), (10.0, "lambda")] {
        println!(
            "experiment=D8 version=1 era={name} a={a:e} omega_minus_one={:.6e} slope={:.4}",
            base.omega_minus_one(a).abs(),
            base.slope(a)
        );
    }
    // Tuning: normalise |Omega-1| = 1% today, then ask what it was at a = 1e-30.
    let ok = base.omega_k_for(0.01, 1.0);
    let tuned = Cosmos { omega_k: ok, ..base };
    println!(
        "experiment=D8 version=2 omega_k_today_for_1pct={ok:.6e} deviation_today={:.6e} deviation_at_a1e-30={:.6e}",
        tuned.omega_minus_one(1.0).abs(),
        tuned.omega_minus_one(1e-30).abs()
    );
    // Where the deviation stops growing: the Lambda-dominated turn-around.
    let mut a_turn = 1.0;
    for k in 0..200 {
        let a = 10f64.powf(-6.0 + 9.0 * k as f64 / 199.0);
        if tuned.slope(a) < 0.0 && a_turn <= 1.0 {
            a_turn = a;
        }
    }
    println!("experiment=D8 version=3 turn_around_a={a_turn:.4}");
    println!(
        "chi2_kind=flatness tuning_at_1e-30={:.3e} slope_matter={:.4} slope_lambda={:.4}",
        tuned.omega_minus_one(1e-30).abs(),
        base.slope(1e-2),
        base.slope(10.0)
    );
}