//! ES-08 Light and darkness: the Nagumo front speed against its analytic value.
//!
//! The bistable equation has two stable phases and a travelling front whose
//! speed is c = (1 - 2a) sqrt(D/2). The linear null cannot propagate.

use fluid_universe::esoteric::light_darkness::measure_speed;

fn main() {
    let dx: f64 = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(0.1);
    let length = 100.0;
    let n = (length / dx) as usize;
    let dt = 0.2 * dx * dx;
    let d = 1.0;
    let a = 0.25;
    let steps = (10.0 / dt) as usize;
    let measured = measure_speed(n, dx, dt, steps, d, a, true);
    let analytic = (1.0 - 2.0 * a) * (d / 2.0).sqrt();
    let null = measure_speed(n, dx, dt, steps, d, a, false);
    println!("# ES-08 light/darkness Nagumo N={n} dx={dx} dt={dt} D={d} a={a}");
    println!(
        "experiment=ES-08 version=1 measured_speed={measured:.6} analytic_speed={analytic:.6} relative_error={:.4}%",
        (measured - analytic) / analytic * 100.0
    );
    println!("experiment=ES-08 version=1 linear_null_speed={null:.6}");
    println!(
        "chi2_kind=front_speed measured={measured:.6} analytic={analytic:.6} null={null:.6}"
    );
}