//! D22 charge quantisation: the Chern number is an integer.
//!
//! "Geometry generates the electromagnetic field" means the field is a
//! connection on a line bundle whose flux is a Chern number. Here that integer
//! is computed for the Qi-Wu-Zhang two-band model with no eigenstates at all -
//! as minus the degree of the map `k -> dhat(k)` onto the sphere - so the result
//! cannot inherit a gauge artefact, and it is shown to be stable under
//! refinement rather than merely rounded to an integer.

use fluid_universe::chern::{chern_number, degree, min_gap};

fn main() {
    println!("# D22 Chern number of the lower band (H = d.sigma, d = (sin kx, sin ky, m + cos kx + cos ky))");
    println!("# m     gap(n=64)   C(n=16) C(n=32) C(n=64) C(n=96)   degree(n=96)");
    for &m in &[-3.0f64, -2.5, -1.5, -1.0, -0.5, 0.5, 1.0, 1.5, 2.5] {
        println!(
            "m={m:>5} gap={:.4}  C={:>2} {:>2} {:>2} {:>2}  deg={:.6}",
            min_gap(m, 64),
            chern_number(m, 16),
            chern_number(m, 32),
            chern_number(m, 64),
            chern_number(m, 96),
            degree(m, 96)
        );
    }
    println!("# the degree converges to the integer, not just to its rounding:");
    for n in [8usize, 16, 32, 64] {
        println!("n={n} degree={:.6} (m=1)", degree(1.0, n));
    }
    println!("# gapless control: m = 0 closes the gap, so C is undefined there");
    println!("gap(m=0, n=64) = {:.3e}", min_gap(0.0, 64));
}