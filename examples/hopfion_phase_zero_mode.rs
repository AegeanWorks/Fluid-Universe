//! Is the Z3 order phase a flat direction?
//!
//! The flow keeps the complex Z3 order parameter phase-locked at zero, but the
//! analytic seed is real, so that could simply inherit the seed. If a global
//! rotation of the transverse components (a, b) -> (a cos p - b sin p,
//! a sin p + b cos p) leaves the pure-FN energy unchanged, the phase is an
//! exact symmetry direction: the dynamics cannot select 2/9 or any other value.
//!
//! Usage: hopfion_phase_zero_mode

use fluid_universe::simulation::{analytic_field, energy_terms, normalize_field, Field3};

const N: usize = 64;
const LENGTH: f64 = 10.0;

fn rotate(field: &Field3, phi: f64) -> Field3 {
    let mut out = field.clone();
    let (s, c) = phi.sin_cos();
    for v in out.data.iter_mut() {
        let (a, b) = (v[0], v[1]);
        v[0] = c * a - s * b;
        v[1] = s * a + c * b;
    }
    normalize_field(&mut out);
    out
}

fn main() {
    let mut field = analytic_field(N, LENGTH, false);
    normalize_field(&mut field);
    let base0 = energy_terms(&field, 0.0, 1.0, 1.0);
    let base20 = energy_terms(&field, 20.0, 1.0, 1.0);
    println!("# phi  E(mu=0)  delta  E(mu=20)  delta");
    for phi in [0.1_f64, 2.0 / 9.0, 0.7853981633974483, 1.5707963267948966] {
        let f = rotate(&field, phi);
        let e0 = energy_terms(&f, 0.0, 1.0, 1.0);
        let e20 = energy_terms(&f, 20.0, 1.0, 1.0);
        println!(
            "{phi:.6} {:.10e} {:+.3e} {:.10e} {:+.3e}",
            e0.total,
            e0.total - base0.total,
            e20.total,
            e20.total - base20.total
        );
    }
    println!("base mu=0 {:.10e}  base mu=20 {:.10e}", base0.total, base20.total);
}
