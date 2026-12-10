//! D23: does the Z3 ordering survive transport? Shears, done exactly.
//!
//! Two interpolation schemes failed the neutrality control (advection alone must
//! not change any statistic of the field): linear drifted Z3 by 0.033 and cubic by
//! 0.012, because both are diffusions. This driver uses the shear `u = (gamma y, 0, 0)`,
//! whose advection is exactly a per-line phase factor in x-Fourier space - unitary,
//! interpolation-free - so the control can finally be met.
//!
//!   relax  | gradient flow only            (claim-15 baseline)
//!   shear  | exact transport only          (control: must be flat)
//!   both   | Strang-split shear and relaxation
//!
//! Usage: d23_advection [arm]      arm one of relax, shear, both (default: all)

use fluid_universe::advection::advect_shear;
use fluid_universe::reversibility::step;
use fluid_universe::simulation::{analytic_field, hopf_charge_spectral, normalize_field, z3_order, Field3};

const N: usize = 64;
const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5e-4;
/// Shear rate: at the top of the box the displacement is gamma * (L/2) * t, i.e.
/// 30 length units (three box crossings) over t = 3.
const GAMMA: f64 = 2.0;
const T_TOTAL: f64 = 3.0;

fn metrics(label: &str, t: f64, f: &Field3) {
    println!(
        "arm={label} t={t:.1} z3={:.6} H={:.6}",
        z3_order(f),
        hopf_charge_spectral(f)
    );
}

fn run(label: &str, do_relax: bool, do_shear: bool, only: &Option<String>) {
    if let Some(want) = only {
        if want != label {
            return;
        }
    }
    let steps = (T_TOTAL / DT) as usize;
    let report_every = (0.5 / DT) as usize;
    let mut f = analytic_field(N, LENGTH, false);
    normalize_field(&mut f);
    metrics(label, 0.0, &f);
    for s in 1..=steps {
        if do_relax && do_shear {
            step(&mut f, 0.5 * DT, MU);
            advect_shear(&mut f, DT, GAMMA);
            step(&mut f, 0.5 * DT, MU);
        } else if do_relax {
            step(&mut f, DT, MU);
        } else {
            advect_shear(&mut f, DT, GAMMA);
        }
        if s % report_every == 0 {
            metrics(label, s as f64 * DT, &f);
        }
    }
    println!("final arm={label} z3={:.6}", z3_order(&f));
}

fn main() {
    let only = std::env::args().nth(1);
    run("relax", true, false, &only);
    run("shear", false, true, &only);
    run("both", true, true, &only);
}