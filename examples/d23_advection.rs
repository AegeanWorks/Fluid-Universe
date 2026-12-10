//! D23: does the Z3 ordering survive transport?
//!
//! Three arms, identical seed, grid, step and relaxation:
//!
//!   relax   | gradient flow only          (the claim-15 baseline)
//!   advect  | transport only              (control: must leave Z3 alone)
//!   both    | Strang-split transport and relaxation
//!
//! Transport uses cubic Catmull-Rom interpolation: the linear scheme's diffusion
//! (D ~ 2.72 in box units) failed the neutrality control, and this arm re-tests it.
//!
//! The velocity is an exactly divergence-free Taylor-Green field, so the advect
//! arm is pure permutation of the field: any change in Z3 there is interpolation
//! diffusion and is the floor against which the combined arm is read.
//!
//! Specification: `paper/simulation_plan.md` (D23).

use fluid_universe::advection::{advect_cubic, fundamental};
use fluid_universe::reversibility::step;
use fluid_universe::simulation::{analytic_field, hopf_charge_spectral, normalize_field, z3_order, Field3};

const N: usize = 64;
const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5e-4;
const AMP: f64 = 40.0; // u_max = AMP, CFL = 40*5e-4/0.156 = 0.128
const T_TOTAL: f64 = 3.0;

fn metrics(label: &str, t: f64, f: &Field3) {
    println!(
        "arm={label} t={t:.1} z3={:.6} H={:.6}",
        z3_order(f),
        hopf_charge_spectral(f)
    );
}

fn main() {
    let only = std::env::args().nth(1);
    let k = fundamental(LENGTH);
    let steps = (T_TOTAL / DT) as usize;
    let report_every = (0.5 / DT) as usize;
    let mut arms = [("relax", true, false), ("advect", false, true), ("both", true, true)];
    let mut finals = Vec::new();
    for arm in arms.iter_mut() {
        let (label, do_relax, do_advect) = *arm;
        if let Some(ref want) = only { if want != label { continue; } }
        let mut f = analytic_field(N, LENGTH, false);
        normalize_field(&mut f);
        metrics(label, 0.0, &f);
        for s in 1..=steps {
            if do_relax && do_advect {
                step(&mut f, 0.5 * DT, MU);
                advect_cubic(&mut f, DT, k, AMP);
                step(&mut f, 0.5 * DT, MU);
            } else if do_relax {
                step(&mut f, DT, MU);
            } else {
                advect_cubic(&mut f, DT, k, AMP);
            }
            if s % report_every == 0 {
                metrics(label, s as f64 * DT, &f);
            }
        }
        finals.push((label, z3_order(&f)));
    }
    println!("# final z3 by arm: {finals:?}");
}