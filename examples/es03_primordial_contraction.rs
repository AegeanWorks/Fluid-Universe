//! ES-03 Primordial contraction: the kink energy forced by the mean-zero
//! constraint, against the exact 2 sqrt2 / 3.

use fluid_universe::esoteric::primordial_contraction::{Scalar1D, KINK_ENERGY};

fn main() {
    let n = 512;
    let length = 40.0;
    let mut wall = Scalar1D::step_field(n, length, false);
    let e0 = wall.energy();
    wall.relax(40000, 2e-3);
    let e1 = wall.energy();
    let mut vacuum = Scalar1D::step_field(n, length, true);
    vacuum.relax(4000, 2e-3);
    println!("# ES-03 primordial contraction N={n} L={length}");
    let pair = 2.0 * KINK_ENERGY;
    println!(
        "experiment=ES-03 version=1 wall_energy_t0={e0:.6} wall_energy_final={e1:.6} pair_energy_analytic={pair:.6} relative_error={:.4}% mean={:.6}",
        (e1 - pair) / pair * 100.0,
        wall.mean()
    );
    println!(
        "experiment=ES-03 version=1 vacuum_energy={:.3e} constraint_cost={:.6}",
        vacuum.energy(),
        e1 - vacuum.energy()
    );
    println!("chi2_kind=kink_energy wall={e1:.6} pair_analytic={pair:.6}");
}