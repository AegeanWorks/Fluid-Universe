//! Does `hopf_charge_grid` measure the charge, or the grid?
//!
//! The whole N-scaling programme now rests on comparing Hopf charges across
//! grids, but the two estimators disagree about what they can do:
//! `hopf_charge_spectral` needs a power of two, and `hopf_charge_grid` is the
//! fallback used at N=96 and N=112. Both are only trustworthy if they return
//! the charge of a field whose charge is known exactly.
//!
//! `analytic_field` is exactly that field: it is the Hopf map composed with a
//! smoothstep taper, sampled on the grid, so its continuum Hopf charge is 1 by
//! construction. Whatever either estimator reports on it is estimator error,
//! not physics.
//!
//! Run: `cargo run --release --example hopf_charge_estimator_n`

use fluid_universe::simulation::{
    analytic_field, hopf_charge_grid, hopf_charge_spectral, normalize_field,
};

fn main() {
    println!("# Hopf charge of the exact analytic seed (continuum value = 1)");
    println!("# grid  estimator   H              error");
    for n in [8usize, 12, 16, 20, 24, 32, 48, 64, 96, 112, 128] {
        let mut f = analytic_field(n, 10.0, false);
        normalize_field(&mut f);
        let hg = hopf_charge_grid(&f);
        println!("{n:6}  grid        {hg:.9}   {:+.3e}", hg - 1.0);
        let hs = hopf_charge_spectral(&f);
        println!("{n:6}  spectral    {hs:.9}   {:+.3e}", hs - 1.0);
    }
}
