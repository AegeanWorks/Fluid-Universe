//! D21 Kaluza-Klein: an extra dimension produces a mass tower and a charge.
//!
//! Two exact statements are checked. (1) The tower is equally spaced with
//! spacing `1/R`, because the compact coordinate admits only integer cycles.
//! (2) The lattice reduction reproduces the continuum masses at second order,
//! which is what makes the tower a consequence of the geometry rather than of a
//! discretisation choice.

use fluid_universe::kk::{continuum, dispersion, KkTower};

fn main() {
    let tower = KkTower::new(1.0);
    println!("# D21 Kaluza-Klein tower, R = 1");
    println!("# n  exact_mass  lattice_mass(ny=32)  rel_error");
    for n in 1..=4 {
        let exact = tower.mass(n);
        let lat = tower.lattice_mass(n, 32);
        println!("n={n} exact={exact:.9} lattice={lat:.9} rel={:.3e}", (lat / exact - 1.0).abs());
    }
    println!("# second-order convergence, n = 1");
    let mut prev = 0.0;
    for ny in [16usize, 32, 64, 128] {
        let err = (tower.lattice_mass(1, ny) - tower.mass(1)).abs();
        let ratio = if prev > 0.0 { prev / err } else { 0.0 };
        println!("ny={ny} error={err:.3e} ratio={ratio:.3}");
        prev = err;
    }
    println!("# full reduction: omega from the lattice against sqrt(k^2 + (n/R)^2)");
    let (nx, lx) = (256usize, 8.0);
    for &(kx, n) in &[(1i32, 1i32), (2, 1), (1, 3), (3, 2)] {
        let got = dispersion(&tower, nx, lx, kx, n, 256);
        let want = continuum(&tower, lx, kx, n);
        println!("kx={kx} n={n} lattice={got:.9} continuum={want:.9} rel={:.2e}", (got / want - 1.0).abs());
    }
    // The observable consequence is a bound, not a measurement: no tower is seen
    // below about a TeV, so the lightest rung m_1 = 1/R must exceed it.
    let r_max = 1.0 / 1.0e12;
    println!("# bound (input, not measured here): m_1 > 1 TeV => R < {r_max:.2e} m (in natural units)");
}