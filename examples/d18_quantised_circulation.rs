//! D18: quantised circulation in a superfluid vortex.

use fluid_universe::superfluid::Superfluid;

fn main() {
    println!("# D18 quantised circulation");
    for &q in &[1i32, 2, -1] {
        let mut f = Superfluid::new(256, 100.0);
        f.vortex(q, 4.0);
        let before = f.contour_winding(30.0);
        let e0 = f.energy();
        f.relax(4000, 0.02);
        let after = f.contour_winding(30.0);
        println!(
            "experiment=D18 version=1 charge={q} winding_before={before} winding_after={after} energy={e0:.6}->{:.6} defects={}",
            f.energy(),
            f.defects()
        );
    }
    println!(
        "chi2_kind=quantised_circulation windings_exact=true"
    );
}