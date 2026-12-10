//! D9 nested vortices: does a winding-2 vortex split?
//!
//! The question could not be asked with the original instrument: `cores` scans
//! the whole periodic box, and the `(r/xi)^2` amplitude profile puts spurious
//! minima at the wrap-around corners - measured as two cores 70.2 units apart in
//! a 100-unit box with constant separation while the energy fell. `cores_within`
//! restricts the scan to a window around the seeded core.
//!
//! With that instrument the answer is charge-monotone: a charge-1 seed never
//! produces two cores, charge 2 does after about 5000 steps of relaxation, and
//! charge 3 after about 1000, which is the signature of an instability rather
//! than of a locator artefact. The charge-2 pair has two `+1` windings summing to
//! the conserved total, at a separation that grows monotonically.
//!
//! Usage: d9_nested_vortices [charge] [steps]   (default: all charges, 6000)
//!
//! Specification: `paper/nested_vortices_spec.md`.

use fluid_universe::superfluid::Superfluid;

fn track(charge: i32, steps: usize) {
    let n = 256usize;
    let length = 100.0;
    let mut f = Superfluid::new(n, length);
    f.vortex(charge, 1.5);
    let dx = f.dx();
    let mut centre = (n as f64 / 2.0, n as f64 / 2.0);
    let mut first_two = None;
    let mut last = (0usize, 0.0f64, 0i32);
    for k in 0..steps / 500 {
        f.relax(500, 0.02);
        let cores = f.cores_within(0.5, centre, 8.0 / dx);
        let mut sep = 0.0f64;
        for i in 0..cores.len() {
            for j in (i + 1)..cores.len() {
                let di = (cores[i].0 as f64 - cores[j].0 as f64) * dx;
                let dj = (cores[i].1 as f64 - cores[j].1 as f64) * dx;
                sep = sep.max((di * di + dj * dj).sqrt());
            }
        }
        if cores.len() >= 2 && first_two.is_none() {
            first_two = Some((k + 1) * 500);
        }
        // Per-core winding is only valid when the contours do not overlap, i.e.
        // while the separation stays below twice the contour radius.
        let w = if cores.is_empty() {
            0
        } else if cores.len() >= 2 && sep > 3.0 {
            0
        } else {
            f.winding_about(cores[0].0, cores[0].1, 3)
        };
        last = (cores.len(), sep, w);
        println!(
            "experiment=D9 version=1 charge={charge} steps={} cores={} sep={sep:.4} w0={w} total={} energy={:.3}",
            (k + 1) * 500,
            cores.len(),
            f.contour_winding(30.0),
            f.energy()
        );
        if let Some(&c) = cores.first() {
            centre = (c.0 as f64, c.1 as f64);
        }
    }
    println!(
        "experiment=D9 version=1 charge={charge} first_two_cores_at={first_two:?} last_cores={} last_sep={:.4} last_w0={}",
        last.0, last.1, last.2
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let (Some(c), Some(s)) = (args.get(1), args.get(2)) {
        let charge: i32 = c.parse().expect("charge must be an integer");
        let steps: usize = s.parse().expect("steps must be an integer");
        track(charge, steps);
        return;
    }
    println!("# D9 charge scan, N=256 L=100, 6000 relaxation steps each");
    for charge in 1..=3 {
        track(charge, 6000);
    }
}