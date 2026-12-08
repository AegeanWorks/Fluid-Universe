//! Why does the Z3 order decay with resolution? Defect gas versus box effect.
//!
//! After the vessel test falsified the flat-amplitude hypothesis, the remaining
//! explanation is in the phase dynamics. This program measures, at t = 1.5 and
//! for N = 64/96/128:
//!
//!   * the Z3 order (known to follow ~N^-2.87);
//!   * the vortex-line density, counting lattice plaquettes whose phase winding
//!     is a non-zero multiple of 2 pi/3 (the Z3 vortex quantum);
//!   * the correlation length xi of the 3-phi field, from the decay of
//!     C(r) = <cos(3(phi(x+r) - phi(x)))> along x.
//!
//! If the defect density grows while xi stays fixed, the continuum limit is a
//! defect gas (genuinely disordered). If xi grows with N, the decay is a
//! finite-box effect and a larger box, not a finer grid, is the next experiment.
//!
//! Usage: phase_defects <N> <steps>
//! mu = 20, K = kappa = 1, dt = 5e-4, L = 10, analytic seed, fixed faces.

use fluid_universe::simulation::{analytic_field, force_field, normalize_field, z3_order, Field3};
use std::f64::consts::PI;
use std::time::Instant;

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;

fn relax(field: &mut Field3, steps: usize) {
    let n = field.n;
    for _ in 0..steps {
        let force = force_field(field, MU, 1.0, 1.0);
        for site in 0..field.data.len() {
            let i = site / (n * n);
            let j = (site / n) % n;
            let k = site % n;
            if i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1 {
                continue;
            }
            let nv = field.data[site];
            let radial = force[site][0] * nv[0] + force[site][1] * nv[1] + force[site][2] * nv[2];
            for c in 0..3 {
                field.data[site][c] -= DT * (force[site][c] - radial * nv[c]);
            }
        }
        normalize_field(field);
    }
}

#[inline]
fn phase(v: [f64; 3]) -> f64 {
    v[1].atan2(v[0])
}

#[inline]
fn wrap(d: f64) -> f64 {
    let mut x = d;
    while x > PI {
        x -= 2.0 * PI;
    }
    while x <= -PI {
        x += 2.0 * PI;
    }
    x
}

/// Plaquette winding in units of 2 pi/3; returns the rounded integer charge.
fn plaquette_charge(field: &Field3, x: usize, y: usize, z: usize, plane: usize) -> i64 {
    let n = field.n;
    let at = |i: usize, j: usize, k: usize| (i * n + j) * n + k;
    let (a, b, c, d) = match plane {
        0 => (at(x, y, z), at(x + 1, y, z), at(x + 1, y + 1, z), at(x, y + 1, z)),
        1 => (at(x, y, z), at(x, y + 1, z), at(x, y + 1, z + 1), at(x, y, z + 1)),
        _ => (at(x, y, z), at(x, y, z + 1), at(x + 1, y, z + 1), at(x + 1, y, z)),
    };
    let p = [
        phase(field.data[a]),
        phase(field.data[b]),
        phase(field.data[c]),
        phase(field.data[d]),
    ];
    let total = wrap(p[1] - p[0]) + wrap(p[2] - p[1]) + wrap(p[3] - p[2]) + wrap(p[0] - p[3]);
    let q = total / (2.0 * PI / 3.0);
    if q.abs() > 0.5 { q.round() as i64 } else { 0 }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() >= 3, "usage: phase_defects <N> <steps>");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let started = Instant::now();
    let mut field = analytic_field(n, LENGTH, false);
    normalize_field(&mut field);
    relax(&mut field, steps);
    let z3 = z3_order(&field);
    // Defect count over the interior plaquettes of all three planes.
    let mut defects = 0usize;
    let mut plaquettes = 0usize;
    for x in 1..n - 2 {
        for y in 1..n - 2 {
            for z in 1..n - 2 {
                for plane in 0..3 {
                    plaquettes += 1;
                    if plaquette_charge(&field, x, y, z, plane) != 0 {
                        defects += 1;
                    }
                }
            }
        }
    }
    // Correlation length from C(r) = <cos 3(phi(x+r)-phi(x))> along x.
    let mut corr = Vec::new();
    let mut rs = Vec::new();
    for r in 1..=n / 4 {
        let mut sum = 0.0;
        let mut count = 0usize;
        for x in 1..n - r - 1 {
            for y in 1..n - 1 {
                for z in 1..n - 1 {
                    let p0 = phase(field.data[(x * n + y) * n + z]);
                    let p1 = phase(field.data[((x + r) * n + y) * n + z]);
                    sum += (3.0 * (p1 - p0)).cos();
                    count += 1;
                }
            }
        }
        rs.push(r as f64 * LENGTH / n as f64);
        corr.push(sum / count as f64);
    }
    // Fit ln C = -r/xi over the first third of the range where C > 0.1.
    let (mut sx, mut sy, mut sxx, mut sxy, mut m) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for i in 0..corr.len() {
        if corr[i] > 0.1 {
            let x = rs[i];
            let y = corr[i].ln();
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
            m += 1.0;
        }
    }
    let xi = if m > 1.0 {
        let slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
        if slope < 0.0 { -1.0 / slope } else { f64::INFINITY }
    } else {
        f64::NAN
    };
    // Mean wrapped gradient of 3phi along each axis: a uniform phase ramp of
    // total angle Theta gives mean_grad = Theta/L, independent of 2pi jumps.
    let mut gx = 0.0;
    let mut n_g = 0usize;
    let dx = LENGTH / n as f64;
    for x in 1..n - 2 {
        for y in 1..n - 1 {
            for z in 1..n - 1 {
                let p0 = phase(field.data[(x * n + y) * n + z]);
                let p1 = phase(field.data[((x + 1) * n + y) * n + z]);
                gx += wrap(3.0 * (p1 - p0)) / dx;
                n_g += 1;
            }
        }
    }
    let theta_x = gx / n_g as f64 * LENGTH;
    // First Fourier modes along x of q = rho^2 e^{i3phi}: |A_k| / sum rho^2.
    let mut amps = [0.0f64; 4];
    let mut wtot = 0.0;
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let v = field.data[(x * n + y) * n + z];
                let rho2 = v[0] * v[0] + v[1] * v[1];
                let p3 = 3.0 * phase(v);
                wtot += rho2;
                for k in 0..4 {
                    let ang = 2.0 * PI * (k * x) as f64 / n as f64;
                    amps[k] += rho2 * (p3 - ang).cos();
                }
            }
        }
    }
    for a in amps.iter_mut() {
        *a = (*a / wtot).abs();
    }
    println!(
        "N={n} theta_x={theta_x:.4} A0={:.4} A1={:.4} A2={:.4} A3={:.4}",
        amps[0], amps[1], amps[2], amps[3]
    );
    println!(
        "N={n} steps={steps} t={:.2} z3={z3:.9} defect_density={:.6e} plaquettes={plaquettes} defects={defects} xi={xi:.4} corr_r0.5={:.4} corr_r1.0={:.4} elapsed_s={:.1}",
        steps as f64 * DT,
        defects as f64 / plaquettes as f64,
        corr[(n / 20).max(1).min(corr.len() - 1)],
        corr[(n / 10).max(1).min(corr.len() - 1)],
        started.elapsed().as_secs_f64()
    );
}