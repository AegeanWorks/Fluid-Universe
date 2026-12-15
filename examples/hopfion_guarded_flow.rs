//! Matched flow time and sampled topology checks for the FN+Z3 pilot.

use fluid_universe::{
    simulation::{
        Field3, analytic_field, energy_terms, force_field, hopf_charge_spectral,
        normalize_field, z3_order,
    },
    topology_guard::{MARGIN_TOLERANCE, homotopy_hemisphere_margin, homotopy_mean_margin},
};

const LENGTH: f64 = 10.0;
const END: f64 = 3.0 / 256.0;
const BASE_STEPS: usize = 96;

fn index(n: usize, x: usize, y: usize, z: usize) -> usize {
    (x * n + y) * n + z
}

fn interior(site: usize, n: usize) -> bool {
    [site / (n * n), (site / n) % n, site % n]
        .iter()
        .all(|&v| v > 0 && v < n - 1)
}

fn tangent(v: [f64; 3], g: [f64; 3]) -> [f64; 3] {
    let radial: f64 = v.iter().zip(g).map(|(x, y)| x * y).sum();
    std::array::from_fn(|i| g[i] - radial * v[i])
}

fn padded(initial: &Field3) -> Field3 {
    let n = 2 * initial.n;
    let offset = initial.n / 2;
    let mut data = vec![[0.0, 0.0, 1.0]; n * n * n];
    for x in 0..initial.n {
        for y in 0..initial.n {
            for z in 0..initial.n {
                data[index(n, x + offset, y + offset, z + offset)] =
                    initial.data[index(initial.n, x, y, z)];
            }
        }
    }
    Field3 { n, dx: initial.dx, data }
}

fn integrated_weight_and_bond(field: &Field3) -> (f64, f64) {
    let n = field.n;
    let mut weight = 0.0;
    let mut bond = 0.0_f64;
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let v = field.data[index(n, x, y, z)];
                weight += v[0] * v[0] + v[1] * v[1];
                for neighbor in [
                    index(n, (x + 1) % n, y, z),
                    index(n, x, (y + 1) % n, z),
                    index(n, x, y, (z + 1) % n),
                ] {
                    for (a, b) in v.iter().zip(field.data[neighbor]) {
                        bond = bond.max((a - b).abs());
                    }
                }
            }
        }
    }
    (weight * field.dx.powi(3), bond)
}

fn margin(a: &Field3, b: &Field3) -> f64 {
    let anchor = homotopy_hemisphere_margin(a, b).expect("valid sampled fields");
    if anchor > MARGIN_TOLERANCE {
        anchor
    } else {
        homotopy_mean_margin(a, b).expect("valid sampled fields")
    }
}

fn run(label: &str, initial: &Field3, mu: f64, steps: usize, end: f64, checkpoints: usize) {
    let mut a = initial.clone();
    let mut b = a.clone();
    let n = a.n;
    let cell = a.dx.powi(3);
    let dt = end / steps as f64;
    let mut energy = energy_terms(&a, mu, 1.0, 1.0).total;
    let mut previous_checkpoint = energy;
    let mut minimum = margin(&a, &a);
    let mut inconclusive = 0;
    for step in 0..=steps {
        let force = force_field(&a, mu, 1.0, 1.0);
        if step % (steps / checkpoints) == 0 {
            let h = hopf_charge_spectral(&a);
            let z3 = z3_order(&a);
            let (weight, bond) = integrated_weight_and_bond(&a);
            let drift = (energy - previous_checkpoint).abs() / previous_checkpoint.abs();
            let rms = (a.data.iter().copied().zip(&force).enumerate()
                .filter(|(site, _)| interior(*site, n))
                .flat_map(|(_, (v, &g))| tangent(v, g))
                .map(|g| (g / cell).powi(2))
                .sum::<f64>() / (3 * (n - 2).pow(3)) as f64).sqrt();
            assert!([h, z3, weight, bond, drift, rms, minimum].iter().all(|v| v.is_finite()));
            println!(
                "{label},{n},{:.6},{mu},{step},{:.12},{energy:.9},{drift:.9},{h:.9},{z3:.9},{weight:.9},{rms:.9},{bond:.9},{minimum:.9},{inconclusive}",
                n as f64 * a.dx, step as f64 * dt,
            );
            previous_checkpoint = energy;
        }
        if step == steps {
            break;
        }

        b.data.copy_from_slice(&a.data);
        for (site, (v, g)) in b.data.iter_mut().zip(force).enumerate() {
            if interior(site, n) {
                let t = tangent(*v, g);
                for i in 0..3 {
                    v[i] -= (dt / cell) * t[i];
                }
            }
        }
        normalize_field(&mut b);
        let next = energy_terms(&b, mu, 1.0, 1.0).total;
        assert!(next.is_finite() && next <= energy + 1e-10,
            "{label} step {}: energy {energy} -> {next}", step + 1);
        energy = next;
        let m = margin(&a, &b);
        minimum = minimum.min(m);
        inconclusive += usize::from(m <= MARGIN_TOLERANCE);
        std::mem::swap(&mut a, &mut b);
    }
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if !matches!(args.as_slice(), [] | [_]) || args.first().is_some_and(|a| a != "onset-128") {
        eprintln!("usage: hopfion_guarded_flow [onset-128]");
        std::process::exit(2);
    }
    println!("leg,n,length,mu,step,flow_time,energy,checkpoint_drift,hopf_spectral,z3,transverse_integral,volume_force_rms,max_component_bond,min_margin,inconclusive_steps");
    if !args.is_empty() {
        let fine = analytic_field(128, LENGTH, false);
        // Same flow step as the 64³ default leg, with more frequent output
        // through the time at which that leg's guard became inconclusive.
        run("onset_128", &fine, 20.0, 64, 1.0 / 128.0, 4);
        return;
    }

    let small = analytic_field(32, LENGTH, false);
    let fine = analytic_field(64, LENGTH, false);
    run("coarse", &small, 20.0, BASE_STEPS, END, 3);
    run("fine", &fine, 20.0, BASE_STEPS, END, 3);
    run("fine_half_dt", &fine, 20.0, 2 * BASE_STEPS, END, 3);
    run("wider", &padded(&small), 20.0, BASE_STEPS, END, 3);
    run("fine_mu0", &fine, 0.0, BASE_STEPS, END, 3);
}
