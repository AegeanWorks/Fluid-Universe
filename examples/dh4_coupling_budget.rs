//! DH-4 coupling energy budget (route 1): is the frozen-texture linear response
//! of ADR-368 self-consistent?
//!
//! The DH-4 spectator test added the coupling
//!     E_c = g sum_x T(x) O(lambda(x))
//! with O(lambda) = lambda_1^2 + lambda_2^2 - 2 lambda_0^2 to the per-site
//! lambda energy, while the 3D unit-vector field n had its own energy
//! E_n = E2 + E4 + V from `simulation::energy_terms` (mu = 20, k = 1, kappa = 1,
//! dx = 10/N, vol = dx^3). The lambda fields were left in the example's
//! per-site units (no vol). With the modes at the Koide point
//! lambda_k = A + 2c cos(2 pi k/3), A = 0.803018, c = 0.70710 A, the
//! anisotropy is O_Koide = -7.405344.
//!
//! This example computes, on four frozen backgrounds, the texture energy per
//! site, the mean local measures <T> for the three DH-4 operators, the coupling
//! energy per site at several g, and the force-scale ratio g |O_Koide|/(mu vol).
//! It does not relax anything; it only compares the scales of the literal
//! combined action.
//!
//! Usage: dh4_coupling_budget [N] [mu] [k] [kappa] [label|dir|chunk]...
//! Defaults: 64 20 1 1 smooth|C:/.../ctrl_analytic_s1|10 clean_t3|...|10 ...

use fluid_universe::simulation::{energy_terms, Field3};

const LENGTH: f64 = 10.0;
const A_VAC: f64 = 0.803018;
const R_VAC: f64 = 0.70710;

fn load_checkpoint(path: &str, n: usize) -> Field3 {
    let bytes = std::fs::read(path).expect("read checkpoint");
    let count = n * n * n;
    assert_eq!(bytes.len(), count * 3 * 8, "checkpoint size mismatch");
    let mut data = vec![[0.0; 3]; count];
    for (i, slot) in data.iter_mut().enumerate() {
        for c in 0..3 {
            let off = (i * 3 + c) * 8;
            slot[c] = f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap());
        }
    }
    Field3 { n, dx: LENGTH / n as f64, data }
}

fn idx(n: usize, x: usize, y: usize, z: usize) -> usize {
    (x * n + y) * n + z
}

fn vacuum_label(a: f64, b: f64) -> usize {
    let phi = b.atan2(a);
    let step = 2.0 * std::f64::consts::PI / 3.0;
    let shifted = (phi + std::f64::consts::PI / 3.0).rem_euclid(2.0 * std::f64::consts::PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

/// Per-site local texture measures, identical to the DH-4 transfer example:
/// local Z3 order over the 7-site stencil (z3w), fraction of neighbours with a
/// different vacuum label (wall), mean squared nearest-neighbour difference
/// (grad2).
fn texture_measures(field: &Field3) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = field.n;
    let count = n * n * n;
    let mut z3w = vec![0.0; count];
    let mut wall = vec![0.0; count];
    let mut grad2 = vec![0.0; count];
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let i = idx(n, x, y, z);
                let nb = [
                    idx(n, (x + 1) % n, y, z),
                    idx(n, (x + n - 1) % n, y, z),
                    idx(n, x, (y + 1) % n, z),
                    idx(n, x, (y + n - 1) % n, z),
                    idx(n, x, y, (z + 1) % n),
                    idx(n, x, y, (z + n - 1) % n),
                ];
                let here = field.data[i];
                // Same definition as dh4_transfer_trajectory.rs: the local
                // triadic order is taken over the six neighbours.
                let mut re = 0.0;
                let mut im = 0.0;
                let mut wsum = 0.0;
                let l0 = vacuum_label(here[0], here[1]);
                let mut differing = 0.0;
                let mut g2 = 0.0;
                for &o in &nb {
                    let v = field.data[o];
                    let rho2 = v[0] * v[0] + v[1] * v[1];
                    // atan2 form, identical to dh4_transfer_trajectory.rs: the
                    // polynomial form with a 1e-12 softening biases the mean on
                    // polar-rich fields (the smooth reference reads 0.753 vs 0.979).
                    let phi = v[1].atan2(v[0]);
                    re += rho2 * (3.0 * phi).cos();
                    im += rho2 * (3.0 * phi).sin();
                    wsum += rho2;
                    if vacuum_label(v[0], v[1]) != l0 {
                        differing += 1.0;
                    }
                    for c in 0..3 {
                        let d = here[c] - v[c];
                        g2 += d * d;
                    }
                }
                z3w[i] = if wsum > 0.0 { (re * re + im * im).sqrt() / wsum } else { 0.0 };
                wall[i] = differing / 6.0;
                grad2[i] = g2 / 6.0;
            }
        }
    }
    (z3w, wall, grad2)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(64);
    let mu: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(20.0);
    let k: f64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let kappa: f64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let mut specs: Vec<(String, String, String)> = Vec::new();
    for spec in &args[5..] {
        let parts: Vec<&str> = spec.split('|').collect();
        assert_eq!(parts.len(), 3, "spec must be label|dir|chunk: {spec}");
        specs.push((parts[0].to_string(), parts[1].to_string(), parts[2].to_string()));
    }
    assert!(!specs.is_empty(), "at least one background spec");
    let c = R_VAC * A_VAC;
    let l0 = A_VAC + 2.0 * c;
    let l1 = A_VAC - c;
    let o_koide = 2.0 * l1 * l1 - 2.0 * l0 * l0;
    let gs = [0.0005, 0.001, 0.0025, 0.005, 0.01];

    println!("# DH-4 coupling energy budget (route 1): frozen-texture self-consistency check.");
    println!("# Literal combined action: E_n (simulation units mu={mu}, k={k}, kappa={kappa}, dx=10/{n}, vol=dx^3) + per-site E_lambda + g sum T O.");
    println!("# O_Koide = l1^2 + l2^2 - 2 l0^2 with l0=a+2c={l0:.6}, l1=a-c={l1:.6}: {o_koide:.6}");
    println!("# T choices: z3w = local triadic order over the six neighbours (as in dh4_transfer_trajectory.rs),");
    println!("#   wall = label-wall fraction, grad2 = mean |n_i-n_nb|^2.");
    println!("# rows: bg,label,chunk,e2_site,e4_site,pot_site,total_site,<z3w>,<wall>,<grad2>");
    println!("#   budget,label,op,g,<T>,coupling_site,ratio_to_total,ratio_to_pot,pot_site,total_site");
    println!("#   threshold,label,op,g_star,g_star/0.005,<T>   (g_star: |coupling| = texture total energy per site)");
    println!("#   force,label,mu*vol,|O_Koide|,ratio_g0.001,ratio_g0.005,ratio_g0.01   (ratio = g|O|/(mu*vol))");
    for (label, dir, chunk_s) in &specs {
        let chunk: usize = chunk_s.parse().expect("chunk");
        let field = load_checkpoint(&format!("{dir}/field_{chunk}.bin"), n);
        let vol = field.dx * field.dx * field.dx;
        let e = energy_terms(&field, mu, k, kappa);
        let count = (n * n * n) as f64;
        let (z3w, wall, grad2) = texture_measures(&field);
        let mz3w: f64 = z3w.iter().sum::<f64>() / count;
        let mwall: f64 = wall.iter().sum::<f64>() / count;
        let mgrad2: f64 = grad2.iter().sum::<f64>() / count;
        let e2 = e.e2 / count;
        let e4 = e.e4 / count;
        let pot = e.potential / count;
        let total = e.total / count;
        println!(
            "bg,{label},{chunk},{e2:.6},{e4:.6},{pot:.6},{total:.6},{mz3w:.4},{mwall:.4},{mgrad2:.5}"
        );
        for (op_name, mean_t) in [("z3w", mz3w), ("wall", mwall), ("grad2", mgrad2)] {
            for &g in &gs {
                let coupling = g * mean_t * o_koide;
                let ratio = coupling.abs() / total;
                println!(
                    "budget,{label},{op_name},{g:.4},{mean_t:.4},{coupling:.6},{ratio:.4},{:.4},{pot:.6},{total:.6}",
                    coupling.abs() / pot.abs()
                );
            }
            let g_star = total / (mean_t * o_koide).abs();
            println!(
                "threshold,{label},{op_name},{g_star:.5},{:.4},{mean_t:.4}",
                g_star / 0.005
            );
        }
        println!(
            "force,{label},{:.6},{:.6},{:.6},{:.6},{:.6}",
            mu * vol,
            o_koide.abs(),
            (0.001 * o_koide.abs()) / (mu * vol),
            (0.005 * o_koide.abs()) / (mu * vol),
            (0.01 * o_koide.abs()) / (mu * vol)
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn koide_anisotropy_value() {
        let c = R_VAC * A_VAC;
        let l0 = A_VAC + 2.0 * c;
        let l1 = A_VAC - c;
        let o = 2.0 * l1 * l1 - 2.0 * l0 * l0;
        assert!((o + 7.406055).abs() < 1e-5);
    }
}
