//! DH-4 stage 2: does a Z3 texture background shift the family shape?
//!
//! Three spectator fields `lambda_k(x)` carry the circulant family matrix at
//! each site; the shape `r = c/a` and the phase are read by a k-DFT
//! (`A = (1/3) sum_k lambda_k exp(-2 pi i k / 3)`, `c = |A|`). In the vacuum a
//! confining potential fixes the DH-3 shape; the two minimal Z3-preserving
//! texture operators tilt the equilibrium:
//!
//!   op (i)  `g * T(x) * (l1^2 + l2^2 - 2 l0^2)`   (potential-type anisotropy)
//!   op (ii) `g * |grad n|^2(x) * (l0^2 + l1^2 + l2^2)` (derivative-type)
//!
//! with `T` either the local Z3 order (stencil weighted) or the local
//! label wall. The signal is `r(quench) - r(smooth)` at the same `g` and the
//! same time: a background-dependent shape is the DH-4 coupling.
//!
//! Energy: `E = sum_x [ (kappa/2) (grad l)^2 + (mu2/2) (l-l0)^2
//!                       + (u/4) (l-l0)^4 + g * T * F(l) ]`,
//! relaxed by Jacobi descent with free boundaries.
//!
//! Usage: dh4_spectator_roots <smooth_dir> <quench_dir> <chunk> [N]
//! Prints CSV: background,op,measure,g,r,a,c,wall,z3w.

use fluid_universe::simulation::Field3;
use std::f64::consts::PI;

const LENGTH: f64 = 10.0;
const A_VAC: f64 = 0.803018;
const R_VAC: f64 = 0.70710;
const MU2: f64 = 1.0;
const U: f64 = 5.0;
const KAPPA: f64 = 0.5;
const DT: f64 = 0.05;
const SWEEPS: usize = 200;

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
    let step = 2.0 * PI / 3.0;
    let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

/// Per-site local texture measures: (local Z3 order, local label wall,
/// |grad n|^2), each averaged over the six periodic neighbours plus the site.
fn texture_measures(field: &Field3) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = field.n;
    let count = n * n * n;
    let mut z3w = vec![0.0; count];
    let mut wall = vec![0.0; count];
    let mut grad2 = vec![0.0; count];
    let neighbours = |i: usize| -> Vec<usize> {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        vec![
            idx(n, (x + 1) % n, y, z),
            idx(n, (x + n - 1) % n, y, z),
            idx(n, x, (y + 1) % n, z),
            idx(n, x, (y + n - 1) % n, z),
            idx(n, x, y, (z + 1) % n),
            idx(n, x, y, (z + n - 1) % n),
        ]
    };
    for i in 0..count {
        let nb = neighbours(i);
        let mut re = 0.0;
        let mut im = 0.0;
        let mut wsum = 0.0;
        let mut labels = [0usize; 7];
        let mut g2 = 0.0;
        let here = field.data[i];
        labels[0] = vacuum_label(here[0], here[1]);
        for (j, &o) in nb.iter().enumerate() {
            let v = field.data[o];
            let rho2 = v[0] * v[0] + v[1] * v[1];
            let phi = v[1].atan2(v[0]);
            re += rho2 * (3.0 * phi).cos();
            im += rho2 * (3.0 * phi).sin();
            wsum += rho2;
            labels[j + 1] = vacuum_label(v[0], v[1]);
            for c in 0..3 {
                let d = here[c] - v[c];
                g2 += d * d;
            }
        }
        z3w[i] = if wsum > 0.0 {
            (re * re + im * im).sqrt() / wsum
        } else {
            0.0
        };
        let differing = labels.iter().skip(1).filter(|&&l| l != labels[0]).count();
        wall[i] = differing as f64 / 6.0;
        grad2[i] = g2 / 6.0;
    }
    (z3w, wall, grad2)
}

/// Relax the three spectator fields on a frozen background and return
/// (r, a, c) read by the k-DFT over interior sites.
fn relax(background: &Field3, t_field: &[f64], op: u8, g: f64) -> (f64, f64, f64) {
    let n = background.n;
    let count = n * n * n;
    let c0 = R_VAC * A_VAC;
    let mut lam = [vec![0.0f64; count], vec![0.0f64; count], vec![0.0f64; count]];
    for k in 0..3 {
        let angle = 2.0 * PI * k as f64 / 3.0;
        let value = A_VAC + 2.0 * c0 * angle.cos();
        lam[k].iter_mut().for_each(|v| *v = value);
    }
    let target = [lam[0].clone(), lam[1].clone(), lam[2].clone()];
    let neighbour_sum = |field: &[f64], i: usize| -> f64 {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        let mut sum = 0.0;
        for (dx, dy, dz) in [
            (1i64, 0i64, 0i64),
            (-1, 0, 0),
            (0, 1, 0),
            (0, -1, 0),
            (0, 0, 1),
            (0, 0, -1),
        ] {
            let nx = ((x as i64 + dx).rem_euclid(n as i64)) as usize;
            let ny = ((y as i64 + dy).rem_euclid(n as i64)) as usize;
            let nz = ((z as i64 + dz).rem_euclid(n as i64)) as usize;
            sum += field[idx(n, nx, ny, nz)];
        }
        sum
    };
    for _ in 0..SWEEPS {
        for k in 0..3 {
            let mut next = lam[k].clone();
            for i in 0..count {
                let l = lam[k][i];
                let d = l - target[k][i];
                let lap = neighbour_sum(&lam[k], i) - 6.0 * l;
                let mut grad = -KAPPA * lap + MU2 * d + U * d * d * d;
                let t = t_field[i];
                grad += match op {
                    1 => {
                        let df = if k == 0 { -4.0 * l } else { 2.0 * l };
                        g * t * df
                    }
                    _ => 2.0 * g * t * l,
                };
                next[i] = l - DT * grad;
            }
            lam[k] = next;
        }
    }
    // k-DFT over the three spectator fields, interior sites only.
    let mut sum_a = 0.0;
    let mut sum_re = 0.0;
    let mut sum_im = 0.0;
    let mut used = 0.0;
    for i in 0..count {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        if x < 2 || y < 2 || z < 2 || x + 2 >= n || y + 2 >= n || z + 2 >= n {
            continue;
        }
        sum_a += (lam[0][i] + lam[1][i] + lam[2][i]) / 3.0;
        let mut re = 0.0;
        let mut im = 0.0;
        for k in 0..3 {
            let angle = -2.0 * PI * k as f64 / 3.0;
            re += lam[k][i] * angle.cos();
            im += lam[k][i] * angle.sin();
        }
        sum_re += re / 3.0;
        sum_im += im / 3.0;
        used += 1.0;
    }
    let a = sum_a / used;
    let c = ((sum_re / used).powi(2) + (sum_im / used).powi(2)).sqrt();
    (c / a, a, c)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(
        args.len() >= 4,
        "usage: dh4_spectator_roots <smooth_dir> <quench_dir> <chunk> [N]"
    );
    let n: usize = args.get(4).and_then(|v| v.parse().ok()).unwrap_or(64);
    let chunk = &args[3];
    let backgrounds = [
        ("smooth", format!("{}/field_{chunk}.bin", args[1])),
        ("quench", format!("{}/field_{chunk}.bin", args[2])),
    ];
    println!("# DH-4 spectator-root test: three lambda_k(x) fields, DH-3 vacuum shape,");
    println!("# two frozen backgrounds at the same time.");
    println!("# op 1 = g*T*(l1^2+l2^2-2l0^2); op 2 = g*|grad n|^2*sum l^2; T = local Z3 order or local wall.");
    println!("# columns: background,op,measure,g,r,a,c,wall,z3w");
    let gs = [0.0, 0.01, 0.02, 0.05, 0.1];
    let mut rows = Vec::new();
    for (name, path) in &backgrounds {
        let field = load_checkpoint(path, n);
        let (z3w, wall, grad2) = texture_measures(&field);
        let count = (n * n * n) as f64;
        let mean_wall = wall.iter().sum::<f64>() / count;
        let mean_z3w = z3w.iter().sum::<f64>() / count;
        for (op, measure, t_field) in [
            (1u8, "z3w", &z3w),
            (1u8, "wall", &wall),
            (2u8, "grad2", &grad2),
        ] {
            for &g in &gs {
                let (r, a, c) = relax(&field, t_field, op, g);
                println!(
                    "{name},{op},{measure},{g:.2},{r:.6},{a:.6},{c:.6},{mean_wall:.4},{mean_z3w:.4}"
                );
                rows.push((name.to_string(), op, measure.to_string(), g, r));
            }
        }
    }
    // The DH-4 signal: same-op, same-g shape difference between backgrounds.
    println!("# delta-r = r(quench) - r(smooth) per op/measure/g");
    for op in [1u8, 2u8] {
        let measures: Vec<&String> = rows
            .iter()
            .filter(|r| r.1 == op)
            .map(|r| &r.2)
            .collect();
        let mut seen: Vec<&String> = Vec::new();
        for m in measures {
            if seen.contains(&m) {
                continue;
            }
            seen.push(m);
            for &g in &gs {
                let smooth = rows
                    .iter()
                    .find(|r| r.0 == "smooth" && r.1 == op && &r.2 == m && r.3 == g);
                let quench = rows
                    .iter()
                    .find(|r| r.0 == "quench" && r.1 == op && &r.2 == m && r.3 == g);
                if let (Some(s), Some(q)) = (smooth, quench) {
                    println!(
                        "delta,{op},{m},{g:.2},{:.6},,,,",
                        q.4 - s.4
                    );
                }
            }
        }
    }
}
