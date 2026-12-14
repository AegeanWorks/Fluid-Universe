//! Measured Z3-sector metrics for field checkpoints, so the recorded columns
//! are reproducible instead of hand-computed.
//!
//! Definitions (`paper/z3_ordering_time_prediction.md`):
//!   * weighted order `Z3w = |sum rho2 exp(3i phi)| / sum rho2` with
//!     `rho2 = nx^2 + ny^2` and `phi = atan2(ny, nx)`;
//!   * vacuum label `k = floor(mod(phi + pi/3, 2pi) / (2pi/3)) % 3`;
//!   * weighted and unweighted vacuum fractions;
//!   * label wall: mean over the three axes of the fraction of 6-neighbour
//!     pairs (periodic) whose vacuum label differs.
//!
//! Usage: z3_domain_metrics <dir> <chunk[,chunk...]> [N]
//! Prints one CSV row per chunk: chunk,t,Z3w,wvac0,wvac1,wvac2,uvac0,uvac1,
//! uvac2,wall,E. The control rows (t=25.2, t=26.1) reproduce the recorded
//! `results/z3_quench_gauss.csv` values exactly (the first ten columns).

use fluid_universe::simulation::{energy_terms, Field3};
use std::f64::consts::PI;

const LENGTH: f64 = 10.0;
const DT_CHUNK: f64 = 0.3;
const MU: f64 = 20.0;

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

fn vacuum_label(phi: f64) -> usize {
    let step = 2.0 * PI / 3.0;
    let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

fn metrics(field: &Field3) -> (f64, [f64; 3], [f64; 3], f64) {
    let n = field.n;
    let sites = (n * n * n) as f64;
    let (mut re_w, mut im_w, mut wsum) = (0.0, 0.0, 0.0);
    let mut wvac = [0.0f64; 3];
    let mut uvac = [0.0f64; 3];
    let mut labels = vec![0u8; n * n * n];
    for (i, v) in field.data.iter().enumerate() {
        let (a, b) = (v[0], v[1]);
        let rho2 = a * a + b * b;
        let phi = b.atan2(a);
        let (sin3, cos3) = (3.0 * phi).sin_cos();
        re_w += rho2 * cos3;
        im_w += rho2 * sin3;
        wsum += rho2;
        let k = vacuum_label(phi);
        labels[i] = k as u8;
        wvac[k] += rho2;
        uvac[k] += 1.0;
    }
    let z3w = if wsum > 0.0 { (re_w * re_w + im_w * im_w).sqrt() / wsum } else { 0.0 };
    for j in 0..3 {
        wvac[j] /= wsum;
        uvac[j] /= sites;
    }
    let mut wall = 0.0;
    for axis in 0..3 {
        let stride = n.pow(axis as u32);
        let period = stride * n;
        let mut differing = 0u64;
        for i in 0..n * n * n {
            let coord = (i / stride) % n;
            let next = if coord + 1 == n { i + stride - period } else { i + stride };
            if labels[i] != labels[next] {
                differing += 1;
            }
        }
        wall += differing as f64 / sites;
    }
    wall /= 3.0;
    (z3w, wvac, uvac, wall)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(
        args.len() >= 3,
        "usage: z3_domain_metrics <dir> <chunk[,chunk...]> [N]"
    );
    let dir = &args[1];
    let chunks: Vec<usize> = args[2]
        .split(',')
        .map(|s| s.parse().expect("chunk index"))
        .collect();
    let n: usize = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(64);
    for chunk in chunks {
        let field = load_checkpoint(&format!("{dir}/field_{chunk}.bin"), n);
        let (z3w, wvac, uvac, wall) = metrics(&field);
        let energy = energy_terms(&field, MU, 1.0, 1.0).total;
        println!(
            "{chunk},{:.1},{z3w:.5},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{wall:.4},{energy:.3}",
            chunk as f64 * DT_CHUNK,
            wvac[0],
            wvac[1],
            wvac[2],
            uvac[0],
            uvac[1],
            uvac[2]
        );
    }
}
