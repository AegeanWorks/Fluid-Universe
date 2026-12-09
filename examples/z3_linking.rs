//! Band C1: preimage-linking estimator on a dumped phase field.
//!
//! Reads the `psi = 3 phi` field written by `z3_seed_class ... dump`, extracts
//! and chains the vortex lines, and reports the linking density.
//! The specification is `paper/z3_preimage_linking_spec.md`.

use fluid_universe::linking::linking_number;
use fluid_universe::vortex_lines::{chain_loops, defect_segments};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("usage: z3_linking <psi.bin>");
    let bytes = std::fs::read(path).expect("read psi");
    let n = u64::from_le_bytes(bytes[0..8].try_into().unwrap()) as usize;
    let mut psi = vec![0.0f64; n * n * n];
    for i in 0..n * n * n {
        let s = 8 + 8 * i;
        psi[i] = f64::from_le_bytes(bytes[s..s + 8].try_into().unwrap());
    }
    let segs = defect_segments(n, &psi);
    let net: f64 = segs.iter().map(|s| s.sign as f64).sum();
    let (loops, discarded) = chain_loops(n, &segs);
    let cap = 64usize;
    let sub = |l: &Vec<[f64; 3]>| -> Vec<[f64; 3]> {
        if l.len() <= cap {
            l.clone()
        } else {
            (0..cap).map(|i| l[i * l.len() / cap]).collect()
        }
    };
    let (mut total, mut max, mut pairs) = (0.0f64, 0.0f64, 0usize);
    for i in 0..loops.len() {
        for j in (i + 1)..loops.len() {
            if loops[i].len() < 8 || loops[j].len() < 8 {
                continue;
            }
            let lk = linking_number(&sub(&loops[i]), &sub(&loops[j])).abs();
            total += lk;
            if lk > max {
                max = lk;
            }
            pairs += 1;
        }
    }
    let vol = (n as f64).powi(3);
    println!(
        "experiment=C1 n={n} segments={} loops={} discarded={} net_winding={net:.3e} pairs={pairs} link_sum={total:.6} link_max={max:.6} link_density={:.6e}",
        segs.len(),
        loops.len(),
        discarded,
        total / vol
    );
}