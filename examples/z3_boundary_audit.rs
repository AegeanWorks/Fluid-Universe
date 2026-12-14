//! Is the long-time vacuum drift a boundary artifact?
//!
//! The quench buffer fixes a `[0,0,1]` shell, i.e. phase 0 = vacuum label 0.
//! This tool recomputes the weighted Z3 order and the weighted vacuum
//! fractions on nested interior cubes (margin 0, 1, 2, 4, 8 cells) so a
//! boundary-driven drift can be separated from a bulk one.
//!
//! Usage: z3_boundary_audit <dir> <chunk[,chunk...]> [N]
//! Prints CSV: chunk,t,margin,sites,Z3w,theta,wvac0,wvac1,wvac2,wall.
//! theta = arg(sum rho2 exp(3 i phi))/3: a rigid phase rotation of the whole
//! texture moves theta and cycles the vacuum bins without any domain change.

use fluid_universe::simulation::Field3;
use std::f64::consts::PI;

const LENGTH: f64 = 10.0;
const DT_CHUNK: f64 = 0.3;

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

fn vacuum_label(a: f64, b: f64) -> usize {
    let phi = b.atan2(a);
    let step = 2.0 * PI / 3.0;
    let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(
        args.len() >= 3,
        "usage: z3_boundary_audit <dir> <chunk[,chunk...]> [N]"
    );
    let dir = &args[1];
    let chunks: Vec<usize> = args[2]
        .split(',')
        .map(|s| s.parse().expect("chunk index"))
        .collect();
    let n: usize = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(64);
    println!("# Boundary audit: nested interior cubes. margin = cells excluded per side.");
    println!("# The fixed [0,0,1] boundary pins phase 0 (vacuum label 0).");
    println!("# columns: chunk,t,margin,sites,Z3w,theta,wvac0,wvac1,wvac2,wall");
    for chunk in chunks {
        let field = load_checkpoint(&format!("{dir}/field_{chunk}.bin"), n);
        for margin in [0usize, 2, 4, 8, 12, 16] {
            let lo = margin;
            let hi = n - margin;
            if hi <= lo + 2 {
                continue;
            }
            let (mut re_w, mut im_w, mut wsum) = (0.0, 0.0, 0.0);
            let mut wvac = [0.0f64; 3];
            let mut labels = vec![0u8; n * n * n];
            let mut sites = 0u64;
            for x in lo..hi {
                for y in lo..hi {
                    for z in lo..hi {
                        let i = (x * n + y) * n + z;
                        let v = field.data[i];
                        let rho2 = v[0] * v[0] + v[1] * v[1];
                        let phi = v[1].atan2(v[0]);
                        let (sin3, cos3) = (3.0 * phi).sin_cos();
                        re_w += rho2 * cos3;
                        im_w += rho2 * sin3;
                        wsum += rho2;
                        let k = vacuum_label(v[0], v[1]);
                        labels[i] = k as u8;
                        wvac[k] += rho2;
                        sites += 1;
                    }
                }
            }
            let z3w = if wsum > 0.0 {
                (re_w * re_w + im_w * im_w).sqrt() / wsum
            } else {
                0.0
            };
            // Texture phase: arg(W)/3, in [-pi/3, pi/3]. A rigid rotation of
            // the whole field moves this and cycles the vacuum bins.
            let theta = im_w.atan2(re_w) / 3.0;
            for j in 0..3 {
                wvac[j] /= wsum;
            }
            // label wall inside the same cube (periodic across the cube faces
            // is wrong at a margin boundary, so only count pairs fully inside)
            let mut differing = 0u64;
            let mut pairs = 0u64;
            for x in lo..hi {
                for y in lo..hi {
                    for z in lo..hi {
                        let i = (x * n + y) * n + z;
                        for (nx, ny, nz) in [
                            (x + 1, y, z),
                            (x, y + 1, z),
                            (x, y, z + 1),
                        ] {
                            if nx >= hi || ny >= hi || nz >= hi {
                                continue;
                            }
                            let j = (nx * n + ny) * n + nz;
                            if labels[i] != labels[j] {
                                differing += 1;
                            }
                            pairs += 1;
                        }
                    }
                }
            }
            let wall = if pairs > 0 {
                differing as f64 / pairs as f64
            } else {
                0.0
            };
            println!(
                "{chunk},{:.1},{margin},{sites},{z3w:.5},{theta:+.5},{:.4},{:.4},{:.4},{wall:.4}",
                chunk as f64 * DT_CHUNK,
                wvac[0],
                wvac[1],
                wvac[2]
            );
        }
    }
}
