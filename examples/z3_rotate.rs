//! Z3 covariance of the solver, tested exactly rather than statistically.
//!
//! The target space is SO(3)-invariant, so a rotation of the field about z by
//! `2 pi / 3` must map a trajectory onto the rotated trajectory, and the three
//! vacuum bins onto each other cyclically. This tool manufactures the rotated
//! input and checks the output.
//!
//!   z3_rotate make <src_dir> <chunk> <dst_dir>
//!       writes `dst_dir/field_<chunk>.bin` = the source field rotated by
//!       +2 pi / 3 about z.
//!   z3_rotate compare <src_dir> <rot_dir> <chunk>
//!       compares `field_<chunk>` of the two dirs with
//!       `rotate(field_<src>)` and reports the max deviation plus both metric
//!       vectors, so `(d0,d1,d2)` should read `(d1,d2,d0)` under the rotation.

use fluid_universe::simulation::Field3;
use std::f64::consts::PI;

const LENGTH: f64 = 10.0;

fn load(path: &str, n: usize) -> Field3 {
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

fn save(path: &str, field: &Field3) {
    let mut bytes = Vec::with_capacity(field.data.len() * 24);
    for v in field.data.iter() {
        for c in 0..3 {
            bytes.extend_from_slice(&v[c].to_le_bytes());
        }
    }
    std::fs::write(path, bytes).expect("write checkpoint");
}

fn rotate(mut field: Field3) -> Field3 {
    let (s, c) = (2.0 * PI / 3.0).sin_cos();
    for v in field.data.iter_mut() {
        let (x, y) = (v[0], v[1]);
        v[0] = c * x - s * y;
        v[1] = s * x + c * y;
    }
    field
}

fn vacuum_label(phi: f64) -> usize {
    let step = 2.0 * PI / 3.0;
    let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

fn metrics(field: &Field3) -> [f64; 3] {
    let (mut re, mut im, mut wsum) = (0.0, 0.0, 0.0);
    let mut wvac = [0.0f64; 3];
    for v in field.data.iter() {
        let rho2 = v[0] * v[0] + v[1] * v[1];
        let phi = v[1].atan2(v[0]);
        let (s3, c3) = (3.0 * phi).sin_cos();
        re += rho2 * c3;
        im += rho2 * s3;
        wsum += rho2;
        wvac[vacuum_label(phi)] += rho2;
    }
    for j in 0..3 {
        wvac[j] /= wsum;
    }
    wvac
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(
        args.len() >= 2,
        "usage: z3_rotate make <src> <chunk> <dst> | z3_rotate compare <src> <rot> <chunk> [N]"
    );
    match args[1].as_str() {
        "make" => {
            let (src, chunk, dst) = (&args[2], &args[3], &args[4]);
            let n: usize = args.get(5).and_then(|v| v.parse().ok()).unwrap_or(64);
            let field = load(&format!("{src}/field_{chunk}.bin"), n);
            std::fs::create_dir_all(dst).expect("create dst dir");
            save(&format!("{dst}/field_{chunk}.bin"), &rotate(field));
            println!("wrote {dst}/field_{chunk}.bin (rotated +120 deg about z)");
        }
        "compare" => {
            let (src, rot, chunk) = (&args[2], &args[3], &args[4]);
            let n: usize = args.get(5).and_then(|v| v.parse().ok()).unwrap_or(64);
            let a = load(&format!("{src}/field_{chunk}.bin"), n);
            let b = load(&format!("{rot}/field_{chunk}.bin"), n);
            let expected = rotate(load(&format!("{src}/field_{chunk}.bin"), n));
            let mut max_dev: f64 = 0.0;
            for (x, y) in expected.data.iter().zip(b.data.iter()) {
                for c in 0..3 {
                    max_dev = max_dev.max((x[c] - y[c]).abs());
                }
            }
            let ma = metrics(&a);
            let mb = metrics(&b);
            println!("# max |rotate(src) - rot| = {max_dev:.3e}");
            println!(
                "# src vacua {:.4}/{:.4}/{:.4}   rot vacua {:.4}/{:.4}/{:.4}",
                ma[0], ma[1], ma[2], mb[0], mb[1], mb[2]
            );
            // A +120 deg rotation maps a site in bin k to bin k+1, so the
            // rotated run must read (f2, f0, f1) of the source.
            println!(
                "# permutation check: rot - (f2,f0,f1) = {:+.2e}/{:+.2e}/{:+.2e}",
                mb[0] - ma[2],
                mb[1] - ma[0],
                mb[2] - ma[1]
            );
        }
        other => panic!("unknown mode {other}"),
    }
}
