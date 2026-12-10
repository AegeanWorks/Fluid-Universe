//! Where does the Hopf charge live? A low-pass test of the apparent collapse.
//!
//! At t=22.0 the full-band estimator reports H=0.6245, which the B10 record read as
//! "the Hopf charge is being destroyed". Low-passing the same snapshot shows the
//! charge is intact: H = 1.000000 for every cutoff from kc=6 to kc=24, 0.99985 at
//! kc=32, 0.99660 at kc=48, and only the Nyquist band (kc=48..64) removes it.
//!
//! So the apparent destruction is confined to structure the 128^3 grid cannot
//! represent - the same field whose max_bond is 1.59, i.e. under-resolved by more
//! than one grid cell - and the resolved field carries exactly unit charge.
//!
//! This is the resolution trap the programme has now hit six times: a quantity that
//! appears to decay is decaying only in the modes at the cutoff.
//!
//! Usage: hopf_charge_lowpass <checkpoint.bin> [n]   (3 x f64 per site, default 128)
use fluid_universe::fft::{fft3d, signed_k};
use fluid_universe::simulation::{hopf_charge_spectral, normalize_field, Field3};

fn load(path: &str, n: usize) -> Field3 {
    let bytes = std::fs::read(path).expect("read checkpoint");
    assert_eq!(bytes.len(), n * n * n * 24, "size mismatch");
    let mut data = vec![[0.0f64; 3]; n * n * n];
    for site in 0..n * n * n {
        for c in 0..3 {
            let off = (site * 3 + c) * 8;
            let mut b = [0u8; 8];
            b.copy_from_slice(&bytes[off..off + 8]);
            data[site][c] = f64::from_le_bytes(b);
        }
    }
    Field3 { n, dx: 10.0 / n as f64, data }
}

/// Low-pass the field by zeroing all modes with max(|kx|,|ky|,|kz|) > kc.
fn lowpass(field: &Field3, kc: i32) -> Field3 {
    let n = field.n;
    let mut out = field.clone();
    for comp in 0..3 {
        let mut re: Vec<f64> = out.data.iter().map(|v| v[comp]).collect();
        let mut im = vec![0.0; re.len()];
        fft3d(&mut re, &mut im, n, false);
        for i in 0..n {
            let ki = signed_k(i, n) as i32;
            for j in 0..n {
                let kj = signed_k(j, n) as i32;
                for k in 0..n {
                    let kk = signed_k(k, n) as i32;
                    if ki.abs().max(kj.abs()).max(kk.abs()) > kc {
                        let at = (i * n + j) * n + k;
                        re[at] = 0.0;
                        im[at] = 0.0;
                    }
                }
            }
        }
        fft3d(&mut re, &mut im, n, true);
        for (site, slot) in out.data.iter_mut().enumerate() {
            slot[comp] = re[site];
        }
    }
    normalize_field(&mut out);
    out
}

fn main() {
    let path = std::env::args().nth(1).expect("checkpoint path");
    let n: usize = std::env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(128);
    let field = load(&path, n);
    // The snapshot's age is not encoded in the file, so label it by the path.
    println!("# Hopf charge vs spectral cutoff: {path}");
    println!("kc=all  H={:.6}", hopf_charge_spectral(&field));
    for &kc in &[2i32, 4, 6, 8, 12, 16, 24, 32, 48, 64] {
        let f = lowpass(&field, kc);
        println!("kc={kc:<3} H={:.6}", hopf_charge_spectral(&f));
    }
}