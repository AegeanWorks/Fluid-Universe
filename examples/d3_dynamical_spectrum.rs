//! Does a d=3 dynamical spectrum produce the Koide shapes?
//!
//! Model: three sites (the three sectors) with two orbitals each, six modes.
//! The single-particle Hamiltonian is translation invariant (hopping t, flux
//! phi, orbital splitting Delta), so its eigenstates are momentum modes
//! k = 0, 2 pi/3, 4 pi/3 with two orbitals each. A free-fermion ground state
//! fills the lowest modes, so the number-density matrix is
//!   M_ij = (1/3) sum_k n_k e^{i k (i-j)},   n_k in {0,1,2},   sum n_k = N,
//! i.e. a circulant with a = N/3 and c = (1/3) sum_k n_k omega^k.
//! The Koide amplitude and phase follow from (a, c). This enumerates every
//! filling and reports the (Q, delta) spectrum, comparing it with the required
//! (2/3, 3/4, 8/9) and (2/9, 1/10, 2/39).

use std::f64::consts::TAU;

fn main() {
    let target_q = [2.0 / 3.0, 3.0 / 4.0, 8.0 / 9.0];
    let target_d = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut seen: Vec<(f64, f64, i32, [i32; 3])> = Vec::new();
    for n0 in 0..=2i32 {
        for n1 in 0..=2i32 {
            for n2 in 0..=2i32 {
                let n = [n0, n1, n2];
                let total: i32 = n.iter().sum();
                if total == 0 { continue; }
                // c = (1/3) sum n_k omega^k
                let mut re = 0.0;
                let mut im = 0.0;
                for k in 0..3 {
                    let th = TAU * k as f64 / 3.0;
                    re += n[k] as f64 * th.cos();
                    im += n[k] as f64 * th.sin();
                }
                re /= 3.0;
                im /= 3.0;
                let a = total as f64 / 3.0;
                let c2 = re * re + im * im;
                let rho2 = 2.0 * c2 / (a * a);
                let q = (1.0 + rho2) / 3.0;
                let mut d = im.atan2(re);
                while d > std::f64::consts::PI / 3.0 { d -= TAU / 3.0; }
                while d <= -std::f64::consts::PI / 3.0 { d += TAU / 3.0; }
                let d = d.abs();
                // deduplicate by (q, d) rounded
                if !seen.iter().any(|(qq, dd, _, _)| (qq - q).abs() < 1e-9 && (dd - d).abs() < 1e-9) {
                    seen.push((q, d, total, n));
                }
            }
        }
    }
    seen.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    println!("# filling  Q        delta    | nearest required Q  deviation");
    for (q, d, total, n) in &seen {
        let mut best = (f64::INFINITY, 0.0_f64);
        for t in target_q {
            let e = (q - t).abs();
            if e < best.0 { best = (e, t); }
        }
        println!("  {:?} N={}  Q={:.6} delta={:.6} | nearest {:.6} dev {:.4}", n, total, q, d, best.1, best.0);
    }
    // Is every required Q present?
    println!("# required Q {:?}", target_q);
    println!("# required delta {:?}", target_d);
}
