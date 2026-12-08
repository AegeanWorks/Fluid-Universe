//! Selection principle: are the three phases the crossed exponents of ONE
//! four-point function?
//!
//! For a single correlator with fields of weights h_a, h_b, h_c the three
//! crossed monodromy exponents are
//!   e1 = h_a + h_b - h_c,  e2 = h_b + h_c - h_a,  e3 = h_c + h_a - h_b,
//! so the phases determine the weights uniquely:
//!   h_a = (e2+e3)/2, h_b = (e1+e3)/2, h_c = (e1+e2)/2.
//! This example computes those weights for e = (2/9, 1/10, 2/39) and checks
//! whether they are conformal weights of SU(7)_1163 primaries,
//! h = C2/(k+N), over a large enumeration of representations.

const N: usize = 7;
const K: f64 = 1163.0;

fn inv_cartan() -> [[f64; 6]; 6] {
    let mut a = [[0.0_f64; 6]; 6];
    for i in 1..=6 {
        for j in 1..=6 {
            a[i - 1][j - 1] = i.min(j) as f64 - (i * j) as f64 / N as f64;
        }
    }
    a
}

fn q_form(l: &[i64; 6], a: &[[f64; 6]; 6]) -> f64 {
    let mut q = 0.0;
    for i in 0..6 {
        for j in 0..6 {
            q += a[i][j] * l[i] as f64 * l[j] as f64;
            q += 2.0 * a[i][j] * l[i] as f64;
        }
    }
    q
}

fn main() {
    let a = inv_cartan();
    let fund = [1i64, 0, 0, 0, 0, 0];
    let c2_fund = (N as f64 * N as f64 - 1.0) / (2.0 * N as f64);
    let scale = c2_fund / q_form(&fund, &a);
    println!("# scale factor {:.9} (C2(fund)={:.6})", scale, scale * q_form(&fund, &a));

    let e = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let ha = (e[1] + e[2]) / 2.0;
    let hb = (e[0] + e[2]) / 2.0;
    let hc = (e[0] + e[1]) / 2.0;
    println!("# required weights: h = ({:.9}, {:.9}, {:.9})", ha, hb, hc);
    let c2 = [1170.0 * ha, 1170.0 * hb, 1170.0 * hc];
    println!("# required Casimirs: C2 = ({:.6}, {:.6}, {:.6})", c2[0], c2[1], c2[2]);

    let lmax = 6i64;
    let mut hits = [0usize; 3];
    let mut best = [(f64::INFINITY, [0i64; 6]); 3];
    let mut count = 0usize;
    for a1 in 0..=lmax {
        for a2 in 0..=lmax {
            for a3 in 0..=lmax {
                for a4 in 0..=lmax {
                    for a5 in 0..=lmax {
                        for a6 in 0..=lmax {
                            let l = [a1, a2, a3, a4, a5, a6];
                            let c2v = scale * q_form(&l, &a);
                            count += 1;
                            for t in 0..3 {
                                let d = (c2v - c2[t]).abs();
                                if d < 1e-6 { hits[t] += 1; }
                                if d < best[t].0 { best[t] = (d, l); }
                            }
                        }
                    }
                }
            }
        }
    }
    println!("# representations enumerated: {}", count);
    for t in 0..3 {
        println!("# target C2={:.4}: exact matches {} ; closest deviation {:.3e} at labels {:?}",
            c2[t], hits[t], best[t].0, best[t].1);
    }
}
