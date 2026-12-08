//! Is the integer label n = 1, 2, 3 derived, or is it the data ordering?
//!
//! The rule Q(n) = (n+1)^2/(6n) uses n as an ordinal. This example asks whether
//! the framework supplies a discrete invariant that singles out (1, 2, 3) in
//! the Q ordering (lepton -> 1, down -> 2, up -> 3), independently of the
//! measured Q values, and whether such an assignment fixes the phases.
//!
//! Part 1: the canonical SU(7)_1163 witnesses and their discrete invariants:
//!   boxes (sum of Dynkin labels), number of nonzero labels, largest label,
//!   the integer conformal numerator T = N a - boxes^2, the braiding numerator
//!   |T - 2(N^2-1)|, and the quantum dimension.
//! Part 2: derived integer triples (boxes mod m, gcd with k+N, quotients) are
//!   compared with (1, 2, 3). The rank construction is noted as tautological.
//! Part 3: can n fix the phases? A one-parameter rule A n^p is fitted and its
//!   error reported; the unique three-parameter rule is recalled.

use std::f64::consts::PI;

const N: usize = 7;
const K: i64 = 1163;

fn rows(dynkin: &[i64]) -> Vec<i64> {
    let mut r = vec![0i64; N];
    let mut acc = 0;
    for i in (0..N - 1).rev() { acc += dynkin[i]; r[i] = acc; }
    r
}

fn boxes(dynkin: &[i64]) -> i64 { dynkin.iter().sum() }

fn conf_num(dynkin: &[i64]) -> i64 {
    let r = rows(dynkin);
    let b: i64 = r.iter().sum();
    let a: i64 = r.iter().enumerate()
        .map(|(i, row)| row * (row + N as i64 + 1 - 2 * (i as i64 + 1)))
        .sum();
    N as i64 * a - b * b
}

fn quantum_dim(dynkin: &[i64]) -> f64 {
    let r = rows(dynkin);
    let m = (K + N as i64) as f64;
    let mut d = 1.0;
    for i in 0..N {
        for j in i + 1..N {
            d *= (PI * ((r[i] - r[j]) as f64 + (j - i) as f64) / m).sin()
                / (PI * (j - i) as f64 / m).sin();
        }
    }
    d
}

fn main() {
    let wit: [&[i64]; 3] = [
        &[0, 0, 2, 11, 2, 1], // 2/3, phase 2/9 (lepton, Q order 1)
        &[0, 0, 3, 6, 0, 1],  // 3/4, phase 1/10 (down, Q order 2)
        &[0, 0, 0, 6, 0, 0],  // 8/9, phase 2/39 (up, Q order 3)
    ];
    println!("# canonical witnesses in the Q ordering (lepton, down, up):");
    let mut bx = [0i64; 3];
    let mut nz = [0i64; 3];
    let mut mx = [0i64; 3];
    let mut t = [0i64; 3];
    let mut braid = [0i64; 3];
    let mut d = [0.0_f64; 3];
    for i in 0..3 {
        bx[i] = boxes(wit[i]);
        nz[i] = wit[i].iter().filter(|v| **v != 0).count() as i64;
        mx[i] = *wit[i].iter().max().unwrap();
        t[i] = conf_num(wit[i]);
        braid[i] = (t[i] - 2 * (N as i64 * N as i64 - 1)).abs();
        d[i] = quantum_dim(wit[i]);
        println!("#   witness {i}: dynkin {:?}", wit[i]);
        println!("#     boxes {bx0}, nonzero {nz0}, max {mx0}, T {t0}, braid {b0}, d {d0:.3e}",
            bx0 = bx[i], nz0 = nz[i], mx0 = mx[i], t0 = t[i], b0 = braid[i], d0 = d[i]);
    }
    // the braiding numerators must reproduce the phases
    for i in 0..3 {
        let delta = braid[i] as f64 / (2.0 * N as f64 * (K + N as i64) as f64);
        println!("#   witness {i}: braid/(2 N (k+N)) = {:.9}", delta);
    }

    // ---- Part 2: derived integers against (1, 2, 3).
    let targets = [1i64, 2, 3];
    let mut candidates: Vec<(String, [i64; 3])> = Vec::new();
    candidates.push(("boxes".into(), bx));
    candidates.push(("nonzero labels".into(), nz));
    candidates.push(("max label".into(), mx));
    for m in 2i64..=12 {
        candidates.push((format!("boxes mod {m}"), [bx[0] % m, bx[1] % m, bx[2] % m]));
    }
    let g = |a: i64, b: i64| { let (mut x, mut y) = (a.abs(), b.abs()); while y != 0 { let z = x % y; x = y; y = z; } x };
    candidates.push(("gcd(boxes, k+N)".into(), [g(bx[0], K + N as i64), g(bx[1], K + N as i64), g(bx[2], K + N as i64)]));
    candidates.push(("floor(boxes/6)".into(), [bx[0] / 6, bx[1] / 6, bx[2] / 6]));
    candidates.push(("ceil(boxes/6)".into(), [(bx[0] + 5) / 6, (bx[1] + 5) / 6, (bx[2] + 5) / 6]));
    candidates.push(("boxes/boxes_min".into(), [bx[0] / bx[2], bx[1] / bx[2], bx[2] / bx[2]]));
    let mut hits = 0usize;
    for (name, v) in candidates.iter() {
        let yes = v == &targets;
        if yes { hits += 1; println!("#   MATCH: {name} -> {v:?}"); }
        else if v == &[3i64, 2, 1] { println!("#   reversed only: {name} -> {v:?}"); }
    }
    println!("# Part 2: candidate integer invariants yielding (1,2,3): {hits} of {}", candidates.len());
    println!("#   the rank construction (n = rank of boxes) gives 1,2,3 by definition for any three numbers");

    // ---- Part 3: can n fix the phases?
    let dn: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let (mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..3 {
        let x = ((i + 1) as f64).ln();
        let y = dn[i].ln();
        sx += x; sy += y; sxx += x * x; sxy += x * y;
    }
    let slope = (3.0 * sxy - sx * sy) / (3.0 * sxx - sx * sx);
    let intercept = (sy - slope * sx) / 3.0;
    let mut worst = 0.0_f64;
    for i in 0..3 {
        let pred = intercept.exp() * ((i + 1) as f64).powf(slope);
        worst = worst.max(((pred - dn[i]) / dn[i]).abs());
    }
    println!("# Part 3: one-parameter phase rule A n^p: A={:.4}, p={:.3}, worst relative error {:.3}",
        intercept.exp(), slope, worst);
    println!("#   the unique three-parameter rule 2/(4n^2-n+6) fits exactly: three parameters for three values");
    println!("# verdict: no discrete invariant of the framework yields (1,2,3) in the Q ordering except the");
    println!("#   tautological rank; and n cannot fix the phases, which need three parameters of their own.");
}
