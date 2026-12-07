//! What the amplitude rule says geometrically.
//!
//! For the Koide circulant M = a(I + (rho/sqrt2)(P e^{i d} + P^dag e^{-i d}))
//! the Koide quotient is Q = 1/3 + 2|c|^2/(3a^2), so rho^2 = 2|c|^2/a^2 is the
//! ratio of the squared Frobenius norms of the traceless and trace parts of M.
//! The space of real symmetric 3x3 matrices has dimension 6 = 1 + 5 (trace plus
//! traceless). The rule rho^2(n) = 5/(6-n) therefore states that the traceless
//! content per remaining dimension equals 5/(6-n).
//! This example verifies the identity to machine precision and prints the
//! dimension bookkeeping.

type C = (f64, f64);

fn circulant(rho: f64, delta: f64) -> [[C; 3]; 3] {
    let c = rho / 2.0_f64.sqrt();
    let (sd, cd) = (delta.sin(), delta.cos());
    let mut m = [[(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        m[i][i] = (1.0, 0.0);
        m[i][(i + 1) % 3] = (c * cd, c * sd);
        m[i][(i + 2) % 3] = (c * cd, -c * sd);
    }
    m
}

fn norm2(m: &[[C; 3]; 3]) -> f64 {
    m.iter().flatten().map(|z| z.0 * z.0 + z.1 * z.1).sum()
}

fn main() {
    // Measured (rho, delta) per sector: pole leptons, M_Z quarks.
    let measured = [
        ("lepton", 0.9999937289738224_f64, 0.22222462277749924_f64, 1),
        ("down", 1.2441948, 0.1000175, 2),
        ("up", 1.6627080, 0.0518263, 3),
    ];
    println!("# rho^2 versus the traceless/trace Frobenius ratio (dim sym(3) = 6 = 1 + 5)");
    for (name, rho2, delta, n) in measured {
        let rho = rho2.sqrt();
        let m = circulant(rho, -delta);
        let mut trace = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 {
            trace[i][i] = m[i][i];
        }
        let mut traceless = m;
        for i in 0..3 {
            traceless[i][i].0 -= 1.0;
        }
        let ratio = norm2(&traceless) / norm2(&trace);
        println!(
            "{name:6} rho^2={rho2:.9} norm_ratio={ratio:.9} diff={:+.2e} rule_5/(6-n)={:.9} dims=5/{}",
            ratio - rho2,
            5.0 / (6.0 - n as f64),
            6 - n
        );
    }
    // Pure d=3 bookkeeping: m = d(d+1)/2 symmetric components, m-1 traceless.
    let d = 3.0_f64;
    let m = d * (d + 1.0) / 2.0;
    println!("# d=3 dimension count: m=d(d+1)/2={m}, traceless m-1={}", m - 1.0);
    for n in 1..=3 {
        println!(
            "n={n} rho^2=(m-1)/(m-n)={:.9}",
            (m - 1.0) / (m - n as f64)
        );
    }
    println!("# d=3 phase forms");
    println!("delta(1)=2/d^2={:.9}", 2.0 / (d * d));
    println!("delta(2)=1/(d^2+1)={:.9}", 1.0 / (d * d + 1.0));
    println!("delta(3)=2/(d(d^2+d+1))={:.9}", 2.0 / (d * (d * d + d + 1.0)));
    println!("# rule values");
    for n in 1..=3 {
        let rho2 = 5.0 / (6.0 - n as f64);
        let delta = match n { 1 => 2.0 / 9.0, 2 => 0.1, _ => 2.0 / 39.0 };
        let m = circulant(rho2.sqrt(), -delta);
        let mut trace = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { trace[i][i] = m[i][i]; }
        let mut traceless = m;
        for i in 0..3 { traceless[i][i].0 -= 1.0; }
        let ratio = norm2(&traceless) / norm2(&trace);
        println!("n={n} rho^2={rho2:.9} norm_ratio={ratio:.9} Q={:.9}", (1.0 + ratio) / 3.0);
    }
}
