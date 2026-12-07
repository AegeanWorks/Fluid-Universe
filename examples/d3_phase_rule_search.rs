//! Is the phase triple expressible by a simple rational rule of n?
//! The Q values are matched uniquely by (11-n)/(18-3n). This test asks whether
//! the three Koide phases delta(n) = 0.2222246, 0.1000175, 0.0518263 admit a
//! rational function (pn+q)/(rn+s) of comparable simplicity, at the measured
//! precision and at looser tolerances.

fn gcd(a: i64, b: i64) -> i64 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 { let t = a % b; a = b; b = t; }
    a
}

fn count(m: i64, tol: [f64; 3], label: &str) {
    let target = [0.22222462277749924_f64, 0.1000175, 0.0518263];
    let mut hits = 0usize;
    let mut best: Option<(u32, String)> = None;
    for p in -m..=m {
        for q in -m..=m {
            for r in 1..=m {
                for s in -m..=m {
                    if gcd(gcd(p, q), gcd(r, s)) != 1 { continue; }
                    let mut v = [0.0_f64; 3];
                    let mut ok = true;
                    for n in 1..=3i64 {
                        let d = (r * n + s) as f64;
                        if d == 0.0 { ok = false; break; }
                        v[(n - 1) as usize] = (p * n + q) as f64 / d;
                    }
                    if !ok { continue; }
                    if (0..3).all(|i| (v[i] / target[i] - 1.0).abs() <= tol[i]) {
                        hits += 1;
                        let c = (p.abs() + q.abs() + r.abs() + s.abs()) as u32;
                        if best.as_ref().map_or(true, |b| c < b.0) {
                            best = Some((c, format!("({p}n{q:+})/({r}n{s:+}) -> {:.7}/{:.7}/{:.7}", v[0], v[1], v[2])));
                        }
                    }
                }
            }
        }
    }
    println!("{label}: hits={hits}");
    if let Some((c, s)) = best {
        println!("   simplest complexity={c} {s}");
    }
}

fn main() {
    let tight = [1.0e-5, 1.0e-3, 1.0e-3];
    let loose = [1.0e-2, 1.0e-2, 1.0e-2];
    count(20, tight, "|coeff|<=20 tight");
    count(40, tight, "|coeff|<=40 tight");
    count(40, loose, "|coeff|<=40 loose 1%");
    // The known rational interpolant through the three phases.
    let interp = |n: f64| (46.0 - 8.0 * n) / (129.0 * n + 42.0);
    println!("interpolant (46-8n)/(129n+42): {:.7}/{:.7}/{:.7}", interp(1.0), interp(2.0), interp(3.0));
}
