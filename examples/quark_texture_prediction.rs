//! Mixing bounds from two nearest-neighbor Hermitian mass textures.
//! The masses are inputs; the CKM reference values are only read for comparison.

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};

#[derive(Debug)]
struct Texture {
    a: f64,
    b: f64,
    c: f64,
}

impl Texture {
    // Trace, sum of principal minors and determinant reconstruct
    // [0,a,0; a,0,b; 0,b,c]. Phases on a and b can be rephased away.
    fn from_spectrum([x, y, z]: [f64; 3]) -> Option<Self> {
        let c = x + y + z;
        let a2 = -x * y * z / c;
        let b2 = -(x * y + y * z + z * x) - a2;
        (c.is_finite() && a2.is_finite() && b2.is_finite() && a2 > 0.0 && b2 > 0.0)
            .then(|| Self { a: a2.sqrt(), b: b2.sqrt(), c })
    }

    fn vectors(&self, spectrum: [f64; 3]) -> [[f64; 3]; 3] {
        spectrum.map(|lambda| {
            let v = [self.a / lambda, 1.0, self.b / (lambda - self.c)];
            let norm = v[0].hypot(v[1]).hypot(v[2]);
            v.map(|x| x / norm)
        })
    }
}

// Fix the sign of the heaviest eigenvalue; a common minus sign leaves
// the mass singular values and mixing unchanged.
fn branches([x, y, z]: [f64; 3]) -> impl Iterator<Item = ([f64; 3], Texture)> {
    [[x, y, z], [-x, y, z], [x, -y, z], [-x, -y, z]]
        .into_iter()
        .filter_map(|s| Texture::from_spectrum(s).map(|t| (s, t)))
}

fn tagged([x, y, _]: [f64; 3]) -> &'static str {
    match (x.is_sign_positive(), y.is_sign_positive()) {
        (true, true) => "+++",
        (false, true) => "-++",
        (true, false) => "+-+",
        (false, false) => "--+",
    }
}

fn coefficients(u: [f64; 3], d: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| u[i] * d[i])
}

// With two free relative phases, three complex contributions can be
// aligned for the maximum, or arranged towards the origin for the minimum.
fn phase_bounds(terms: [f64; 3]) -> (f64, f64) {
    let lengths = terms.map(f64::abs);
    let sum = lengths.into_iter().sum::<f64>();
    let largest = lengths.into_iter().fold(0.0, f64::max);
    ((2.0 * largest - sum).max(0.0), sum)
}

fn main() {
    println!("up_signs,down_signs,entry,reference,min_over_phases,max_over_phases,zero_relative_phases,reference_in_interval");
    for (us, up) in branches(up_masses_mz()) {
        for (ds, down) in branches(down_masses_mz()) {
            let u = up.vectors(us);
            let d = down.vectors(ds);
            for (name, i, j, reference) in [
                ("V_us", 0, 1, 0.2243),
                ("V_cb", 1, 2, 0.0422),
                ("V_ub", 0, 2, 0.00394),
            ] {
                let terms = coefficients(u[i], d[j]);
                let (lo, hi) = phase_bounds(terms);
                let fixed = terms.into_iter().sum::<f64>().abs();
                let inside = (lo..=hi).contains(&reference);
                println!("{},{},{name},{reference:.8},{lo:.10},{hi:.10},{fixed:.10},{inside}", tagged(us), tagged(ds));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reconstructed_spectra_and_orthogonality() {
        for masses in [up_masses_mz(), down_masses_mz()] {
            let branches: Vec<_> = branches(masses).collect();
            assert_eq!(branches.len(), 1);
            let (s, t) = &branches[0];
            assert_eq!(tagged(*s), "+-+");
            let vectors = t.vectors(*s);
            for (v, lambda) in vectors.into_iter().zip(*s) {
                let hv = [t.a * v[1], t.a * v[0] + t.b * v[2], t.b * v[1] + t.c * v[2]];
                for (h, x) in hv.into_iter().zip(v) {
                    assert!((h - lambda * x).abs() < 1e-11);
                }
            }
            for (i, u) in vectors.iter().enumerate() {
                for (j, v) in vectors.iter().enumerate() {
                    let dot: f64 = u.iter().zip(v).map(|(a,b)| a*b).sum();
                    assert!((dot - f64::from(i == j)).abs() < 1e-11);
                }
            }
        }
    }

    #[test]
    fn phase_limits_agree_with_independent_grid() {
        let (us, u) = branches(up_masses_mz()).next().unwrap();
        let (ds, d) = branches(down_masses_mz()).next().unwrap();
        let u = u.vectors(us);
        let d = d.vectors(ds);
        const N: usize = 256;
        let phases = std::array::from_fn::<_, N, _>(|i| (std::f64::consts::TAU*i as f64/N as f64).sin_cos());
        for (i, j) in [(0,1), (1,2), (0,2)] {
            let [a,b,c] = coefficients(u[i], d[j]);
            let (bound_lo, bound_hi) = phase_bounds([a,b,c]);
            let mut scan_lo = f64::INFINITY;
            let mut scan_hi = 0.0_f64;
            for (s1,c1) in phases {
                for (s2,c2) in phases {
                    let amp = (a+b*c1+c*c2).hypot(b*s1+c*s2);
                    scan_lo = scan_lo.min(amp);
                    scan_hi = scan_hi.max(amp);
                }
            }
            assert!((scan_lo-bound_lo).abs() < 1e-6);
            assert!((scan_hi-bound_hi).abs() < 1e-12);
        }
    }
}
