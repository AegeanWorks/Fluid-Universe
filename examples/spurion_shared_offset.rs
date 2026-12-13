//! Shared-offset audit of the modulus-weighted homogeneous breaking potential.
//! All phases and the shared offset are angles in radians.

const TARGET: [f64; 3] = [2.0 / 9.0, 1.0 / 10.0, 2.0 / 39.0];

fn moduli() -> [f64; 3] {
    [0.5_f64, 5.0 / 8.0, 5.0 / 6.0].map(f64::sqrt)
}

// For each component, the gradient is -(re * sin(offset) + im * cos(offset)).
// Normalize by the positive weight sum so charges can be compared without
// mistaking an overall strength change for improved stationarity.
fn components(q: i32, phases: [f64; 3], radii: [f64; 3]) -> [[f64; 3]; 2] {
    let mut weight_sum = 0.0;
    let mut re = [0.0; 3];
    let mut im = [0.0; 3];
    for a in 0..=q {
        for b in 0..=(q - a) {
            let powers = [a, b, q - a - b];
            let weight: f64 = (0..3).map(|i| radii[i].powi(powers[i])).product();
            let angle: f64 = (0..3).map(|i| f64::from(powers[i]) * phases[i]).sum();
            let (sin, cos) = angle.sin_cos();
            weight_sum += weight;
            for i in 0..3 {
                re[i] += weight * f64::from(powers[i]) * cos;
                im[i] += weight * f64::from(powers[i]) * sin;
            }
        }
    }
    [re.map(|x| x / weight_sum), im.map(|x| x / weight_sum)]
}

// The smallest singular value minimizes the gradient norm over the entire
// offset circle. Compute the determinant as a sum of squared minors to avoid
// subtracting nearly equal entries when the gradient columns are parallel.
fn minimum_gradient([re, im]: [[f64; 3]; 2]) -> f64 {
    let a: f64 = re.iter().map(|v| v * v).sum();
    let b: f64 = re.iter().zip(im).map(|(x, y)| x * y).sum();
    let d: f64 = im.iter().map(|v| v * v).sum();
    let largest = 0.5 * (a + d + (a - d).hypot(2.0 * b));
    if largest == 0.0 {
        return 0.0;
    }
    let det = (re[0] * im[1] - re[1] * im[0]).powi(2)
        + (re[0] * im[2] - re[2] * im[0]).powi(2)
        + (re[1] * im[2] - re[2] * im[1]).powi(2);
    (det / largest).sqrt()
}

fn main() {
    println!("charge,min_normalized_gradient,min_diagonal_control_gradient");
    for q in 1..=6 {
        let minimum = minimum_gradient(components(q, TARGET, moduli()));
        let control = minimum_gradient(components(q, [0.2; 3], moduli()));
        println!("{q},{minimum:.12e},{control:.12e}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Cross-check using finite differences of the original, scalar potential
    // rather than the analytic gradient, on a dense sweep of the offset.
    fn potential(q: i32, theta: [f64; 3], offset: f64) -> f64 {
        let [r, s, t] = moduli();
        let mut v = 0.0;
        let mut sum = 0.0;
        for c in 0..=q {
            for b in 0..=(q - c) {
                let a = q - b - c;
                let weight = r.powi(a) * s.powi(b) * t.powi(c);
                v += weight
                    * (f64::from(a) * theta[0]
                        + f64::from(b) * theta[1]
                        + f64::from(c) * theta[2]
                        + offset)
                        .cos();
                sum += weight;
            }
        }
        v / sum
    }

    #[test]
    fn offset_minimum_agrees_with_independent_sweep() {
        let h = 1e-5;
        for q in 1..=6 {
            let minimum = minimum_gradient(components(q, TARGET, moduli()));
            assert!(minimum > 1e-2);
            let sampled = (0..8192)
                .map(|i| {
                    let offset = f64::from(i) * std::f64::consts::TAU / 8192.0;
                    (0..3)
                        .map(|j| {
                            let mut plus = TARGET;
                            let mut minus = TARGET;
                            plus[j] += h;
                            minus[j] -= h;
                            ((potential(q, plus, offset) - potential(q, minus, offset)) / (2.0 * h))
                                .powi(2)
                        })
                        .sum::<f64>()
                        .sqrt()
                })
                .fold(f64::INFINITY, f64::min);
            assert!((sampled - minimum).abs() < 2e-5, "q={q}: {sampled} vs {minimum}");
            assert!(minimum_gradient(components(q, [0.2; 3], moduli())) < 1e-12);
        }
    }
}
