//! Independent exact Fourier and coefficient audit for signed Koide identities.
// Elements are a+b*sqrt(3)+i*(c+d*sqrt(3)), with integer coefficients.
type Scalar = [i64; 4];
type Linear = [Scalar; 3]; // a, b, d
type Quadratic = [Scalar; 6]; // a^2, b^2, d^2, ab, ad, bd

const ZERO: Scalar = [0, 0, 0, 0];
const ONE: Scalar = [1, 0, 0, 0];
const IMAG: Scalar = [0, 0, 1, 0];
const SQRT3: Scalar = [0, 1, 0, 0];

fn plus(x: Scalar, y: Scalar) -> Scalar { std::array::from_fn(|i| x[i] + y[i]) }
fn scale(x: Scalar, n: i64) -> Scalar { x.map(|v| v * n) }
fn multiply(x: Scalar, y: Scalar) -> Scalar {
    let [a,b,c,d] = x;
    let [e,f,g,h] = y;
    [a*e+3*b*f-c*g-3*d*h, a*f+b*e-c*h-d*g,
     a*g+3*b*h+c*e+3*d*f, a*h+b*g+c*f+d*e]
}

fn linear_product(x: Linear, y: Linear) -> Quadratic {
    let pairs = [(0,0), (1,1), (2,2), (0,1), (0,2), (1,2)];
    pairs.map(|(i,j)| if i == j { multiply(x[i], y[j]) }
        else { plus(multiply(x[i], y[j]), multiply(x[j], y[i])) })
}

fn poly_add(x: Quadratic, y: Quadratic) -> Quadratic {
    std::array::from_fn(|i| plus(x[i], y[i]))
}

fn poly_error(x: Quadratic, y: Quadratic) -> usize {
    x.iter().zip(y).map(|(a,b)| (0..4).filter(|&i| a[i] != b[i]).count()).sum()
}

fn evaluate_poly(p: Quadratic, [a,b,d]: [i64; 3]) -> Scalar {
    let monomials = [a*a, b*b, d*d, a*b, a*d, b*d];
    p.into_iter().zip(monomials).fold(ZERO, |acc, (coefficient, value)|
        plus(acc, scale(coefficient, value)))
}

fn matrix() -> [[Linear; 3]; 3] {
    let a = [ONE, ZERO, ZERO];
    let z = [ZERO, ONE, IMAG];
    let zbar = [ZERO, ONE, scale(IMAG, -1)];
    [[a, z, zbar], [zbar, a, z], [z, zbar, a]]
}

fn eigenvalues() -> [Linear; 3] {
    [[ONE, scale(ONE, 2), ZERO],
     [ONE, scale(ONE, -1), scale(SQRT3, -1)],
     [ONE, scale(ONE, -1), SQRT3]]
}

fn eigen_error(m: [[Linear; 3]; 3], lambda: [Linear; 3]) -> usize {
    // Fourier columns multiplied by 2, so no fractions enter the audit.
    let two = scale(ONE, 2);
    let omega2 = [-1, 0, 0, 1];
    let omega4 = [-1, 0, 0, -1];
    let vectors = [[two, two, two], [two, omega2, omega4], [two, omega4, omega2]];
    let mut mismatches = 0;
    for k in 0..3 {
        for i in 0..3 {
            for variable in 0..3 {
                let mut mv = ZERO;
                for j in 0..3 { mv = plus(mv, multiply(m[i][j][variable], vectors[k][j])); }
                let lv = multiply(lambda[k][variable], vectors[k][i]);
                mismatches += (0..4).filter(|&component| mv[component] != lv[component]).count();
            }
        }
    }
    mismatches
}

fn moments(lambda: [Linear; 3]) -> Quadratic {
    lambda.into_iter().fold([ZERO; 6], |sum, x| poly_add(sum, linear_product(x, x)))
}

fn trace_square(m: [[Linear; 3]; 3]) -> Quadratic {
    let mut trace = [ZERO; 6];
    for i in 0..3 { for j in 0..3 { trace = poly_add(trace, linear_product(m[i][j], m[j][i])); } }
    trace
}

struct Evidence {
    eigen_residual: usize,
    moment_residual: usize,
    koide_residual: usize,
    eigen_control: usize,
    moment_control: usize,
    negative_a_threshold: Scalar,
    off_threshold_control: Scalar,
}

fn audit() -> Evidence {
    let matrix = matrix();
    let lambda = eigenvalues();
    let sum = std::array::from_fn(|i| lambda.iter().fold(ZERO, |acc, x| plus(acc, x[i])));
    let n = moments(lambda);
    let trace = trace_square(matrix);
    let expected_n = [scale(ONE, 3), scale(ONE, 6), scale(ONE, 6), ZERO, ZERO, ZERO];
    let expected_s = [scale(ONE, 3), ZERO, ZERO];
    let s2 = linear_product(sum, sum);
    let delta = std::array::from_fn(|i| plus(scale(n[i], 3), scale(s2[i], -2)));
    let expected_delta = [scale(ONE, -9), scale(ONE, 18), scale(ONE, 18), ZERO, ZERO, ZERO];
    let mut altered = lambda;
    altered[1][2] = ZERO; // Wrong sqrt(3)*d coefficient must be detected.
    Evidence {
        eigen_residual: eigen_error(matrix, lambda),
        moment_residual: poly_error(n, expected_n) + poly_error(trace, expected_n)
            + sum.iter().zip(expected_s).filter(|(x,y)| **x != *y).count(),
        koide_residual: poly_error(delta, expected_delta),
        eigen_control: eigen_error(matrix, altered),
        moment_control: poly_error(moments(altered), trace),
        negative_a_threshold: evaluate_poly(delta, [-2, 1, 1]),
        off_threshold_control: evaluate_poly(delta, [-2, 1, 0]),
    }
}

fn main() {
    let e = audit();
    assert!(e.eigen_residual == 0 && e.moment_residual == 0 && e.koide_residual == 0);
    assert!(e.eigen_control > 0 && e.moment_control > 0);
    assert!(e.negative_a_threshold == ZERO && e.off_threshold_control != ZERO);
    println!("claim_1a: fourier_mismatches={} moment_mismatches={} controls=({}, {})",
        e.eigen_residual, e.moment_residual, e.eigen_control, e.moment_control);
    println!("claim_1c: 3N-2S^2 coefficients=(-9,18,18,0,0,0) coefficient_mismatches={}", e.koide_residual);
    println!("claim_1c_controls: negative_a_threshold={:?} off_threshold={:?}",
        e.negative_a_threshold, e.off_threshold_control);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_fourier_and_moment_identities_detect_altered_inputs() {
        let evidence = audit();
        assert_eq!(evidence.eigen_residual, 0);
        assert_eq!(evidence.moment_residual, 0);
        assert_eq!(evidence.koide_residual, 0);
        assert!(evidence.eigen_control > 0);
        assert!(evidence.moment_control > 0);
        assert_eq!(evidence.negative_a_threshold, ZERO);
        assert_ne!(evidence.off_threshold_control, ZERO);
    }
}
