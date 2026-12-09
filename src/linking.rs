//! Linking number of two closed polygons: the core of the preimage-linking
//! estimator specified in `paper/z3_preimage_linking_spec.md`.
//!
//! The Gauss double integral
//!   Lk = (1 / 4 pi) oint oint (r1 - r2) . (dr1 x dr2) / |r1 - r2|^3
//! is evaluated on segment midpoints. For closed, non-intersecting curves it is
//! an integer; the integer check is the estimator's first control, because a
//! non-integer result means the geometry is wrong and every later number would
//! be confident nonsense.

/// One closed polygon as a list of vertices, implicitly closed.
pub type Loop = Vec<[f64; 3]>;

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] }
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
fn norm(a: [f64; 3]) -> f64 { dot(a, a).sqrt() }

/// Segment midpoints and difference vectors of a closed polygon.
fn segments(p: &[[f64; 3]]) -> Vec<([f64; 3], [f64; 3])> {
    let n = p.len();
    (0..n)
        .map(|i| {
            let a = p[i];
            let b = p[(i + 1) % n];
            let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
            (mid, sub(b, a))
        })
        .collect()
}

/// Gauss linking number of two closed polygons.
pub fn linking_number(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    assert!(a.len() >= 3 && b.len() >= 3, "degenerate polygon");
    let sa = segments(a);
    let sb = segments(b);
    let mut sum = 0.0;
    for (ra, dra) in &sa {
        for (rb, drb) in &sb {
            let d = sub(*ra, *rb);
            let r = norm(d);
            if r < 1e-9 {
                continue;
            }
            sum += dot(d, cross(*dra, *drb)) / (r * r * r);
        }
    }
    sum / (4.0 * std::f64::consts::PI)
}

/// A circle of radius `radius` in the plane spanned by `u` and `v`, centred at `c`.
pub fn circle(c: [f64; 3], u: [f64; 3], v: [f64; 3], radius: f64, n: usize) -> Loop {
    (0..n)
        .map(|i| {
            let th = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
            let (s, co) = th.sin_cos();
            [
                c[0] + radius * (co * u[0] + s * v[0]),
                c[1] + radius * (co * u[1] + s * v[1]),
                c[2] + radius * (co * u[2] + s * v[2]),
            ]
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_linked_circles_give_one() {
        // Hopf link: A is the unit circle in the z = 0 plane; B is a circle in the
        // yz-plane centred at (0, 1, 0), which threads A's disk exactly once.
        // (Two circles in perpendicular planes through the origin *intersect*, so
        // their linking number is zero - the first version of this test was wrong.)
        let a = circle([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, 200);
        let b = circle([0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0, 200);
        let lk = linking_number(&a, &b);
        assert!((lk.abs() - 1.0).abs() < 0.02, "linking {lk}");
    }

    #[test]
    fn separated_circles_give_zero() {
        let a = circle([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, 200);
        let b = circle([5.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0, 200);
        let lk = linking_number(&a, &b);
        assert!(lk.abs() < 0.02, "linking {lk}");
    }

    #[test]
    fn orientation_reverses_the_sign() {
        let a = circle([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, 160);
        let b = circle([0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0, 160);
        let mut reversed = b.clone();
        reversed.reverse();
        let (l1, l2) = (linking_number(&a, &b), linking_number(&a, &reversed));
        assert!(l1.signum() != l2.signum(), "{l1} vs {l2}");
        assert!((l1 + l2).abs() < 0.02, "{l1} + {l2}");
    }

    #[test]
    fn symmetry_is_exact() {
        let a = circle([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], 1.0, 120);
        let b = circle([0.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0, 120);
        let (l1, l2) = (linking_number(&a, &b), linking_number(&b, &a));
        assert!((l1 - l2).abs() < 1e-9, "{l1} vs {l2}");
    }
}