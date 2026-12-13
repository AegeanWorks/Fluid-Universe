//! Outward-rounded enclosures for the fixed nearest-neighbor texture.
use super::{branches, down_masses_mz, up_masses_mz};
use std::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug)]
struct I {
    lo: f64,
    hi: f64,
}

impl I {
    fn point(x: f64) -> Self { Self { lo: x, hi: x } }
    fn enclose(lo: f64, hi: f64) -> Self {
        Self { lo: lo.next_down(), hi: hi.next_up() }
    }
    fn sqrt(self) -> Self {
        assert!(self.lo >= 0.0);
        Self::enclose(self.lo.sqrt(), self.hi.sqrt())
    }
    fn abs(self) -> Self {
        let lo = if self.lo <= 0.0 && self.hi >= 0.0 { 0.0 } else { self.lo.abs().min(self.hi.abs()) };
        Self { lo, hi: self.lo.abs().max(self.hi.abs()) }
    }
    fn square(self) -> Self {
        let a = self.abs();
        let mut result = Self::enclose(a.lo*a.lo, a.hi*a.hi);
        result.lo = result.lo.max(0.0);
        result
    }
}

impl Add for I {
    type Output = Self;
    fn add(self, b: Self) -> Self { Self::enclose(self.lo + b.lo, self.hi + b.hi) }
}
impl Neg for I {
    type Output = Self;
    fn neg(self) -> Self { Self { lo: -self.hi, hi: -self.lo } }
}
impl Sub for I {
    type Output = Self;
    fn sub(self, b: Self) -> Self { self + -b }
}
impl Mul for I {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let p = [self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi];
        Self::enclose(p.into_iter().fold(f64::INFINITY, f64::min),
                      p.into_iter().fold(f64::NEG_INFINITY, f64::max))
    }
}
impl Div for I {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        assert!(b.lo > 0.0 || b.hi < 0.0);
        self * Self::enclose(1.0 / b.hi, 1.0 / b.lo)
    }
}

fn middle_mass(mass: f64, i: usize, tiles: usize) -> I {
    // tiles is a power of two; both fraction endpoints are exactly dyadic.
    assert!(tiles.is_power_of_two());
    I::enclose(mass, mass) * I { lo: 0.5 + i as f64 / tiles as f64,
                         hi: 0.5 + (i+1) as f64 / tiles as f64 }
}

fn texture_vectors(masses: [f64; 3], y: I) -> [[I; 3]; 3] {
    let x = I::enclose(masses[0], masses[0]);
    let z = I::enclose(masses[2], masses[2]);
    // All sign branches with the heaviest eigenvalue positive have C > 0.
    // A² excludes zero or two light minus signs. For (-x,y,z), B²
    // has the wrong sign because each pairwise sum is positive.
    assert!(0.0 < x.lo && x.hi < y.lo && (x+y).hi < z.lo);
    let c = x-y+z;
    let a = (x*y*z/c).sqrt();
    let b = ((y-x)*(x+z)*(z-y)/c).sqrt();
    let normed = |lambda, delta| {
        let v = [a/lambda, I::point(1.0), b/delta];
        let n = (v[0].square() + v[1].square() + v[2].square()).sqrt();
        v.map(|a| a/n)
    };
    // Use the simplified differences lambda-C to avoid interval cancellation.
    [normed(x, y-z), normed(-y, -(x+z)), normed(z, y-x)]
}

fn bound_box(tiles: usize) -> (usize, usize, usize, f64) {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let [cap, lower_cb, lower_ub] = [0.0432, 0.0412, 0.00294].map(|x| I::enclose(x, x));
    let bottoms: Vec<_> = (0..tiles).map(|j| texture_vectors(down, middle_mass(down[1], j, tiles))[2]).collect();
    let (mut cb_excluded, mut ub_excluded, mut unresolved, mut worst) = (0, 0, 0, 0.0_f64);
    for i in 0..tiles {
        let y = middle_mass(up[1], i, tiles);
        let [u, c, _] = texture_vectors(up, y);
        // This point value only chooses alpha. The bound holds for any
        // exact real alpha, so alpha need not enclose a coefficient ratio.
        let (s, nominal) = branches([up[0], up[1]*(0.5+(i as f64+0.5)/tiles as f64), up[2]]).next().unwrap();
        let uv = nominal.vectors(s);
        let alpha = I::point(uv[0][1] / uv[1][1]);
        for d in &bottoms {
            let cb: [I; 3] = std::array::from_fn(|k| (c[k]*d[k]).abs());
            let sum = cb[0]+cb[1]+cb[2];
            let lower = (I::point(2.0)*cb[0] - sum).lo
                .max((I::point(2.0)*cb[1] - sum).lo)
                .max((I::point(2.0)*cb[2] - sum).lo);
            if lower > cap.hi || sum.hi < lower_cb.lo {
                cb_excluded += 1;
            } else {
                let error: [I; 3] = std::array::from_fn(|k| ((u[k]-alpha*c[k])*d[k]).abs());
                let ub = (alpha.abs()*cap+error[0]+error[1]+error[2]).hi;
                worst = worst.max(ub);
                if ub < lower_ub.lo { ub_excluded += 1; } else { unresolved += 1; }
            }
        }
    }
    (cb_excluded, ub_excluded, unresolved, worst)
}

pub fn run() {
    println!("tiles_per_axis,cb_excluded,ub_excluded,unresolved,max_ub_bound_after_cb_filter");
    for n in [64, 128, 256, 512, 1024] {
        let (cb, ub, remaining, worst) = bound_box(n);
        println!("{n},{cb},{ub},{remaining},{worst:.12}");
        if remaining == 0 { break; }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_vectors_contain_independently_evaluated_endpoints() {
        for m in [up_masses_mz(), down_masses_mz()] {
            for i in 0..16 {
                let y = middle_mass(m[1], i, 16);
                let bounds = texture_vectors(m, y);
                for fraction in [0.5+i as f64/16.0, 0.5+(i+1) as f64/16.0] {
                    let (s, t) = branches([m[0], m[1]*fraction, m[2]]).next().unwrap();
                    for (actual, expected) in t.vectors(s).into_iter().flatten().zip(bounds.into_iter().flatten()) {
                        assert!((expected.lo..=expected.hi).contains(&actual));
                    }
                }
            }
        }
    }
}
