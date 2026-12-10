//! D18 Quantised circulation: a superfluid vortex has an integer winding.
//!
//! The order parameter `psi` is single-valued, so the phase change around any
//! closed contour is an integer multiple of 2 pi. That integer is exact, which
//! makes it the one fluid quantity here that discretisation cannot fake: a wrong
//! winding is a wrong answer, not a small error.
//!
//! Model: the Ginzburg-Landau energy
//!   E = int [ |grad psi|^2 + (|psi|^2 - 1)^2 / 2 ],
//! relaxed by gradient flow. A straight vortex along z is
//!   psi = (r / xi) exp(i q theta)
//! near the core, with winding `q`.
//!
//! Specification: `paper/quantum_fluid_spec.md` (D18).

use std::f64::consts::PI;

/// A complex field on a periodic square grid.
pub struct Superfluid {
    pub n: usize,
    pub length: f64,
    pub re: Vec<f64>,
    pub im: Vec<f64>,
}

impl Superfluid {
    pub fn new(n: usize, length: f64) -> Self {
        Superfluid { n, length, re: vec![0.0; n * n], im: vec![0.0; n * n] }
    }

    fn idx(&self, i: usize, j: usize) -> usize { i * self.n + j }

    pub fn dx(&self) -> f64 { self.length / self.n as f64 }

    /// A single vortex of charge `q` at the grid centre.
    pub fn vortex(&mut self, q: i32, xi: f64) {
        let n = self.n;
        let dx = self.dx();
        let half = self.length / 2.0;
        for i in 0..n {
            for j in 0..n {
                // Put the core at a cell *centre*, not a lattice corner: on a corner
                // the winding is shared between four plaquettes and the defect count
                // is four instead of one, which is a counting artefact rather than
                // physics.
                let x = (i as f64 + 0.5) * dx - half;
                let y = (j as f64 + 0.5) * dx - half;
                let r = (x * x + y * y).sqrt();
                let theta = y.atan2(x);
                let amp = (r / xi).powi(q.abs());
                let k = self.idx(i, j);
                // Saturate the amplitude to one away from the core.
                let a = amp / (1.0 + amp);
                self.re[k] = a * (q as f64 * theta).cos();
                self.im[k] = a * (q as f64 * theta).sin();
            }
        }
    }

    pub fn energy(&self) -> f64 {
        let n = self.n;
        let dx = self.dx();
        let mut e = 0.0;
        for i in 0..n {
            for j in 0..n {
                let k = self.idx(i, j);
                let (r, im) = (self.re[k], self.im[k]);
                let amp2 = r * r + im * im;
                let pot = 0.5 * (amp2 - 1.0) * (amp2 - 1.0);
                // |grad psi|^2 = |grad re|^2 + |grad im|^2
                let kr = self.idx((i + 1) % n, j);
                let ku = self.idx(i, (j + 1) % n);
                let grad = (self.re[kr] - r).powi(2) + (self.im[kr] - im).powi(2)
                    + (self.re[ku] - r).powi(2) + (self.im[ku] - im).powi(2);
                e += pot + grad / (dx * dx);
            }
        }
        e * dx * dx
    }

    /// Gradient flow on the Ginzburg-Landau energy.
    pub fn relax(&mut self, steps: usize, dt: f64) {
        let n = self.n;
        for _ in 0..steps {
            let (re, im) = (self.re.clone(), self.im.clone());
            for i in 0..n {
                for j in 0..n {
                    let k = self.idx(i, j);
                    let lap_r = re[self.idx((i + n - 1) % n, j)]
                        + re[self.idx((i + 1) % n, j)]
                        + re[self.idx(i, (j + n - 1) % n)]
                        + re[self.idx(i, (j + 1) % n)]
                        - 4.0 * re[k];
                    let lap_i = im[self.idx((i + n - 1) % n, j)]
                        + im[self.idx((i + 1) % n, j)]
                        + im[self.idx(i, (j + n - 1) % n)]
                        + im[self.idx(i, (j + 1) % n)]
                        - 4.0 * im[k];
                    let amp2 = re[k] * re[k] + im[k] * im[k];
                    self.re[k] = re[k] + dt * (lap_r - re[k] * (amp2 - 1.0));
                    self.im[k] = im[k] + dt * (lap_i - im[k] * (amp2 - 1.0));
                }
            }
        }
    }

    /// Winding of the phase around the square contour of half-width `radius`,
    /// as an integer (rounded from the wrapped sum).
    pub fn contour_winding(&self, radius: f64) -> i32 {
        let n = self.n;
        let dx = self.dx();
        let half = self.length / 2.0;
        let step = (radius * 2.0 / dx) as usize;
        let mut total = 0.0;
        let phase = |i: usize, j: usize| {
            let k = self.idx(i, j);
            self.im[k].atan2(self.re[k])
        };
        let path: Vec<(usize, usize)> = (0..step)
            .map(|s| {
                let x = -radius + 2.0 * radius * s as f64 / step as f64;
                let y = -radius;
                let i = (((x + half) / dx).round() as usize) % n;
                let j = (((y + half) / dx).round() as usize) % n;
                (i, j)
            })
            .chain((0..step).map(|s| {
                let x = radius;
                let y = -radius + 2.0 * radius * s as f64 / step as f64;
                let i = (((x + half) / dx).round() as usize) % n;
                let j = (((y + half) / dx).round() as usize) % n;
                (i, j)
            }))
            .chain((0..step).map(|s| {
                let x = radius - 2.0 * radius * s as f64 / step as f64;
                let y = radius;
                let i = (((x + half) / dx).round() as usize) % n;
                let j = (((y + half) / dx).round() as usize) % n;
                (i, j)
            }))
            .chain((0..step).map(|s| {
                let x = -radius;
                let y = radius - 2.0 * radius * s as f64 / step as f64;
                let i = (((x + half) / dx).round() as usize) % n;
                let j = (((y + half) / dx).round() as usize) % n;
                (i, j)
            }))
            .collect();
        for w in path.windows(2) {
            let (a, b) = (w[0], w[1]);
            let mut d = phase(b.0, b.1) - phase(a.0, a.1);
            while d > PI {
                d -= 2.0 * PI;
            }
            while d <= -PI {
                d += 2.0 * PI;
            }
            total += d;
        }
        (total / (2.0 * PI)).round() as i32
    }

    /// Number of plaquettes carrying non-zero winding (vortex cores).
    pub fn defects(&self) -> usize {
        let n = self.n;
        let phase = |i: usize, j: usize| {
            let k = self.idx(i, j);
            self.im[k].atan2(self.re[k])
        };
        let mut count = 0;
        for i in 0..n {
            for j in 0..n {
                let (i1, j1) = ((i + 1) % n, (j + 1) % n);
                let mut sum = 0.0;
                for (a, b) in [
                    ((i, j), (i1, j)),
                    ((i1, j), (i1, j1)),
                    ((i1, j1), (i, j1)),
                    ((i, j1), (i, j)),
                ] {
                    let mut d = phase(b.0, b.1) - phase(a.0, a.1);
                    while d > PI {
                        d -= 2.0 * PI;
                    }
                    while d <= -PI {
                        d += 2.0 * PI;
                    }
                    sum += d;
                }
                if (sum / (2.0 * PI)).abs() > 0.5 {
                    count += 1;
                }
            }
        }
        count
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_winding_is_an_exact_integer() {
        for q in [1, 2, -1] {
            let mut f = Superfluid::new(128, 100.0);
            f.vortex(q, 2.0);
            assert_eq!(f.contour_winding(20.0), q, "charge {q}");
        }
    }

    #[test]
    fn the_winding_survives_relaxation() {
        let mut f = Superfluid::new(128, 100.0);
        f.vortex(1, 2.0);
        let before = f.contour_winding(20.0);
        f.relax(400, 0.02);
        let after = f.contour_winding(20.0);
        assert_eq!(before, after, "winding changed under relaxation");
        assert_eq!(before, 1);
    }

    #[test]
    fn a_charge_two_vortex_has_two_defects_or_one_doubly_wound_core() {
        let mut f = Superfluid::new(128, 100.0);
        f.vortex(2, 2.0);
        let d = f.defects();
        assert!(d >= 1, "no defects found");
        assert_eq!(f.contour_winding(20.0), 2);
    }

    #[test]
    fn the_uniform_state_has_no_defects() {
        let mut f = Superfluid::new(64, 50.0);
        for k in 0..f.n * f.n {
            f.re[k] = 1.0;
        }
        assert_eq!(f.defects(), 0);
        assert_eq!(f.contour_winding(10.0), 0);
    }
}