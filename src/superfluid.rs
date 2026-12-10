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

    /// Vortex cores: local minima of `|psi|` below `amp_threshold`, merged when
    /// adjacent. This replaces plaquette counting for the *number* of cores: on a
    /// lattice a single core spreads its winding over the plaquettes that touch it,
    /// so the plaquette count is four at any charge and any placement.
    /// Grid distance between two sites, minimum image.
    fn grid_distance(&self, a: (usize, usize), b: (f64, f64)) -> f64 {
        let n = self.n as f64;
        let d1 = (a.0 as f64 - b.0).abs();
        let d2 = (a.1 as f64 - b.1).abs();
        (d1.min(n - d1) * d1.min(n - d1) + d2.min(n - d2) * d2.min(n - d2)).sqrt()
    }

    /// Core candidates restricted to a window around `centre` (grid units).
    ///
    /// `cores` finds local amplitude minima over the whole box, and on a
    /// periodic domain the `(r/xi)^2` profile puts spurious minima at the
    /// wrap-around corners (measured: two cores 70.2 units apart in a
    /// 100-unit box, with constant separation while the energy fell 255.7 ->
    /// 183.6). This variant adds a window so a split question is asked about
    /// the vortex rather than about the domain.
    pub fn cores_within(
        &self,
        amp_threshold: f64,
        centre: (f64, f64),
        radius: f64,
    ) -> Vec<(usize, usize)> {
        self.cores(amp_threshold)
            .into_iter()
            .filter(|&c| self.grid_distance(c, centre) <= radius) // centre is in grid units
            .collect()
    }

    pub fn cores(&self, amp_threshold: f64) -> Vec<(usize, usize)> {
        let n = self.n;
        let amp = |i: usize, j: usize| {
            let k = self.idx(i, j);
            (self.re[k] * self.re[k] + self.im[k] * self.im[k]).sqrt()
        };
        let mut found: Vec<(usize, usize)> = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let a = amp(i, j);
                if a > amp_threshold {
                    continue;
                }
                let mut is_min = true;
                for di in -1i32..=1 {
                    for dj in -1i32..=1 {
                        if di == 0 && dj == 0 {
                            continue;
                        }
                        let ii = (i as i32 + di).rem_euclid(n as i32) as usize;
                        let jj = (j as i32 + dj).rem_euclid(n as i32) as usize;
                        if amp(ii, jj) < a {
                            is_min = false;
                        }
                    }
                }
                if is_min {
                    found.push((i, j));
                }
            }
        }
        // Merge plateaus and neighbours so one core counts once.
        let mut merged: Vec<(usize, usize)> = Vec::new();
        for c in found {
            let dup = merged.iter().any(|&(mi, mj)| {
                let di = (c.0 as i32 - mi as i32).rem_euclid(n as i32);
                let dj = (c.1 as i32 - mj as i32).rem_euclid(n as i32);
                di <= 1 && dj <= 1
            });
            if !dup {
                merged.push(c);
            }
        }
        merged
    }

    /// Winding around a small square contour of `radius` cells about `(i0, j0)`.
    pub fn winding_about(&self, i0: usize, j0: usize, radius: usize) -> i32 {
        let n = self.n;
        let phase = |i: usize, j: usize| {
            let k = self.idx(i % n, j % n);
            self.im[k].atan2(self.re[k])
        };
        let mut path = Vec::new();
        for d in 0..=2 * radius {
            path.push((i0 + d, j0));
        }
        for d in 0..=2 * radius {
            path.push((i0 + 2 * radius, j0 + d));
        }
        for d in 0..=2 * radius {
            path.push((i0 + 2 * radius - d, j0 + 2 * radius));
        }
        for d in 0..=2 * radius {
            path.push((i0, j0 + 2 * radius - d));
        }
        let mut total = 0.0;
        for w in path.windows(2) {
            let mut d = phase(w[1].0, w[1].1) - phase(w[0].0, w[0].1);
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
    fn the_window_keeps_only_the_seeded_vortex() {
        // Regression for the D9 diagnosis: the full-box scan finds
        // periodic-wrap artefacts at the opposite corner, far from the core.
        let n = 128;
        let l = 100.0;
        let mut f = Superfluid::new(n, l);
        f.vortex(2, 1.5);
        f.relax(500, 0.02);
        let dx = f.dx();
        let all = f.cores(0.5);
        let near = f.cores_within(0.5, (64.0, 64.0), 20.0 / dx);
        assert!(!all.is_empty(), "no cores at all");
        assert_eq!(near.len(), 1, "window found {} cores", near.len());
        assert!(
            f.grid_distance(near[0], (64.0, 64.0)) * dx < 5.0,
            "core sits {:.2} from the seed",
            f.grid_distance(near[0], (64.0, 64.0)) * dx
        );
        // The unrestricted count is uninterpretable without the window.
        let far = all.iter().any(|&c| f.grid_distance(c, (64.0, 64.0)) * dx > 30.0);
        assert!(far, "expected a wrap artefact far from the core, got {all:?}");
    }

    #[test]
    fn a_single_core_is_located_and_has_winding_one() {
        let mut f = Superfluid::new(128, 100.0);
        f.vortex(1, 2.0);
        let cores = f.cores(0.5);
        assert_eq!(cores.len(), 1, "cores {cores:?}");
        let w = f.winding_about(cores[0].0, cores[0].1, 8);
        assert_eq!(w, 1, "core winding {w}");
    }

    #[test]
    fn per_core_windings_of_a_charge_two_seed_do_not_sum_to_the_total() {
        // Recorded because it bounds the instrument: with a 4-cell contour the
        // per-core windings of a charge-2 seed sum to less than the total, so the
        // core locator alone cannot decide the D9 split question.
        let mut f = Superfluid::new(256, 100.0);
        f.vortex(2, 1.5);
        f.relax(1000, 0.02);
        let cores = f.cores(0.5);
        let sum: i32 = cores.iter().map(|&(i, j)| f.winding_about(i, j, 4)).sum();
        let total = f.contour_winding(30.0);
        assert_eq!(total, 2);
        assert!(sum != total, "per-core sum {sum} matched the total; instrument assumption wrong");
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