//! D20 Walking droplets: a bouncing drop guided by its own wave field.
//!
//! The model is the minimal pilot-wave one: a droplet bounces at a fixed
//! frequency, each impact deposits a localised wave packet that decays with a
//! memory time `T_m`, and the droplet is accelerated by the *surface slope* of
//! the accumulated field,
//!
//!   a = -beta grad h(x_p) - c v.
//!
//! The walking state is an instability, not a drive: at rest the wave is
//! symmetric and there is no force; once displaced, the packet from the previous
//! bounce sits behind the droplet and its slope pushes it further, which is why
//! a threshold in the impact amplitude separates rest from walking.
//!
//! Specification: `paper/quantum_fluid_spec.md` (D20). The quantitative controls
//! there (orbital quantisation at the Faraday wavelength) need a corral geometry
//! and are not attempted here.

use std::f64::consts::PI;

/// A droplet and the wave field it leaves behind.
pub struct Walker {
    pub n: usize,
    pub length: f64,
    pub h: Vec<f64>,
    pub x: [f64; 2],
    pub v: [f64; 2],
    pub memory: f64,
    pub impact: f64,
    pub beta: f64,
    pub drag: f64,
    pub sigma: f64,
    pub period: f64,
    pub since_impact: f64,
}

impl Walker {
    pub fn new(n: usize, length: f64) -> Self {
        Walker {
            n,
            length,
            h: vec![0.0; n * n],
            x: [0.5 * length, 0.5 * length],
            v: [0.0; 2],
            memory: 0.5,
            impact: 1.0,
            beta: 1.0,
            drag: 2.0,
            sigma: 0.3,
            period: 0.02,
            since_impact: 0.0,
        }
    }

    fn idx(&self, i: usize, j: usize) -> usize { (i % self.n) * self.n + (j % self.n) }

    fn cell(&self, x: f64) -> f64 { x / self.length * self.n as f64 }

    /// Deposit a Gaussian packet at the droplet.
    pub fn deposit(&mut self) {
        let n = self.n;
        let dx = self.length / n as f64;
        let ci = self.cell(self.x[0]);
        let cj = self.cell(self.x[1]);
        let reach = (4.0 * self.sigma / dx).ceil() as i32;
        let i0 = ci.floor() as i32;
        let j0 = cj.floor() as i32;
        for di in -reach..=reach {
            for dj in -reach..=reach {
                let i = i0 + di;
                let j = j0 + dj;
                let xc = (i as f64 + 0.5) * dx;
                let yc = (j as f64 + 0.5) * dx;
                let r2 = (xc - self.x[0]).powi(2) + (yc - self.x[1]).powi(2);
                let iu = ((i.rem_euclid(n as i32)) as usize, (j.rem_euclid(n as i32)) as usize);
                let k = self.idx(iu.0, iu.1);
                self.h[k] += self.impact * (-0.5 * r2 / (self.sigma * self.sigma)).exp();
            }
        }
    }

    /// Surface slope at the droplet, bilinearly interpolated.
    pub fn slope(&self) -> [f64; 2] {
        let n = self.n;
        let dx = self.length / n as f64;
        let fi = self.x[0] / dx - 0.5;
        let fj = self.x[1] / dx - 0.5;
        let i0 = fi.floor() as i32;
        let j0 = fj.floor() as i64;
        let tx = fi - i0 as f64;
        let ty = fj - j0 as f64;
        let at = |di: i32, dj: i64| -> f64 {
            let i = (i0 + di).rem_euclid(n as i32) as usize;
            let j = (j0 + dj).rem_euclid(n as i64) as usize;
            self.h[self.idx(i, j)]
        };
        let g = [
            (at(1, 0) - at(0, 0)) * (1.0 - ty) + (at(1, 1) - at(0, 1)) * ty,
            (at(0, 1) - at(0, 0)) * (1.0 - tx) + (at(1, 1) - at(1, 0)) * tx,
        ];
        [g[0] / dx, g[1] / dx]
    }

    /// One time step; returns whether an impact occurred.
    pub fn step(&mut self, dt: f64) -> bool {
        // Wave decays with the memory time.
        let decay = (-dt / self.memory).exp();
        for v in self.h.iter_mut() {
            *v *= decay;
        }
        let mut hit = false;
        self.since_impact += dt;
        if self.since_impact >= self.period {
            self.since_impact -= self.period;
            self.deposit();
            hit = true;
        }
        let g = self.slope();
        for c in 0..2 {
            self.v[c] += dt * (-self.beta * g[c] - self.drag * self.v[c]);
        }
        for c in 0..2 {
            self.x[c] = (self.x[c] + dt * self.v[c]).rem_euclid(self.length);
        }
        hit
    }

    pub fn run(&mut self, time: f64, dt: f64) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(dt);
        }
    }

    pub fn speed(&self) -> f64 { (self.v[0] * self.v[0] + self.v[1] * self.v[1]).sqrt() }
}

/// Faraday wavelength for a given forcing frequency (informational).
pub fn faraday_wavelength(omega: f64) -> f64 { 2.0 * PI / omega }

#[cfg(test)]
mod tests {
    use super::*;

    fn steady_speed(impact: f64) -> f64 {
        let mut w = Walker::new(128, 40.0);
        w.impact = impact;
        // A small asymmetry: without it the rest state is an exact solution.
        w.x = [20.0 + 0.05, 20.0 + 0.02];
        w.run(40.0, 0.01);
        w.speed()
    }

    #[test]
    fn the_wave_decays_with_its_memory_time() {
        let mut w = Walker::new(64, 40.0);
        w.deposit();
        let h0: f64 = w.h.iter().sum();
        w.period = 1e9; // no further impacts
        w.run(1.0, 0.01);
        let h1: f64 = w.h.iter().sum();
        let want = (-1.0 / w.memory).exp();
        assert!((h1 / h0 / want - 1.0).abs() < 1e-6, "decay {:.6} vs {want}", h1 / h0);
    }

    #[test]
    fn a_weak_droplet_does_not_walk_and_a_strong_one_does() {
        let weak = steady_speed(0.05);
        let strong = steady_speed(5.0);
        assert!(strong > 10.0 * weak, "weak {weak} strong {strong}");
        assert!(strong > 0.05, "strong speed {strong} is not walking");
    }
}