// SPDX-License-Identifier: MIT OR Apache-2.0
//! Equal-budget stiffness redistribution in a rectangular cantilever.
use std::{collections::BTreeMap, time::Instant};
use topology::{
    fidelity::*,
    frame::{Beam, Matrix, V},
    mixed::*,
    *,
};
struct Jig {
    grid: Grid,
    force: Vector,
    springs: Vec<f64>,
    terms: [Vec<f64>; 2],
}
impl Jig {
    fn new(n: usize) -> Self {
        let grid = Grid::new([4 * n, n, n], Mode::Space, [1. / n as f64; 3], 1000., 0.3);
        let mut force = Vector::zeros(grid.size);
        let mut springs = vec![0.; grid.size];
        for z in 0..=n {
            for y in 0..=n {
                let i = grid.dof(0, y, z);
                springs[i..i + 3].fill(1e8);
                let weight = |v| if v == 0 || v == n { 0.5 } else { 1. };
                force[grid.dof(4 * n, y, z) + 1] = -weight(y) * weight(z) / (n * n) as f64;
            }
        }
        let terms = std::array::from_fn(|j| {
            (0..grid.cells.len())
                .map(|i| f64::from((i % (4 * n)) / (2 * n) == j))
                .collect()
        });
        Self {
            grid,
            force,
            springs,
            terms,
        }
    }
    fn solve(&self, x: f64) -> ResultField {
        let w: Vec<_> = self.terms[0]
            .iter()
            .map(|&a| a * x + (1. - a) * (1. - x))
            .collect();
        self.grid
            .supported(&w, &self.springs, std::slice::from_ref(&self.force))
            .remove(0)
    }
    fn reduced(&self, basis: &Matrix<f64>) -> Reduced {
        Reduced::project(basis, &self.force, 2, |i, u| {
            let mut v = Vector::zeros(self.grid.size);
            self.grid.product(
                &self.terms[i],
                u.as_slice(),
                &self.springs,
                v.as_mut_slice(),
            );
            v
        })
    }
}
fn low(x: f64, beam_only: bool) -> f64 {
    let pts = [V::zeros(), 2. * V::x(), 4. * V::x()];
    let mut k = Matrix::zeros(18, 18);
    let radius = (1. / (3. * std::f64::consts::PI)).sqrt().sqrt();
    Beam::new(&pts, 0, 1, x * 1000., 0.3, radius).add(&mut k, 1.);
    if beam_only {
        Beam::new(&pts, 1, 2, (1. - x) * 1000., 0.3, radius).add(&mut k, 1.)
    } else {
        let mut rows = vec![];
        for i in 0..8 {
            let r = V::new(0., ((i >> 1) & 1) as f64 - 0.5, (i >> 2) as f64 - 0.5);
            for dir in [V::x(), V::y(), V::z()] {
                rows.push((1 + (i & 1), r, dir))
            }
        }
        add_cell(
            &mut k,
            &Grid::new([1; 3], Mode::Space, [2., 1., 1.], 1000. * (1. - x), 0.3),
            &tie(3, &rows),
        );
    }
    response(&k, &[7, 11, 13, 17], 13).unwrap()[2]
}
fn main() {
    use Level::*;
    println!("method,seconds,final_solves,x,compliance,gap_percent,residual");
    let mut best = f64::INFINITY;
    for method in ["full", "coarse", "mixed", "managed", "reduced", "quadratic"] {
        let start = Instant::now();
        let fine = Jig::new(4);
        let coarse = Jig::new(2);
        let mut cache = BTreeMap::new();
        let basis = if matches!(method, "reduced" | "quadratic") {
            Some([0.2f64, 0.5, 0.8].map(|x| {
                let r = fine.solve(x);
                let u = r.u.clone();
                cache.insert(x.to_bits(), r);
                u
            }))
        } else {
            None
        };
        let mut exact = |x: f64| {
            let r = cache.entry(x.to_bits()).or_insert_with(|| fine.solve(x));
            (r.compliance, r.residual)
        };
        let mut samples = [(0., 0.); 3];
        let model = if matches!(method, "reduced" | "quadratic") {
            for (p, x) in samples.iter_mut().zip([0.2, 0.5, 0.8]) {
                *p = (x, exact(x).0);
            }
            if method == "reduced" {
                Some(fine.reduced(&Matrix::from_columns(&basis.unwrap())))
            } else {
                None
            }
        } else {
            None
        };
        if method == "managed" {
            let mut trust = Trust {
                radius: 0.15,
                maximum: 0.2,
                guard: 0.05,
                levels: vec![Graph, Mixed, Coarse, Final],
            };
            let mut x = 0.5;
            for _ in 0..12 {
                let decision = trust.step(x, [0.2, 0.8], |level, t| Reading {
                    cost: match level {
                        Graph => low(t, true),
                        Mixed => low(t, false),
                        Coarse => coarse.solve(t).compliance,
                        Final => exact(t).0,
                        Adaptive => unreachable!(),
                    },
                    margin: 0.8 - t,
                    topology: 0,
                    contact: 0,
                });
                if decision.accepted {
                    x = decision.candidate
                }
            }
            exact(x);
        } else {
            let mut scores: Vec<_> = (0..=24)
                .map(|i| {
                    let x = (8 + i) as f64 / 40.;
                    let c = match method {
                        "full" => exact(x).0,
                        "mixed" => low(x, false),
                        "coarse" => coarse.solve(x).compliance,
                        "quadratic" => quadratic(samples, x),
                        _ => model.as_ref().unwrap().compliance(&[x, 1. - x]).unwrap(),
                    };
                    (c, x)
                })
                .collect();
            scores.sort_by(|a, b| a.0.total_cmp(&b.0));
            for &(_, x) in scores.iter().take(3) {
                exact(x);
            }
        }
        let (&bits, r) = cache
            .iter()
            .min_by(|a, b| a.1.compliance.total_cmp(&b.1.compliance))
            .unwrap();
        if method == "full" {
            best = r.compliance
        }
        println!(
            "{method},{:.6},{},{:.6},{:.9},{:.6},{:.2e}",
            start.elapsed().as_secs_f64(),
            cache.len(),
            f64::from_bits(bits),
            r.compliance,
            100. * (r.compliance / best - 1.),
            r.residual
        );
    }
}
