// SPDX-License-Identifier: MIT OR Apache-2.0
//! Matrix-free PCG on nested cubic H8 grids. Homogeneous x=0 Dirichlet data.
use super::*;
use geometry_core::na::{Matrix3, Vector3};
pub fn prolongation(n: [usize; 3]) -> Vec<Vec<(usize, f64)>> {
    assert!(n.iter().all(|a| a % 2 == 0));
    let [x, y, z] = n;
    let mut rows = Vec::new();
    for k in 0..=z {
        for j in 0..=y {
            for i in 0..=x {
                let mut row = Vec::new();
                for c in k / 2..=k.div_ceil(2) {
                    for b in j / 2..=j.div_ceil(2) {
                        for a in i / 2..=i.div_ceil(2) {
                            let count = (1 + i % 2) * (1 + j % 2) * (1 + k % 2);
                            row.push((a + (x / 2 + 1) * (b + (y / 2 + 1) * c), 1. / count as f64))
                        }
                    }
                }
                rows.push(row)
            }
        }
    }
    rows
}
pub fn coarsen(n: [usize; 3], w: &[f64]) -> Vec<f64> {
    assert!(n.iter().all(|a| a % 2 == 0) && n.iter().product::<usize>() == w.len());
    let mut out = vec![0.; w.len() / 8];
    for (i, x) in w.iter().enumerate() {
        let [a, b, _] = n;
        out[(i % a) / 2 + a / 2 * ((i / a % b) / 2 + b / 2 * (i / (a * b) / 2))] += x / 8.
    }
    out
}
struct Level {
    g: Grid,
    w: Vec<f64>,
    inv: Vec<Matrix3<f64>>,
    zero: Vec<f64>,
    p: Vec<Vec<(usize, f64)>>,
    next: Option<Box<Level>>,
}
impl Level {
    fn new(n: [usize; 3], h: f64, w: Vec<f64>, depth: usize, block: bool) -> Self {
        let g = Grid::new(n, Mode::Space, [h; 3], 1., 0.3);
        let mut inv = vec![Matrix3::zeros(); g.size / 3];
        for (cell, a) in g.cells.iter().zip(&w) {
            for (j, d) in cell.chunks_exact(3).enumerate() {
                inv[d[0] / 3] += g.k.fixed_view::<3, 3>(3 * j, 3 * j) * (*a);
            }
        }
        for (i, m) in inv.iter_mut().enumerate() {
            if i % (n[0] + 1) == 0 {
                *m = Matrix3::zeros();
                continue;
            }
            if !block {
                *m = Matrix3::from_diagonal(&m.diagonal())
            }
            *m = m.try_inverse().unwrap()
        }
        let next = (depth > 0).then(|| {
            Box::new(Self::new(
                n.map(|a| a / 2),
                h * 2.,
                coarsen(n, &w),
                depth - 1,
                block,
            ))
        });
        Self {
            zero: vec![0.; g.size],
            g,
            w,
            inv,
            p: if next.is_some() {
                prolongation(n)
            } else {
                vec![]
            },
            next,
        }
    }
    fn apply(&self, x: &Vector) -> Vector {
        let mut y = Vector::zeros(x.len());
        self.g
            .product(&self.w, x.as_slice(), &self.zero, y.as_mut_slice());
        for i in (0..x.len()).step_by(3 * (self.g.n[0] + 1)) {
            y.rows_mut(i, 3).fill(0.)
        }
        y
    }
    fn cycle(&self, r: &Vector, smooth: usize) -> Vector {
        let mut x = Vector::zeros(r.len());
        let mut residual = r.clone();
        let steps = if self.next.is_some() {
            smooth
        } else {
            smooth * 4
        };
        for step in 0..steps * 2 {
            if step == steps
                && let Some(next) = &self.next
            {
                let mut b = Vector::zeros(next.g.size);
                for (i, row) in self.p.iter().enumerate() {
                    for &(j, w) in row {
                        if j % (next.g.n[0] + 1) != 0 {
                            for k in 0..3 {
                                b[3 * j + k] += w * residual[3 * i + k]
                            }
                        }
                    }
                }
                let c = next.cycle(&b, smooth);
                for (i, row) in self.p.iter().enumerate() {
                    for &(j, w) in row {
                        for k in 0..3 {
                            x[3 * i + k] += w * c[3 * j + k]
                        }
                    }
                }
                residual = r - self.apply(&x);
            }
            for (i, m) in self.inv.iter().enumerate() {
                let d = m * Vector3::from_column_slice(&residual.as_slice()[3 * i..3 * i + 3]);
                for j in 0..3 {
                    x[3 * i + j] += 0.45 * d[j]
                }
            }
            if step + 1 < steps * 2 {
                residual = r - self.apply(&x)
            }
        }
        x
    }
}
pub fn pcg(
    n: [usize; 3],
    w: Vec<f64>,
    rhs: &Vector,
    mut x: Vector,
    depth: usize,
    smooth: usize,
    block: bool,
) -> (Vector, usize, f64) {
    assert!(smooth > 0 && w.iter().all(|&v| v > 0.) && w.len() == n.iter().product::<usize>());
    let level = Level::new(n, 1., w, depth, block);
    assert!(rhs.len() == level.g.size && rhs.norm() > 0.);
    for i in (0..rhs.len()).step_by(3 * (n[0] + 1)) {
        assert!(rhs.rows(i, 3).norm() == 0.);
        x.rows_mut(i, 3).fill(0.)
    }
    let mut r = rhs - level.apply(&x);
    let mut p = Vector::zeros(x.len());
    let mut last = 1.;
    for step in 0..=500 {
        let error = r.norm() / rhs.norm();
        if error < 1e-8 || step == 500 {
            return (x, step, error);
        }
        let z = if depth == 0 {
            let mut z = Vector::zeros(x.len());
            for (i, m) in level.inv.iter().enumerate() {
                z.rows_mut(3 * i, 3).copy_from(&(m * r.rows(3 * i, 3)))
            }
            z
        } else {
            level.cycle(&r, smooth)
        };
        let rz = r.dot(&z);
        p = z + p * (rz / last);
        last = rz;
        let y = level.apply(&p);
        let alpha = rz / p.dot(&y);
        x += alpha * &p;
        r -= alpha * y;
    }
    unreachable!()
}
#[test]
fn agreement() {
    let n = [8, 4, 4];
    let w = vec![1.; 128];
    let mut f = Vector::zeros(9 * 5 * 5 * 3);
    f[26] = -1.;
    let (a, _, _) = pcg(n, w.clone(), &f, Vector::zeros(f.len()), 0, 1, false);
    let (b, _, r) = pcg(n, w, &f, Vector::zeros(f.len()), 2, 2, true);
    assert!(r < 1e-8 && (&a - b).norm() < 1e-6 * a.norm());
}
