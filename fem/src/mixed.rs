// SPDX-License-Identifier: MIT OR Apache-2.0
//! Small, dense mixed models. Each interface has three translations and
//! three infinitesimal rotations. Kinematic ties impose rigid sections.
use crate::{
    Grid, Vector,
    frame::{Matrix, V},
};
/// Construct rows of a local element map from interface, offset and
/// measurement direction. Virtual work uses the transpose of this same map.
pub fn tie(count: usize, rows: &[(usize, V, V)]) -> Matrix<f64> {
    let mut map = Matrix::zeros(rows.len(), count * 6);
    for (i, (id, r, n)) in rows.iter().enumerate() {
        let torque = r.cross(n);
        for j in 0..3 {
            map[(i, id * 6 + j)] = n[j];
            map[(i, id * 6 + j + 3)] = torque[j];
        }
    }
    map
}
/// Add one Q4 plane-stress membrane or Hex8 cell, local axes in grid order.
/// Tie only physical interface nodes to a common master.
pub fn add_cell(k: &mut Matrix<f64>, grid: &Grid, map: &Matrix<f64>) {
    assert_eq!(grid.cells.len(), 1);
    *k += map.transpose() * &grid.k * map;
}
/// Scalar compliant unilateral stop plus elastic, perfectly sliding friction.
/// Positive gap opens. Return compression, resisting shear and slip history.
pub struct Stop {
    pub normal: f64,
    pub tangent: f64,
    pub mu: f64,
    pub preload: f64,
    pub area: f64,
}
pub struct Reaction {
    pub force: f64,
    pub shear: f64,
    pub slip: f64,
    pub pressure: f64,
}
impl Stop {
    pub fn step(&self, gap: f64, travel: f64, slip: f64) -> Reaction {
        assert!(
            self.area > 0.
                && self.normal > 0.
                && self.tangent > 0.
                && self.mu >= 0.
                && self.preload >= 0.
        );
        let force = (self.preload - self.normal * gap).max(0.);
        let limit = self.mu * force;
        let shear = (self.tangent * (slip - travel)).clamp(-limit, limit);
        Reaction {
            force,
            shear,
            slip: travel + shear / self.tangent,
            pressure: force / self.area,
        }
    }
}
/// Unit load applied to a reduced set of free coordinates.
pub fn response(k: &Matrix<f64>, free: &[usize], load: usize) -> Option<Vector> {
    let sub = k.select_rows(free).select_columns(free);
    let mut rhs = Vector::zeros(free.len());
    rhs[free.iter().position(|&i| i == load)?] = 1.;
    Some(sub.cholesky()?.solve(&rhs))
}
#[test]
fn series_against_bricks() {
    use crate::{Mode, frame::Beam};
    let mut k = Matrix::zeros(24, 24);
    Beam::new(
        &[V::zeros(), V::x()],
        0,
        1,
        100.,
        0.,
        std::f64::consts::PI.sqrt().recip(),
    )
    .add(&mut k, 1.);
    for (id, d, mode) in [(1, 2, Mode::Stress), (2, 3, Mode::Space)] {
        let mut rows = vec![];
        for i in 0..(1usize << d) {
            let offset = V::new(
                0.,
                ((i >> 1) & 1) as f64 - 0.5,
                if d == 2 { 0. } else { (i >> 2) as f64 - 0.5 },
            );
            for axis in [V::x(), V::y(), V::z()].into_iter().take(d) {
                rows.push((id + (i & 1), offset, axis));
            }
        }
        add_cell(
            &mut k,
            &Grid::new([1; 3], mode, [1.; 3], 100., 0.),
            &tie(4, &rows),
        );
    }
    let u = response(&k, &[6, 12, 18], 18).unwrap();
    let grid = Grid::new([3, 1, 1], Mode::Space, [1.; 3], 100., 0.);
    let mut bc = vec![];
    let mut f = Vector::zeros(grid.size);
    for y in 0..2 {
        for z in 0..2 {
            let a = grid.dof(0, y, z);
            bc.extend((a..a + 3).map(|i| (i, 0.)));
            f[grid.dof(3, y, z)] = 0.25;
        }
    }
    let r = grid.solve(&[1.; 3], &bc, &[f]);
    assert!((u[2] - 0.03).abs() < 1e-10 && (u[2] - r[0].compliance).abs() < 1e-9);
}
#[test]
fn eccentric_force_and_slip() {
    let t = tie(1, &[(0, V::x() * 2., V::y())]);
    assert_eq!(t[(0, 5)], 2.);
    let s = Stop {
        normal: 100.,
        tangent: 40.,
        mu: 0.5,
        preload: 10.,
        area: 5.,
    };
    let r = s.step(0., 1., 0.);
    assert_eq!((r.shear, r.pressure, r.slip), (-5., 2., 0.875));
    assert_eq!(s.step(1., 1., r.slip).force, 0.);
}

/// Galerkin projection of an affine operator. Snapshots must be independent
/// and satisfy homogeneous essential boundary conditions.
pub struct Reduced {
    pub terms: Vec<Matrix<f64>>,
    pub load: Vector,
}
impl Reduced {
    pub fn project(
        basis: &Matrix<f64>,
        f: &Vector,
        n: usize,
        mut apply: impl FnMut(usize, &Vector) -> Vector,
    ) -> Self {
        let terms = (0..n)
            .map(|j| {
                let cols: Vec<_> = basis
                    .column_iter()
                    .map(|u| apply(j, &u.into_owned()))
                    .collect();
                basis.transpose() * Matrix::from_columns(&cols)
            })
            .collect();
        Self {
            terms,
            load: basis.transpose() * f,
        }
    }
    pub fn compliance(&self, c: &[f64]) -> Option<f64> {
        assert_eq!(c.len(), self.terms.len());
        let k = self
            .terms
            .iter()
            .zip(c)
            .map(|(a, &s)| a * s)
            .reduce(|a, b| a + b)?;
        Some(self.load.dot(&k.cholesky()?.solve(&self.load)))
    }
}
#[test]
fn reduced_exact() {
    let f = Vector::from_vec(vec![1., 1.]);
    let m = Reduced::project(&Matrix::identity(2, 2), &f, 1, |_, u| u * 2.);
    assert_eq!(m.compliance(&[2.]), Some(0.5));
}
