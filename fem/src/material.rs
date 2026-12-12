// SPDX-License-Identifier: MIT OR Apache-2.0
//! Engineering strains ordered xx, yy, zz, xy, xz, yz.
use super::*;
use geometry_core::na::{Matrix3, Rotation3};
pub struct Orthotropic {
    pub young: [f64; 3],
    /// xy, xz and yz
    pub shear: [f64; 3],
    pub poisson: [f64; 3],
    pub axes: Rotation3<f64>,
}
impl Orthotropic {
    pub fn stiffness(&self) -> Option<M<f64>> {
        if self
            .young
            .iter()
            .chain(self.shear.iter())
            .any(|a| !a.is_finite() || *a <= 0.)
            || self.poisson.iter().any(|x| !x.is_finite())
        {
            return None;
        }
        let mut s = M::zeros(6, 6);
        let pairs = [(0, 1), (0, 2), (1, 2)];
        for (k, (i, j)) in pairs.into_iter().enumerate() {
            s[(k, k)] = 1. / self.young[k];
            s[(k + 3, k + 3)] = 1. / self.shear[k];
            s[(i, j)] = -self.poisson[k] / self.young[i];
            s[(j, i)] = s[(i, j)];
        }
        let local = s.cholesky()?.inverse();
        let r = self.axes.matrix();
        let mut t = M::zeros(6, 6);
        for k in 0..6 {
            let mut strain = Matrix3::zeros();
            if k < 3 {
                strain[(k, k)] = 1.
            } else {
                let (i, j) = pairs[k - 3];
                strain[(i, j)] = 0.5;
                strain[(j, i)] = 0.5
            }
            let q = r.transpose() * strain * r;
            for (l, (i, j)) in pairs.into_iter().enumerate() {
                t[(l, k)] = q[(l, l)];
                t[(l + 3, k)] = 2. * q[(i, j)]
            }
        }
        Some(t.transpose() * local * t)
    }
}
impl Grid {
    pub fn printed(n: [usize; 3], h: [f64; 3], mat: &Orthotropic) -> Option<Self> {
        if n.contains(&0) || h.iter().any(|a| !a.is_finite() || *a <= 0.) {
            return None;
        }
        Some(Self::integrate(n, h, 3, mat.stiffness()?))
    }
}
#[test]
fn rotated_isotropic() {
    let mut m = Orthotropic {
        young: [125.; 3],
        shear: [50.; 3],
        poisson: [0.25; 3],
        axes: Rotation3::from_euler_angles(0.2, 0.3, 0.7),
    };
    let n = [2; 3];
    let h = [1., 2., 3.];
    let a = Grid::new(n, Mode::Space, h, 125., 0.25);
    assert!((a.k - Grid::printed(n, h, &m).unwrap().k).norm() < 1e-10);
    m.poisson = [0.7; 3];
    assert!(m.stiffness().is_none());
    m.poisson = [0.; 3];
    m.young = [20., 40., 100.];
    m.axes = Rotation3::from_euler_angles(0., std::f64::consts::FRAC_PI_2, 0.);
    assert!((m.stiffness().unwrap()[(0, 0)] - 100.).abs() < 1e-8)
}
