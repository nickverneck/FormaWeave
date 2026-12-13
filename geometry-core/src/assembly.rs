// SPDX-License-Identifier: MIT OR Apache-2.0
//! Straight translation of axis-aligned boxes using slab intersection.
use super::V;
#[derive(Clone, Copy)]
pub struct Bounds {
    pub min: V,
    pub max: V,
}
/// Contact counts as interference. Times are fractions of the requested travel.
pub fn insertion(moving: Bounds, travel: V, fixed: Bounds) -> Option<(f64, f64)> {
    let lo = fixed.min - moving.max;
    let hi = fixed.max - moving.min;
    let (mut a, mut b) = (0f64, 1f64);
    for i in 0..3 {
        if travel[i] == 0. {
            if lo[i] > 0. || hi[i] < 0. {
                return None;
            }
        } else {
            let u = lo[i] / travel[i];
            let v = hi[i] / travel[i];
            a = a.max(u.min(v));
            b = b.min(u.max(v));
        }
    }
    (a <= b).then_some((a, b))
}
#[test]
fn transient() {
    let a = Bounds {
        min: V::zeros(),
        max: V::repeat(1.),
    };
    let b = Bounds {
        min: V::x() * 3.,
        max: V::x() * 3. + a.max,
    };
    assert_eq!(insertion(a, V::x() * 8., b), Some((0.25, 0.5)));
    assert!(insertion(a, V::y(), b).is_none());
}

/// Axes in the fixed frame. Travel uses model units or radians.
pub enum Joint {
    Slide(V),
    Revolute { pivot: V, axis: V },
}
impl Joint {
    pub fn pose(&self, travel: f64) -> super::Pose {
        match self {
            Self::Slide(axis) => super::Pose::new(axis.normalize() * travel, V::zeros()),
            Self::Revolute { pivot, axis } => {
                let r = super::na::UnitQuaternion::from_scaled_axis(axis.normalize() * travel);
                super::Pose::from_parts((pivot - r * pivot).into(), r)
            }
        }
    }
    /// Sample both endpoints. A clear sample set does not certify continuous travel.
    pub fn first_contact(
        &self,
        from: f64,
        to: f64,
        n: usize,
        hit: impl Fn(super::Pose) -> bool,
    ) -> Option<f64> {
        assert!(n > 0);
        (0..=n)
            .map(|i| from + (to - from) * i as f64 / n as f64)
            .find(|q| hit(self.pose(*q)))
    }
}
/// Rigid clamp screen, positive separation unloads the entire interface.
/// Returns remaining normal force and signed Coulomb shear margin.
pub fn clamp(preload: f64, separation: f64, mu: f64, shear: f64) -> (f64, f64) {
    assert!(mu >= 0. && preload >= 0.);
    let normal = (preload - separation).max(0.);
    (normal, mu * normal - shear.abs())
}
#[test]
fn sweep_and_release() {
    let j = Joint::Revolute {
        pivot: V::x(),
        axis: V::z(),
    };
    let hit = |p: super::Pose| p.translation.vector.x > 1.9;
    assert_eq!(
        j.first_contact(0., std::f64::consts::PI * 2., 4, hit),
        j.first_contact(std::f64::consts::PI * 2., 0., 4, hit)
    );
    assert!(j.first_contact(0., std::f64::consts::PI, 4, hit).is_some());
    assert_eq!(clamp(100., 40., 0.5, 32.), (60., -2.));
}
