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
