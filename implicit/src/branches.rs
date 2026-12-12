// SPDX-License-Identifier: MIT OR Apache-2.0
//! Spatial bins for narrow-band evaluation of blended, tapered polylines.
use super::*;
use std::collections::HashMap;
#[derive(Clone, Copy)]
pub struct Segment {
    pub a: V,
    pub b: V,
    pub ra: f64,
    pub rb: f64,
    pub id: usize,
    pub k: f64,
}
/// Insert segments of the same branch consecutively. Outside the band this
/// field can return positive infinity. Do not use it as a metric distance.
pub struct Bricks {
    bins: HashMap<[i32; 3], Vec<Segment>>,
    pitch: f64,
    band: f64,
}
impl Bricks {
    pub fn new(pitch: f64, band: f64) -> Self {
        assert!(pitch.is_finite() && pitch > 0. && band.is_finite() && band > 0.);
        Self {
            bins: HashMap::new(),
            pitch,
            band,
        }
    }
    fn brick(&self, p: V) -> [i32; 3] {
        std::array::from_fn(|i| (p[i] / self.pitch).floor() as i32)
    }
    pub fn add(&mut self, s: Segment) {
        let margin = V::repeat(s.ra.max(s.rb) + s.k + self.band);
        let a = self.brick(s.a.inf(&s.b) - margin);
        let b = self.brick(s.a.sup(&s.b) + margin);
        for z in a[2]..=b[2] {
            for y in a[1]..=b[1] {
                for x in a[0]..=b[0] {
                    self.bins.entry([x, y, z]).or_default().push(s);
                }
            }
        }
    }
    pub fn field(&self, p: V) -> f64 {
        let Some(bin) = self.bins.get(&self.brick(p)) else {
            return f64::INFINITY;
        };
        let (mut id, mut result, mut edge, mut blend) = (None, f64::INFINITY, f64::INFINITY, 0.);
        for s in bin {
            if id != Some(s.id) {
                result = union(result, edge, blend);
                id = Some(s.id);
                edge = f64::INFINITY;
                blend = s.k;
            }
            let (d, t) = segment(p, s.a, s.b);
            edge = edge.min(d - (s.ra * (1. - t) + s.rb * t));
        }
        union(result, edge, blend)
    }
}
#[test]
fn signed_bins() {
    let mut b = Bricks::new(2., 1.);
    b.add(Segment {
        a: -V::x() * 3.,
        b: V::x(),
        ra: 1.,
        rb: 2.,
        id: 0,
        k: 0.,
    });
    assert_eq!(b.field(-V::x()), -1.5);
    assert!(b.field(V::y() * 8.).is_infinite());
}
