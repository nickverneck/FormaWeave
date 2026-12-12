// SPDX-License-Identifier: MIT OR Apache-2.0
/// A rectangle Minkowski-summed with a circular pupil. Linear interpolation
/// between stops bounds all straight segments joining the convex cross sections.
#[derive(Clone, Copy, Debug)]
pub struct Stop {
    pub z: f64,
    pub half: [f64; 2],
    pub radius: f64,
}
impl Stop {
    pub fn at(self, x: f64, y: f64) -> f64 {
        let a = x.abs() - self.half[0];
        let b = y.abs() - self.half[1];
        a.max(b).min(0.) + a.max(0.).hypot(b.max(0.)) - self.radius
    }
    pub fn boundary(self, t: f64) -> [f64; 2] {
        let (mut lo, mut hi) = (0., self.radius + self.half[0] + self.half[1] + 1.);
        for _ in 0..32 {
            let r = (lo + hi) * 0.5;
            if self.at(r * t.cos(), r * t.sin()) > 0. {
                hi = r
            } else {
                lo = r
            }
        }
        [lo * t.cos(), lo * t.sin()]
    }
}
pub struct Envelope {
    pub stops: Vec<Stop>,
}
impl Envelope {
    pub fn section(&self, z: f64) -> Stop {
        let mut s = self.stops[0];
        for &t in &self.stops[1..] {
            if z <= t.z {
                let u = ((z - s.z) / (t.z - s.z)).clamp(0., 1.);
                return Stop {
                    z,
                    half: std::array::from_fn(|i| s.half[i] * (1. - u) + t.half[i] * u),
                    radius: s.radius * (1. - u) + t.radius * u,
                };
            }
            s = t
        }
        s
    }
    pub fn margin(&self, x: f64, y: f64, z: f64) -> f64 {
        self.section(z).at(x, y)
    }
}
#[test]
fn corner_rays() {
    let e = Envelope {
        stops: vec![
            Stop {
                z: 0.,
                half: [0., 0.],
                radius: 9.,
            },
            Stop {
                z: 31.,
                half: [7., 5.],
                radius: 1.,
            },
        ],
    };
    for j in 0..64 {
        let t = j as f64 * 0.1;
        for i in 0..=100 {
            let u = i as f64 / 100.;
            assert!(
                e.margin(
                    8. * t.cos() * (1. - u) + 7. * u,
                    8. * t.sin() * (1. - u) + 5. * u,
                    31. * u
                ) < -0.999
            )
        }
    }
}
