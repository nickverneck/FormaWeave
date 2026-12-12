// SPDX-License-Identifier: MIT OR Apache-2.0
pub use implicit::*;
pub enum Cell<'a> {
    Gyroid,
    Diamond,
    Schwarz,
    Octet,
    Honeycomb,
    Voronoi(&'a [V]),
    Beams(&'a [(V, V)]),
}
impl Cell<'_> {
    /// Supply transformed local coordinates and local pitch/radius from caller fields.
    pub fn field(&self, p: V, pitch: f64, r: f64) -> f64 {
        let k = std::f64::consts::TAU / pitch;
        let [(a, x), (b, y), (c, z)] = [p.x, p.y, p.z].map(|v| (v * k).sin_cos());
        let q = p.map(|v| (v + pitch / 2.).rem_euclid(pitch) - pitch / 2.);
        (match self {
            Self::Gyroid => (a * y + b * z + c * x).abs() / k,
            Self::Diamond => (a * b * c + a * y * z + x * b * z + x * y * c).abs() / k,
            Self::Schwarz => (x + y + z).abs() / k,
            Self::Octet => {
                let mut m = pitch;
                for i in 0..3 {
                    for s in [-1., 1.] {
                        for t in [-1., 1.] {
                            let mut v = V::zeros();
                            v[i] = s * pitch / 2.;
                            v[(i + 1) % 3] = t * pitch / 2.;
                            m = m.min(segment(q, V::zeros(), v).0)
                        }
                    }
                }
                m
            }
            Self::Honeycomb => {
                let h = 3f64.sqrt();
                let mut d = pitch;
                for off in [0., 0.5] {
                    let u = ((p.x / pitch + off + 0.5).rem_euclid(1.) - 0.5).abs();
                    let v = ((p.y / pitch / h + off + 0.5).rem_euclid(1.) - 0.5).abs() * h;
                    d = d.min(u.max((u + h * v) / 2.) * pitch)
                }
                pitch / 2. - d
            }
            Self::Voronoi(seeds) => {
                let (mut a, mut b) = (f64::INFINITY, f64::INFINITY);
                for s in *seeds {
                    let d = (p - s).norm();
                    if d < a {
                        b = a;
                        a = d
                    } else {
                        b = b.min(d)
                    }
                }
                (b - a) / 2.
            }
            Self::Beams(lines) => lines
                .iter()
                .map(|&(a, b)| segment(p, a, b).0)
                .fold(f64::INFINITY, f64::min),
        }) - r
    }
}
/// Crossed struts in arc-length coordinates and signed surface offset.
pub fn diamond_skin(u: f64, v: f64, normal: f64, pitch: f64, radius: f64, blend: f64) -> f64 {
    let strut = |x: f64| {
        (((x / pitch + 0.5).rem_euclid(1.) - 0.5) * pitch / std::f64::consts::SQRT_2).hypot(normal)
            - radius
    };
    union(strut(u + v), strut(u - v), blend)
}
