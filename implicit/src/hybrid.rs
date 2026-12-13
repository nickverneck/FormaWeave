// SPDX-License-Identifier: MIT OR Apache-2.0
//! Surface-coordinate structural fields. All distances are physical units.
use super::union;
/// Shell midplane offset, signed perforation distance (negative in retained
/// sheet), and a rib's transverse tangent distance. A negative result is solid.
#[derive(Clone, Copy)]
pub struct Section {
    pub thickness: f64,
    pub rib_width: f64,
    pub rib_height: f64,
    pub blend: f64,
}
impl Section {
    pub fn field(&self, normal: f64, web: f64, rib: f64) -> f64 {
        let a = (normal.abs() - self.thickness * 0.5).max(web);
        let b = ((normal / self.rib_height).hypot(rib / self.rib_width) - 1.)
            * self.rib_width.min(self.rib_height);
        union(a, b, self.blend)
    }
}
/// Minimum linear membrane volume under a separable compliance bound proxy.
/// Allocate a fixed sum of panel thicknesses minimizing sum(energy/t) over
/// equal area patches subject to box constraints. No bending assumption.
pub fn allocate(energy: &[f64], mean: f64, min: f64, max: f64) -> Vec<f64> {
    assert!(min > 0. && min <= mean && mean <= max && max.is_finite());
    assert!(energy.iter().all(|v| v.is_finite() && *v >= 0.));
    let weights: Vec<_> = energy.iter().map(|x| x.max(1e-18).sqrt()).collect();
    let mut l = 0.;
    let mut h = max / weights.iter().copied().fold(f64::INFINITY, f64::min);
    for _ in 0..96 {
        let m = (h + l) * 0.5;
        let s = weights.iter().map(|v| (m * v).clamp(min, max)).sum::<f64>();
        if s > mean * energy.len() as f64 {
            h = m
        } else {
            l = m
        }
    }
    weights.iter().map(|v| (h * v).clamp(min, max)).collect()
}
/// Major in-plane principal stress direction, modulo pi.
pub fn axis(xx: f64, yy: f64, xy: f64) -> f64 {
    0.5 * (2. * xy).atan2(xx - yy)
}
#[test]
fn panel_budget() {
    let w = allocate(&[0., 1., 4., 9.], 2., 1., 3.);
    assert!((w.iter().sum::<f64>() - 8.).abs() < 1e-8 && w[3] > w[1]);
    assert!((axis(0., 0., 1.) - std::f64::consts::FRAC_PI_4).abs() < 1e-10);
    let f = Section {
        thickness: 1.,
        rib_width: 3.,
        rib_height: 2.,
        blend: 0.8,
    };
    assert!(f.field(0., 2., 0.) < 0. && f.field(0., 2., 5.) > 0.);
}
