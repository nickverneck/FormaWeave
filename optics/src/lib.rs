// SPDX-License-Identifier: MIT OR Apache-2.0
//! Paraxial meridional rays, distances in mm and power in inverse metres.
#[derive(Clone, Copy, Debug)]
pub struct Ray {
    pub height: f64,
    pub slope: f64,
}
pub struct Surface {
    pub gap: f64,
    pub clear_radius: f64,
    pub power: f64,
    pub index_after: f64,
}
impl Surface {
    pub fn refracting(gap: f64, radius: f64, clear_radius: f64, before: f64, after: f64) -> Self {
        Self {
            gap,
            clear_radius,
            power: 1000. * (after - before) / radius,
            index_after: after,
        }
    }
}
pub fn trace(mut r: Ray, system: &[Surface]) -> Result<Vec<Ray>, usize> {
    let mut n = 1.;
    let mut path = vec![r];
    for (i, s) in system.iter().enumerate() {
        r.height += r.slope * s.gap;
        if r.height.abs() > s.clear_radius {
            return Err(i);
        }
        r.slope = (n * r.slope - r.height * s.power / 1000.) / s.index_after;
        n = s.index_after;
        path.push(r);
    }
    Ok(path)
}
pub fn conjugate(f: f64, object: f64) -> (f64, f64) {
    let image = 1. / (1. / f - 1. / object);
    (image, -image / object)
}
pub fn field(equiv: f64, aspect: f64) -> [f64; 2] {
    let h = 36f64.hypot(24.) / aspect.hypot(1.);
    [h * aspect, h].map(|a| 2. * (a / (2. * equiv)).atan())
}
pub fn coverage(power: f64, equiv: f64, aspect: f64) -> [f64; 2] {
    field(equiv, aspect).map(|angle| 2000. / power * (angle / 2.).tan())
}
#[test]
fn collimation() {
    let s = [Surface {
        gap: 50.,
        power: 20.,
        clear_radius: 10.,
        index_after: 1.,
    }];
    assert!(
        trace(
            Ray {
                height: 0.,
                slope: 0.1
            },
            &s
        )
        .unwrap()[1]
            .slope
            .abs()
            < 1e-10
    );
    assert!(
        trace(
            Ray {
                height: 0.,
                slope: 0.3
            },
            &s
        )
        .is_err()
    );
    assert_eq!(conjugate(50., 100.), (100., -1.));
}
pub mod keepout;

/// Center defocus and worst absolute corner defocus on a rectangular target.
/// Slopes are fitted plane coefficients dz/dx and dz/dy in the datum frame.
pub fn plane_error(register: f64, measured: f64, slopes: [f64; 2], size: [f64; 2]) -> (f64, f64) {
    let center = measured - register;
    (
        center,
        center.abs() + 0.5 * (slopes[0].abs() * size[0] + slopes[1].abs() * size[1]),
    )
}
#[test]
fn plane_tilt() {
    assert_eq!(plane_error(10., 9., [0.125, -0.25], [8., 4.]), (-1., 2.));
}
