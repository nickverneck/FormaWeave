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

/// Thin close-up element in front of a rectilinear camera. All distances mm.
/// Use calibrated half-field tangents at the selected focus and recording mode.
pub struct Inverse {
    pub field: [f64; 2],
    pub half_tan: [f64; 2],
    pub fill: f64,
    pub gap: f64,
    pub pupil_radius: f64,
    pub radial_margin: f64,
}
#[derive(Debug)]
pub struct Relay {
    pub screen_gap: f64,
    pub power: f64,
    pub coverage: [f64; 2],
    pub clear_diameter: f64,
    pub focus_slope: f64,
}
impl Inverse {
    fn required(&self) -> f64 {
        assert!(
            self.field.iter().chain(&self.half_tan).all(|x| *x > 0.)
                && self.fill > 0.
                && self.fill <= 1.
                && self.gap >= 0.
                && self.pupil_radius >= 0.
                && self.radial_margin >= 0.
        );
        (self.field[0] / self.half_tan[0]).max(self.field[1] / self.half_tan[1]) / (2. * self.fill)
    }
    /// Virtual object distance measured from the auxiliary optic. Infinity is allowed.
    pub fn design(&self, focus: f64) -> Relay {
        assert!(focus > 0.);
        let s = self.required() / (1. + self.gap / focus);
        self.evaluate(s, 1000. * (1. / s - 1. / focus))
    }
    /// Gap for a catalog power at the design fill. Check the implied focus separately.
    pub fn catalog(&self, power: f64) -> Relay {
        let s = (self.required() - self.gap) / (1. - self.gap * power / 1000.);
        self.evaluate(s, power)
    }
    pub fn evaluate(&self, s: f64, power: f64) -> Relay {
        let distance = s + self.gap * (1. - s * power / 1000.);
        assert!(s > 0. && distance > 0.);
        let radius = self.field[0].hypot(self.field[1]) / 2.;
        Relay {
            screen_gap: s,
            power,
            coverage: self.half_tan.map(|v| 2. * v * distance),
            clear_diameter: 2.
                * ((s * self.pupil_radius + self.gap * radius) / distance + self.radial_margin),
            focus_slope: -1000. / s.powi(2),
        }
    }
}
#[test]
fn inverse_round_trip() {
    let model = Inverse {
        field: [40., 25.],
        half_tan: [0.5, 0.4],
        fill: 0.8,
        gap: 5.,
        pupil_radius: 1.,
        radial_margin: 0.,
    };
    let a = model.design(200.);
    assert!((a.coverage[0] - 50.).abs() < 1e-10);
    assert!((model.catalog(a.power).screen_gap - a.screen_gap).abs() < 1e-10);
    assert_eq!(model.design(f64::INFINITY).power, 20.);
}
