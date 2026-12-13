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

/// Rank rib and web alternatives using a caller-supplied compliance evaluator.
/// Candidates exceed the manufacturing span or alignment bound => infeasible.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Layout {
    Ribs,
    Sheet,
    Reinforced,
}
pub fn select(
    span: f64,
    limit: f64,
    gauges: &[f64],
    max_error: f64,
    volume_price: f64,
    solve: impl Fn(Layout, f64) -> (f64, f64, f64),
) -> Option<(Layout, f64, f64)> {
    let mut best = None;
    for kind in [Layout::Ribs, Layout::Sheet, Layout::Reinforced] {
        if kind != Layout::Ribs && span > limit {
            continue;
        }
        for &g in gauges {
            assert!(g > 0.);
            let (work, volume, error) = solve(kind, g);
            let score = work + volume_price * volume;
            if score.is_finite() && error <= max_error && best.is_none_or(|(_, _, old)| score < old)
            {
                best = Some((kind, g, score))
            }
        }
    }
    best
}
/// Curved rib to sheet transition. Tangent and normal offsets are measured
/// about the local moving spine. Width and core are semi-axes.
pub fn flare(normal: f64, tangent: f64, t: f64, core: f64, width: f64, wall: f64) -> f64 {
    assert!(core > 0. && width >= core && wall > 0.);
    let u = t.clamp(0., 1.);
    let s = u * u * (3. - 2. * u);
    let w = core + s * (width - core);
    let h = core + s * (0.5 * wall - core);
    ((normal / h).hypot(tangent / w) - 1.) * h.min(w)
}
#[test]
fn conversion() {
    assert!(flare(0., 4., 0., 2., 6., 2.) > 0. && flare(0., 4., 1., 2., 6., 2.) < 0.);
    let run = |s| {
        select(s, 10., &[1., 2.], 1., 0.5, |k, t| {
            (if k == Layout::Sheet { 1. } else { 4. }, t, 2. / t)
        })
        .unwrap()
        .0
    };
    assert_eq!(run(5.), Layout::Sheet);
    assert_eq!(run(15.), Layout::Ribs);
}

/// Derivatives of smooth union with respect to its two fields and blend size.
pub fn partials(a: f64, b: f64, k: f64) -> [f64; 3] {
    assert!(k > 0.);
    let h = (0.5 + 0.5 * (b - a) / k).clamp(0., 1.);
    [h, 1. - h, -h * (1. - h)]
}
/// Sphere field derivatives for center coordinates and radius, away from the center.
pub fn sphere_partials(p: super::V, center: super::V) -> Option<[f64; 4]> {
    let v = (center - p).try_normalize(1e-12)?;
    Some([v.x, v.y, v.z, -1.])
}
#[test]
fn differences() {
    let vars = [0.2, 0.4, 0.6];
    let eval = |[a, b, k]: [f64; 3]| union(a, b, k);
    for (i, v) in partials(vars[0], vars[1], vars[2]).iter().enumerate() {
        let mut p = vars;
        p[i] += 1e-6;
        let mut n = vars;
        n[i] -= 1e-6;
        assert!(((eval(p) - eval(n)) / 2e-6 - v).abs() < 1e-7);
    }
}

/// Parabolic mid-surface patch in local coordinates, with an algebraic
/// (not Euclidean) transverse field and derivatives wrt curvature and gauge.
pub fn patch(z: f64, r2: f64, curvature: f64, gauge: f64) -> (f64, [f64; 2]) {
    assert!(gauge > 0. && r2 >= 0.);
    let d = z - curvature * r2 * 0.5;
    (
        d.abs() - gauge * 0.5,
        [if d == 0. { 0. } else { -0.5 * r2 * d.signum() }, -0.5],
    )
}
#[test]
fn patch_derivatives() {
    let (_, g) = patch(1., 4., 0.2, 1.);
    let h = 1e-6;
    let slope = (patch(1., 4., 0.2 + h, 1.).0 - patch(1., 4., 0.2 - h, 1.).0) / (2. * h);
    assert!((g[0] - slope).abs() < 1e-8);
    let v = super::V::new(2., 3., 1.);
    let normal = sphere_partials(v, super::V::zeros()).unwrap();
    assert!(
        (normal[0] - ((v - super::V::x() * h).norm() - (v + super::V::x() * h).norm()) / (2. * h))
            .abs()
            < 1e-8
    );
}
