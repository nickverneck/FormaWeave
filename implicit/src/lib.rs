// SPDX-License-Identifier: MIT OR Apache-2.0
pub use geometry_core::{V, segment};
pub fn union(a: f64, b: f64, k: f64) -> f64 {
    if k <= 0. {
        return a.min(b);
    }
    a.min(b) - (k - (a - b).abs()).max(0.).powi(2) / (4. * k)
}
pub fn intersection(a: f64, b: f64, k: f64) -> f64 {
    -union(-a, -b, k)
}
pub fn cut(a: f64, b: f64, k: f64) -> f64 {
    intersection(a, -b, k)
}
pub fn rounded(x: f64, y: f64, w: f64, h: f64, r: f64) -> f64 {
    let a = x.abs() - w / 2. + r;
    let b = y.abs() - h / 2. + r;
    a.max(0.).hypot(b.max(0.)) + a.max(b).min(0.) - r
}
pub fn sweep(p: V, samples: &[(V, f64)]) -> f64 {
    samples
        .windows(2)
        .map(|s| {
            let (d, t) = segment(p, s[0].0, s[1].0);
            d - s[0].1 * (1. - t) - s[1].1 * t
        })
        .fold(f64::INFINITY, f64::min)
}
/// Uniform cubic B-spline. Repeat endpoints three times to interpolate.
pub fn spline(points: &[(V, f64)], steps: usize) -> Vec<(V, f64)> {
    let mut out = vec![];
    for s in points.windows(4) {
        for i in 0..=steps {
            let t = i as f64 / steps as f64;
            let u = 1. - t;
            let w = [
                u * u * u,
                4. - 6. * t * t + 3. * t * t * t,
                4. - 6. * u * u + 3. * u * u * u,
                t * t * t,
            ];
            let mut v = V::zeros();
            let mut r = 0.;
            for j in 0..4 {
                v += s[j].0 * (w[j] / 6.);
                r += s[j].1 * w[j] / 6.
            }
            out.push((v, r))
        }
    }
    out
}
/// Elliptical section in a constant metric with gradual variation of radius.
pub fn oval_sweep(p: V, points: &[(V, f64)], aspect: f64) -> f64 {
    let scale = |v: V| V::new(v.x, v.y, v.z / aspect);
    points
        .windows(2)
        .map(|s| {
            let (d, t) = segment(scale(p), scale(s[0].0), scale(s[1].0));
            d - s[0].1 * (1. - t) - s[1].1 * t
        })
        .fold(f64::INFINITY, f64::min)
}
/// Low-pass centerline noise, preserving graph nodes and tight bends.
pub fn relax(line: &mut [(V, f64)], passes: usize) {
    if line.len() < 3 {
        return;
    }
    for _ in 0..passes {
        let src = line.to_vec();
        for i in 1..line.len() - 1 {
            let a = src[i].0 - src[i - 1].0;
            let b = src[i + 1].0 - src[i].0;
            let rate = 0.16 + 0.08 * a.dot(&b) / (a.norm() * b.norm()).max(1e-10);
            line[i].0 += (b - a) * rate;
            line[i].1 += (src[i + 1].1 + src[i - 1].1 - 2. * src[i].1) * rate;
        }
    }
}
pub fn interpolate(data: &[f64], n: [usize; 3], q: [f64; 3]) -> f64 {
    let mut v = 0.;
    for a in 0..8 {
        let mut i = 0;
        let mut weight = 1.;
        for k in (0..3).rev() {
            let b = (a >> k) & 1;
            let x = q[k].clamp(0., n[k] as f64 - 1.);
            weight *= if b == 1 { x.fract() } else { 1. - x.fract() };
            i = i * n[k] + (x as usize + b).min(n[k] - 1)
        }
        v += weight * data[i]
    }
    v
}
#[test]
fn ellipse_and_linear_interpolant() {
    let line = [(V::zeros(), 2.), (V::new(4., 0., 0.), 4.)];
    assert!(oval_sweep(V::new(2., 0., 1.5), &line, 0.5).abs() < 1e-10);
    assert!(oval_sweep(V::new(2., 3., 0.), &line, 0.5).abs() < 1e-10);
    assert!(
        (interpolate(&[0., 1., 2., 3., 4., 5., 6., 7.], [2; 3], [0.3, 0.1, 0.9]) - 4.1).abs()
            < 1e-10
    );
}
pub mod branches;
/// General tapered contact envelope in local coordinates. Returns the
/// normalized implicit field and signed arc coordinate along the ellipse.
pub fn tapered_contact(p: V, axes: V, exponent: f64) -> (f64, f64) {
    let q = p.component_div(&axes);
    let angle = q.y.atan2(q.z);
    let taper = q.x.abs().powf(exponent);
    let speed = |a: f64| (axes.y * a.cos()).hypot(axes.z * a.sin());
    let arc = angle * (axes.y + 4. * speed(angle / 2.) + speed(angle)) / 6.;
    ((q.y * q.y + q.z * q.z + taper).sqrt() - 1., arc)
}
pub mod hybrid;
