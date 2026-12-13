// SPDX-License-Identifier: MIT OR Apache-2.0
pub use nalgebra as na;
pub type V = na::Vector3<f64>;
pub type Pose = na::Isometry3<f64>;
pub fn segment(p: V, a: V, b: V) -> (f64, f64) {
    let v = b - a;
    let t = ((p - a).dot(&v) / v.norm_squared().max(1e-30)).clamp(0., 1.);
    ((p - a - v * t).norm(), t)
}
pub mod assembly;
pub mod graph;
pub mod hardware;
