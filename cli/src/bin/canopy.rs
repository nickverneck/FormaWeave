// SPDX-License-Identifier: MIT OR Apache-2.0
//! Synthetic parabolic canopy under prescribed panel demand.
fn main() -> std::io::Result<()> {
    use implicit::hybrid::*;
    let patches = allocate(&[1., 2., 3., 4.], 1.6, 1., 2.4);
    let m = meshing::mesh([161, 161, 81], [-32., -32., -5.], 0.4, |_, [x, y, z]| {
        let r = x.hypot(y);
        let q = Section {
            thickness: patches[((r / 7.) as usize).min(3)],
            rib_width: 1.4,
            rib_height: 2.,
            blend: 0.7,
        };
        let hole = (r - 17.).hypot((y.atan2(x) * 4.).cos() * 4.) - 3.;
        q.field(
            (z - 21. + r * r / 48.) / (1. + (r / 24.).powi(2)).sqrt(),
            -hole,
            (y.atan2(x) * 4.).sin() * r / 4.,
        )
        .max(r - 28.)
    });
    meshing::stl(&m, "canopy.stl")
}
