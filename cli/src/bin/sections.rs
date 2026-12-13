// SPDX-License-Identifier: MIT OR Apache-2.0
//! Synthetic small-deflection cantilever section search in consistent units.
use implicit::hybrid::*;
fn main() {
    println!("load,angle_rad,layout,wall,cost");
    for force in [0.01, 1., 5., 10.] {
        let angle = axis(3. * force, force, force);
        // Distant integral webs, centered sheet, or their bonded union.
        let (kind, t, cost) = select(
            12.,
            20.,
            &[0.8, 1., 1.5, 2., 2.5, 3.],
            0.5,
            0.0002,
            |kind, t| {
                let (a, i) = match kind {
                    Layout::Ribs => (2. * t * 6., 2. * t * 6f64.powi(3) / 12.),
                    Layout::Sheet => (12. * t, 12. * t.powi(3) / 12.),
                    Layout::Reinforced => (
                        12. * t + 2. * t * 6.,
                        t.powi(3) + 2. * t * 6f64.powi(3) / 12.,
                    ),
                };
                let length = 30_f64;
                let deflection = force * length.powi(3) / (3. * 2000. * i);
                (force * deflection, a * length, deflection)
            },
        )
        .unwrap();
        println!("{force},{angle},{kind:?},{t},{cost}");
    }
}
