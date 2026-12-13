// SPDX-License-Identifier: MIT OR Apache-2.0
//! Dyadic domain partitioning for conservative narrow-band queries.
#[derive(Debug, Clone, Copy)]
pub struct Brick {
    pub center: [f64; 3],
    pub width: f64,
    pub depth: u8,
    pub value: f64,
}
/// Stream leaves. A caller can force refinement near interfaces or gradients.
/// The bound must dominate the field's Lipschitz constant over the root cube.
/// For a signed distance field use 1. This does not enforce hanging-node constraints.
pub fn partition(
    center: [f64; 3],
    width: f64,
    max_depth: u8,
    bound: f64,
    field: impl Fn([f64; 3]) -> f64,
    refine: impl Fn(Brick) -> bool,
    mut emit: impl FnMut(Brick),
) {
    assert!(width.is_finite() && width > 0. && bound.is_finite() && bound > 0.);
    let mut stack = vec![(center, width, 0)];
    while let Some((center, width, depth)) = stack.pop() {
        let value = field(center);
        assert!(value.is_finite());
        let b = Brick {
            center,
            width,
            depth,
            value,
        };
        if depth == max_depth || (value.abs() > 0.5 * 3f64.sqrt() * width * bound && !refine(b)) {
            emit(b);
        } else {
            for i in 0..8 {
                let child = std::array::from_fn(|j| {
                    center[j]
                        + if i & (1 << j) == 0 {
                            -width / 4.
                        } else {
                            width / 4.
                        }
                });
                stack.push((child, width / 2., depth + 1));
            }
        }
    }
}
#[test]
fn sphere_band() {
    let mut total = 0.;
    let mut count = 0;
    partition(
        [0.; 3],
        8.,
        5,
        1.,
        |[x, y, z]| x.hypot(y).hypot(z) - 1.,
        |b| b.center[0] > 3. && b.depth < 4,
        |b| {
            count += 1;
            total += b.width.powi(3);
            if b.depth < 5 {
                assert!(b.value.abs() > b.width * 3f64.sqrt() / 2.);
            }
        },
    );
    assert_eq!(total, 512.);
    assert!(count < 32 * 32 * 32);
}
