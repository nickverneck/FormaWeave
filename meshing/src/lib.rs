// SPDX-License-Identifier: MIT OR Apache-2.0
use compute::*;
use fast_surface_nets::{SurfaceNetsBuffer, ndshape::RuntimeShape, surface_nets};
pub fn mesh(
    n: [u32; 3],
    origin: [f64; 3],
    h: f64,
    sample: impl Fn([usize; 3], [f64; 3]) -> f64 + Sync,
) -> SurfaceNetsBuffer {
    refined(n, origin, h, sample, 0, |_| false)
}
/// Explicit mean curvature speed |grad phi| div(normal), with a frozen mask and
/// displacement cap in field units. Requires a distance-like input in world units.
pub fn refined(
    n: [u32; 3],
    origin: [f64; 3],
    h: f64,
    sample: impl Fn([usize; 3], [f64; 3]) -> f64 + Sync,
    steps: usize,
    free: impl Fn([f64; 3]) -> bool + Sync,
) -> SurfaceNetsBuffer {
    let mut values: Vec<f32> = (0..n.iter().product::<u32>())
        .into_par_iter()
        .map(|i| {
            let a = [i % n[0], i / n[0] % n[1], i / n[0] / n[1]].map(|j| j as usize);
            sample(a, std::array::from_fn(|j| origin[j] + h * a[j] as f64)) as f32
        })
        .collect();
    // Resolve checkerboard faces before dual extraction. Fill the nearer
    // exterior sample monotonically, so an earlier fix cannot oscillate.
    let x = n[0] as usize;
    let xy = x * n[1] as usize;
    if steps > 0 {
        let active: Vec<_> = values
            .par_iter()
            .enumerate()
            .filter_map(|(i, v)| {
                let a = [i % x, i / x % n[1] as usize, i / xy];
                (v.abs() < 2. * h as f32
                    && (0..3).all(|j| a[j] > 0 && a[j] + 1 < n[j] as usize)
                    && free(std::array::from_fn(|j| origin[j] + h * a[j] as f64)))
                .then_some((i, *v))
            })
            .collect();
        for _ in 0..steps {
            let next: Vec<_> = active
                .par_iter()
                .map(|&(i, base)| {
                    let u = values[i];
                    let d = [1, x, xy];
                    let g = d.map(|a| (values[i + a] - values[i - a]) * 0.5);
                    let norm = g.iter().map(|q| q * q).sum::<f32>() + 1e-10;
                    let mut speed = 0.;
                    for j in 0..3 {
                        let a = d[j];
                        speed +=
                            (values[i + a] + values[i - a] - 2. * u) * (1. - g[j] * g[j] / norm);
                        for k in 0..j {
                            let b = d[k];
                            speed -= 0.5 * g[j] * g[k] / norm
                                * (values[i + a + b] + values[i - a - b]
                                    - values[i + a - b]
                                    - values[i - a + b]);
                        }
                    }
                    let cap = h as f32 * 0.42;
                    (u + 0.14 * speed).clamp(base - cap, base + cap)
                })
                .collect();
            for (&(i, _), v) in active.iter().zip(next) {
                values[i] = v
            }
        }
    }
    loop {
        let mut count = 0;
        for i in 0..values.len() - xy - x - 1 {
            for (a, b) in [(1, x), (1, xy), (x, xy)] {
                let neg = values[i] < 0.;
                if (values[i + a] < 0.) != neg
                    && (values[i + b] < 0.) != neg
                    && (values[i + a + b] < 0.) == neg
                {
                    let (j, k) = if neg { (i + a, i + b) } else { (i, i + a + b) };
                    let index = if values[j] < values[k] { j } else { k };
                    values[index] = -0.1 * h as f32;
                    count += 1;
                }
            }
        }
        if count == 0 {
            break;
        }
    }
    let mut m = SurfaceNetsBuffer::default();
    surface_nets(
        &values,
        &RuntimeShape::<u32, 3>::new(n),
        [0; 3],
        n.map(|i| i - 1),
        &mut m,
    );
    for p in &mut m.positions {
        for j in 0..3 {
            p[j] = (origin[j] + p[j] as f64 * h) as f32
        }
    }
    m
}
pub fn stl(m: &SurfaceNetsBuffer, path: &str) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    f.write_all(&[0; 80])?;
    f.write_all(&((m.indices.len() / 3) as u32).to_le_bytes())?;
    for tri in m.indices.chunks_exact(3) {
        f.write_all(&[0; 12])?;
        for &i in tri {
            for v in m.positions[i as usize] {
                f.write_all(&v.to_le_bytes())?
            }
        }
        f.write_all(&[0; 2])?
    }
    f.flush()
}
pub mod thinning;
pub mod voxel;
#[test]
fn curvature_reduces_convex_radius_and_preserves_frozen_samples() {
    let surface = |steps, free: bool| {
        refined(
            [32; 3],
            [-16.; 3],
            1.,
            |_, p| p[0].hypot(p[1]).hypot(p[2]) - 8.,
            steps,
            |_| free,
        )
    };
    let a = surface(0, true);
    let b = surface(4, true);
    let c = surface(4, false);
    assert_eq!(a.positions, c.positions);
    let mean = |m: &SurfaceNetsBuffer| {
        m.positions
            .iter()
            .map(|p| p[0].hypot(p[1]).hypot(p[2]))
            .sum::<f32>()
            / m.positions.len() as f32
    };
    assert!(mean(&a) > mean(&b) && mean(&b) > 7.5);
}
pub mod adaptive;
