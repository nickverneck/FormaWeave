// SPDX-License-Identifier: MIT OR Apache-2.0
use compute::*;
use fast_surface_nets::{SurfaceNetsBuffer, ndshape::RuntimeShape, surface_nets};
pub fn mesh(
    n: [u32; 3],
    origin: [f64; 3],
    h: f64,
    sample: impl Fn([usize; 3], [f64; 3]) -> f64 + Sync,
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
