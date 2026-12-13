// SPDX-License-Identifier: MIT OR Apache-2.0
use compute::gpu::*;
use topology::*;
fn main() {
    let gpu = Backend::connect().unwrap();
    println!("{}", gpu.name);
    for n in [32usize, 64] {
        let grid = Grid::new([n; 3], Mode::Space, [1.; 3], 100., 0.3);
        let mut cells = vec![];
        let mut w = vec![0.; n * n * n];
        for z in 0..n {
            for y in 0..n {
                for x in 0..n {
                    if y < 3 || z < 3 || x == 0 {
                        cells.push(([x as u32, y as u32, z as u32], 1.));
                        w[x + n * (y + n * z)] = 1.;
                    }
                }
            }
        }
        let u: Vec<_> = (0..grid.size)
            .map(|i| {
                if (i / 3).is_multiple_of(n + 1) {
                    0.
                } else {
                    (i as f64).sin()
                }
            })
            .collect();
        let mut reference = vec![0.; grid.size];
        grid.product(&w, &u, &vec![0.; grid.size], &mut reference);
        let (dense, td) = gpu.apply([n; 3], &u, &w, grid.stiffness(), 60);
        let start = std::time::Instant::now();
        let count = cells.len();
        let a = Active::new(cells);
        let ids: Vec<_> = a
            .coordinates
            .iter()
            .flat_map(|&[x, y, z]| {
                let i = grid.dof(x as usize, y as usize, z as usize);
                i..i + 3
            })
            .collect();
        let (v, ts) = gpu.compact(
            &a,
            &ids.iter().map(|&i| u[i] as f32).collect::<Vec<_>>(),
            &grid
                .stiffness()
                .iter()
                .map(|&x| x as f32)
                .collect::<Vec<_>>(),
            60,
        );
        let mut err = 0.;
        let mut norm = 0.;
        for (&i, y) in ids.iter().zip(v) {
            err += (y as f64 - reference[i]).powi(2);
            norm += reference[i].powi(2);
            assert!((dense[i] - y).abs() < 0.001);
        }
        let rel = (err / norm).sqrt();
        assert!(rel < 1e-5);
        println!(
            "n={n} cells={count} nodes={} connectivity={} uniform={td} compact={ts} setup_plus_batch={:?} relative={rel}",
            ids.len() / 3,
            a.connectivity_bytes(),
            start.elapsed()
        );
    }
}
