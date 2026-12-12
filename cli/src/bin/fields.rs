// SPDX-License-Identifier: MIT OR Apache-2.0
use lattice::{Cell, V};
use std::{hint::black_box, time::Instant};
fn main() {
    for n in [32usize, 64, 96] {
        let start = Instant::now();
        let mut field = Vec::with_capacity(n.pow(3));
        for i in 0..n.pow(3) {
            let p = V::new((i % n) as f64, (i / n % n) as f64, (i / n / n) as f64)
                - V::repeat(n as f64 / 2.);
            field.push(
                Cell::Gyroid
                    .field(p, 10., 0.9)
                    .max(p.norm() - n as f64 * 0.4),
            );
        }
        let sample = start.elapsed();
        let start = Instant::now();
        let mesh = meshing::mesh([n as u32; 3], [0.; 3], 1., |[x, y, z], _| {
            field[x + n * (y + n * z)]
        });
        let extraction = start.elapsed();
        let rho: Vec<_> = field.iter().map(|&x| f64::from(x < 0.)).collect();
        let start = Instant::now();
        let graph = meshing::thinning::skeleton([n; 3], black_box(&rho), 0.5);
        println!(
            "n={n} lattice_sdf={sample:?} surface_nets={extraction:?} thinning={:?} faces={} medial_nodes={}",
            start.elapsed(),
            mesh.indices.len() / 3,
            graph.len()
        );
    }
}
