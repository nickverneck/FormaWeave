// SPDX-License-Identifier: MIT OR Apache-2.0
use topology::*;
fn main() {
    let gpu = compute::gpu::Backend::connect().unwrap();
    println!("{}", gpu.name);
    for n in [
        [100, 50, 20],
        [125, 100, 20],
        [125, 100, 40],
        [200, 125, 40],
        [250, 200, 40],
        [250, 200, 100],
    ] {
        let g = Grid::new(n, Mode::Space, [2., 2., 1.25], 1000., 0.25);
        let w: Vec<_> = (0..g.cells.len())
            .map(|i| 0.1 + (i % 10) as f64 * 0.1)
            .collect();
        let u: Vec<_> = (0..g.size).map(|i| (i as f64 * 1.39).sin()).collect();
        let mut out = vec![0.; g.size];
        let s = out.clone();
        let start = std::time::Instant::now();
        for _ in 0..5 {
            g.product(&w, &u, &s, &mut out);
        }
        let cpu = start.elapsed().as_secs_f64() * 200.;
        let wall = std::time::Instant::now();
        let (y, t) = gpu.apply(n, &u, &w, g.stiffness(), 30);
        let err = (out
            .iter()
            .zip(y)
            .map(|(a, b)| (a - b as f64).powi(2))
            .sum::<f64>()
            / out.iter().map(|a| a * a).sum::<f64>())
        .sqrt();
        println!(
            "{n:?} CPU_ms={cpu} GPU_batch_ms={} whole_31_ms={} rel_L2={err}",
            t * 1000.,
            wall.elapsed().as_secs_f64() * 1000.
        );
        if let Ok(stats) = std::fs::read_to_string("/proc/self/status")
            && let Some(line) = stats.lines().find(|l| l.starts_with("VmHWM"))
        {
            println!("{line}")
        }

        assert!(err < 1e-5);
    }
}
