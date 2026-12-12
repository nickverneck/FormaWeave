// SPDX-License-Identifier: MIT OR Apache-2.0
use topology::*;
fn main() {
    let gpu = compute::gpu::Backend::connect().unwrap();
    println!("{}", gpu.name);
    for n in [
        [50, 50, 40],
        [100, 50, 50],
        [100, 100, 50],
        [100, 100, 100],
        [125, 125, 128],
        [200, 250, 100],
    ] {
        let nodes = n.map(|i| i + 1).iter().product::<usize>();
        let ne = n.iter().product::<usize>();
        if ne < 2_000_000 && std::env::args().any(|s| s == "extended") {
            continue;
        }
        if ne < 5_000_000 && std::env::args().any(|s| s == "largest") {
            continue;
        }
        let buf = 72 * nodes;
        println!(
            "{ne} elements estimated storage+readback {} bytes",
            2 * (buf + 16 * ne) + 2450
        );
        if buf > gpu.capacity().0 || buf + 16 * ne + 24 > gpu.capacity().1 {
            println!("skip adapter limit");
            continue;
        }
        let g = Grid::new(n, Mode::Space, [1.; 3], 1000., 0.25);
        let i = g.dof(n[0], n[1] / 2, n[2] / 2);
        let mut f = vec![0.; g.size];
        f[i + 1] = -1.;
        let start = std::time::Instant::now();
        let out = gpu.resident(n, g.stiffness(), &[f], 560, 1);
        let elapsed = start.elapsed();
        let w: Vec<_> = out.cells.iter().map(|x| x[1] as f64).collect();
        let volume = w.iter().map(|x| ((x - 0.001) / 0.999).cbrt()).sum::<f64>() / w.len() as f64;
        let u: Vec<_> = out.displacement.iter().map(|x| *x as f64).collect();
        let mut y = vec![0.; g.size];
        g.product(&w, &u, &vec![0.; g.size], &mut y);
        y[i + 1] += 1.;
        let residual = y
            .iter()
            .enumerate()
            .filter(|(i, _)| i / 3 % (n[0] + 1) != 0)
            .map(|(_, x)| x * x)
            .sum::<f64>()
            .sqrt();
        println!(
            "1 OC update, 2 solves wall={elapsed:?} volume={volume} compliance={} true_residual={residual} stats={:?}",
            -u[i + 1],
            out.stats
        );
        if let Ok(stats) = std::fs::read_to_string("/proc/self/status")
            && let Some(line) = stats.lines().find(|l| l.starts_with("VmHWM"))
        {
            println!("{line}")
        }
    }
}
