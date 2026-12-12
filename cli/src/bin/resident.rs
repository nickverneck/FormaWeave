// SPDX-License-Identifier: MIT OR Apache-2.0
use topology::*;
fn main() {
    let gpu = compute::gpu::Backend::connect().unwrap();
    println!("{}", gpu.name);
    for n in [[6, 4, 4], [12, 6, 6]] {
        let g = Grid::new(n, Mode::Space, [1.; 3], 1000., 0.25);
        let i = g.dof(n[0], n[1] / 2, n[2] / 2);
        let f = [g.load(&[(i + 1, -1.)]), g.load(&[(i + 2, 1.)])];
        let bc: Vec<_> = (0..g.size)
            .filter(|i| i / 3 % (n[0] + 1) == 0)
            .map(|i| (i, 0.))
            .collect();
        for steps in [0, 4] {
            let start = std::time::Instant::now();
            let out = gpu.resident(
                n,
                g.stiffness(),
                &f.iter().map(|v| v.as_slice().to_vec()).collect::<Vec<_>>(),
                220,
                steps,
            );
            let w: Vec<_> = out.cells.iter().map(|x| x[1] as f64).collect();
            let volume =
                w.iter().map(|x| ((x - 0.001) / 0.999).cbrt()).sum::<f64>() / w.len() as f64;
            println!(
                "{n:?} updates={steps} wall={:?} volume={volume} stats={:?}",
                start.elapsed(),
                out.stats
            );
            let refs = g.solve(&w, &bc, &f);
            let mut denom = 0.;
            let mut error = 0.;
            for (i, cell) in out.cells.iter().enumerate() {
                let rho = cell[0] as f64;
                let t = (2. * rho - 1.).tanh();
                let proj = 0.5 + 0.5 * t / 1f64.tanh();
                let dc = refs.iter().map(|r| 2. * r.energy[i] / w[i]).sum::<f64>()
                    * 2.997
                    * proj
                    * proj
                    * (1. - t * t)
                    / 1f64.tanh();
                error += (dc - cell[2] as f64).powi(2);
                denom += dc * dc;
            }
            let sensitivity = (error / denom).sqrt();
            println!("dc rel {sensitivity}");
            assert!(sensitivity < 0.002);
            for (j, r) in refs.iter().enumerate() {
                let u = Vector::from_iterator(
                    g.size,
                    out.displacement[j * g.size..][..g.size]
                        .iter()
                        .map(|x| *x as f64),
                );
                let rel = (&u - &r.u).norm() / r.u.norm();
                println!(
                    "u rel {rel} compliance {} cpu {}",
                    u.dot(&f[j]),
                    r.compliance
                );
                assert!(rel < 0.002 && (volume - 0.5).abs() < 0.001);
            }
        }
    }
}
