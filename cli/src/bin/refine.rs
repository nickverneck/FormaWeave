// SPDX-License-Identifier: MIT OR Apache-2.0
//! Measure one complete resident OC update plus mixed precision final equilibrium recovery.
use topology::*;
fn main() {
    let gpu = compute::gpu::Backend::connect().unwrap();
    println!("{}", gpu.name);
    let pct = std::env::args().nth(1).unwrap_or_default();
    for n in [[12, 6, 6], [50, 50, 40], [200, 250, 100]] {
        if n[0] > 50 && pct != "largest" {
            break;
        }
        let start = std::time::Instant::now();
        let g = Grid::new(n, Mode::Space, [1.; 3], 1000., 0.25);
        let i = g.dof(n[0], n[1] / 2, n[2] / 2) + 1;
        let mut f = vec![0.; g.size];
        f[i] = -1.;
        let out = gpu.resident(n, g.stiffness(), std::slice::from_ref(&f), 560, 1);
        let w: Vec<_> = out.cells.iter().map(|x| x[1] as f64).collect();
        let rho: Vec<_> = out.cells.iter().map(|x| x[0]).collect();
        let mut u: Vec<_> = out.displacement.iter().map(|x| *x as f64).collect();
        println!("{n:?} resident OC {:?} {:?}", start.elapsed(), out.stats);
        let zero = vec![0.; g.size];
        let mut r = zero.clone();
        let mut norm = 1.;
        for j in 0..=4 {
            g.product(&w, &u, &zero, &mut r);
            for (a, y) in r.iter_mut().enumerate() {
                *y = if a / 3 % (n[0] + 1) == 0 {
                    0.
                } else {
                    f[a] - *y
                };
            }
            norm = r.iter().map(|x| x * x).sum::<f64>().sqrt();
            println!(
                "pass={j} residual={norm:e} compliance={} elapsed={:?}",
                -u[i],
                start.elapsed()
            );
            if norm < 1e-5 || j == 4 {
                break;
            }
            for a in &mut r {
                *a /= norm
            }
            let correction = gpu.from_density(
                n,
                g.stiffness(),
                std::slice::from_ref(&r),
                if n[0] > 50 { 1100 } else { 600 },
                0,
                &rho,
            );
            for (v, du) in u.iter_mut().zip(correction.displacement) {
                *v += norm * du as f64
            }
        }
        println!("complete OC + verification {:?}", start.elapsed());
        if n[0] == 12 {
            let bc: Vec<_> = (0..g.size)
                .filter(|a| a / 3 % (n[0] + 1) == 0)
                .map(|x| (x, 0.))
                .collect();
            let r = g.solve(&w, &bc, &[g.load(&[(i, -1.)])]);
            let rel = (&r[0].u - Vector::from_vec(u)).norm() / r[0].u.norm();
            println!("cpu f64 relative u {rel:e}");
            assert!(rel < 1e-4)
        }
        assert!(norm < 1e-5);
    }
}
