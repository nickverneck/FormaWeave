// SPDX-License-Identifier: MIT OR Apache-2.0
use topology::*;
fn main() {
    let n = [16, 8, 8];
    let g = Grid::new(n, Mode::Space, [1.; 3], 1., 0.3);
    let w: Vec<_> = (0..g.cells.len())
        .map(|i| 0.5 + 0.5 * (i % 10) as f64 / 10.)
        .collect();
    let f = g.load(&[(g.dof(16, 4, 4) + 1, -1.)]);
    let bc: Vec<_> = (0..g.size)
        .filter(|i| i / 3 % 17 == 0)
        .map(|i| (i, 0.))
        .collect();
    let r = g.solve(&w, &bc, std::slice::from_ref(&f));
    for (depth, block) in [(0, false), (0, true), (1, true), (2, true)] {
        let now = std::time::Instant::now();
        let (a, it, res) =
            multilevel::pcg(n, w.clone(), &f, Vector::zeros(g.size), depth, 2, block);
        let err = (&a - &r[0].u).norm() / a.norm();
        println!(
            "depth={depth} block={block} iterations={it} time={:?} residual={res} rel={err}",
            now.elapsed()
        );
        assert!(err < 1e-5)
    }
}
