// SPDX-License-Identifier: MIT OR Apache-2.0
#[cfg(test)]
mod tests {
    use topology::*;
    #[test]
    fn patches() {
        for mode in [Mode::Stress, Mode::Strain, Mode::Space] {
            let g = Grid::new([4, 2, 1], mode, [1.; 3], 100., 0.25);
            let mut bc = vec![];
            let mut f = Vector::zeros(g.size);
            for z in 0..g.d - 1 {
                for y in 0..3 {
                    bc.push((g.dof(0, y, z), 0.));
                    f[g.dof(4, y, z)] = if y == 1 { 1. } else { 0.5 } / (g.d - 1) as f64;
                }
            }
            bc.push((1, 0.));
            if g.d == 3 {
                bc.extend([(2, 0.), (g.dof(0, 2, 0) + 2, 0.)])
            }
            let r = &g.solve(&[1.; 8], &bc, &[f])[0];
            let expected = if matches!(mode, Mode::Strain) {
                0.0375
            } else {
                0.04
            };
            assert!((r.u[g.dof(4, 0, 0)] / expected - 1.).abs() < 1e-6);
            assert!(
                r.residual < 1e-7
                    && (r.compliance - 2. * r.energy.iter().sum::<f64>()).abs() < 1e-9
            );
            assert!(r.stress.iter().all(|s| (s[0] - 1.).abs() < 1e-7))
        }
    }
    #[test]
    fn beams() {
        for (mode, n, mbb) in [
            (Mode::Stress, [24, 8, 1], false),
            (Mode::Stress, [24, 8, 1], true),
            (Mode::Space, [10, 4, 3], false),
        ] {
            let g = Grid::new(n, mode, [1.; 3], 1., 0.3);
            let (bc, f) = beam(&g, mbb);
            let mut hist = vec![];
            let r = optimize(
                &g,
                &bc,
                &[f],
                &vec![0; g.cells.len()],
                &Settings::default(),
                |i, c, d, _, fields| {
                    assert!(fields[0].residual < 1e-7);
                    hist.push((i, c, d));
                    true
                },
            );
            println!("{n:?} mbb={mbb} {:?} {:?}", hist[0], hist.last());
            assert!(
                hist.last().unwrap().1 < hist[0].1
                    && hist.last().unwrap().2 < 0.005
                    && (r.iter().sum::<f64>() / r.len() as f64 - 0.45).abs() < 0.001
            );
        }
    }
    #[test]
    fn displacement_control() {
        let g = Grid::new([3, 2, 1], Mode::Stress, [2., 1., 0.5], 150., 0.);
        let mut bc = vec![(1, 0.)];
        for y in 0..3 {
            bc.extend([(g.dof(0, y, 0), 0.), (g.dof(3, y, 0), 0.06)])
        }
        let sol = g.solve(&[1.; 6], &bc, &[Vector::zeros(g.size)]);
        for s in &sol[0].stress {
            assert!((s[0] - 1.5).abs() < 1e-7);
        }
    }
    #[test]
    fn constraints() {
        let g = Grid::new([8, 4, 1], Mode::Stress, [1.; 3], 1., 0.3);
        let (bc, f) = beam(&g, false);
        let mut mask = [0; 32];
        mask[0] = 1;
        mask[24] = 1;
        mask[10] = -1;
        mask[18] = -1;
        for sensitivity in [false, true] {
            let s = Settings {
                mirror_y: true,
                beta: 2.,
                continuation: 0.25,
                sensitivity,
                iterations: 15,
                ..Settings::default()
            };
            let run = || {
                optimize(
                    &g,
                    &bc,
                    &[f.clone(), g.load(&[(g.dof(8, 0, 0), 1.)])],
                    &mask,
                    &s,
                    |_, _, _, _, _| true,
                )
            };
            let r = run();
            assert_eq!(r, run());
            assert_eq!(r[0], 1.);
            assert_eq!(r[10], 0.);
            assert!((r.iter().sum::<f64>() / 32. - s.volume).abs() < 0.001);
            for i in 0..16 {
                assert!((r[i] - r[i % 8 + 8 * (3 - i / 8)]).abs() < 1e-9)
            }
        }
    }
    #[test]
    fn sphere() {
        let m = meshing::mesh([33; 3], [-1.6; 3], 0.1, |_, p| {
            lattice::V::from(p).norm() - 1.
        });
        let mut edges = std::collections::HashMap::new();
        for face in m.indices.chunks_exact(3) {
            for j in 0..3 {
                let a = face[j];
                let b = face[(j + 1) % 3];
                *edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        assert!(edges.values().all(|&c| c == 2));
        assert!(
            m.positions
                .iter()
                .all(|p| (lattice::V::from(p.map(f64::from)).norm() - 1.).abs() < 0.01)
        );
    }
}
