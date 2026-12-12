// SPDX-License-Identifier: MIT OR Apache-2.0
//! Deterministic synthetic examples. Output goes under the supplied directory.
use geometry_core::{V, assembly::*};
use lattice::{Cell, branches::*, diamond_skin, rounded, union};
use std::{fs, path::Path, time::Instant};
use topology::*;
fn optimize_example(root: &Path, name: &str) {
    let now = Instant::now();
    let n = match name {
        "bracket" => [10, 7, 3],
        "ring" => [22, 22, 1],
        _ => [30, 10, 1],
    };
    let [nx, ny, _] = n;
    let g = Grid::new(
        n,
        if n[2] > 1 { Mode::Space } else { Mode::Stress },
        [1.; 3],
        1.,
        0.27,
    );
    let (mut bc, mut f) = beam(&g, name == "mbb");
    let mut mask = vec![0; g.cells.len()];
    if name == "ring" {
        bc.clear();
        f.fill(0.);
        for y in 0..ny {
            for x in 0..nx {
                let d = (x as f64 - 10.5).hypot(y as f64 - 10.5);
                mask[y * nx + x] = if !(4.5..=11.).contains(&d) {
                    -1
                } else if !(5.5..=10.).contains(&d) {
                    1
                } else {
                    0
                };
            }
        }
        for y in 9..=13 {
            for a in 0..2 {
                bc.push((g.dof(0, y, 0) + a, 0.));
            }
            f[g.dof(nx, y, 0) + 1] = -0.2;
        }
    }
    if name == "bracket" {
        for (i, t) in mask.iter_mut().enumerate() {
            let x = i % nx;
            let y = i / nx % ny;
            if x == 0 || x >= nx - 2 && y.abs_diff(ny / 2) <= 1 {
                *t = 1
            } else if x >= nx / 2 && y >= ny - 2 {
                *t = -1
            }
        }
    }
    let mut history = String::from("iteration,compliance,change,residual\n");
    let settings = Settings {
        iterations: 14,
        volume: 0.44,
        ..Default::default()
    };
    let rho = optimize(&g, &bc, &[f], &mask, &settings, |i, c, d, _, r| {
        history.push_str(&format!("{i},{c},{d},{}\n", r[0].residual));
        true
    });
    println!(
        "{name} cells={} elapsed_ms={} last_evaluation={}",
        rho.len(),
        now.elapsed().as_millis(),
        history.lines().last().unwrap()
    );
    fs::write(root.join(format!("{name}.csv")), history).unwrap();
    let mut svg = format!(
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">"#,
        nx * 20,
        ny * 20,
        nx,
        ny
    );
    for y in 0..ny {
        for x in 0..nx {
            let a = rho[x + nx * (ny - 1 - y + ny * (n[2] / 2))];
            svg += &format!(
                "<rect x=\"{x}\" y=\"{y}\" width=\"1\" height=\"1\" fill=\"rgb(10,87,98)\" opacity=\"{a:.3}\"/>"
            );
        }
    }
    fs::write(root.join(format!("{name}.svg")), svg + "</svg>").unwrap();
    fs::write(
        root.join(format!("{name}.json")),
        serde_json::json!({"grid":n,"density":rho}).to_string(),
    )
    .unwrap();
}
fn shape(name: &str, root: &Path) {
    let mut bins = Bricks::new(3., 2.);
    for i in 0..5 {
        let a = i as f64 * std::f64::consts::TAU / 5.;
        let v = V::new(a.cos(), a.sin(), 0.);
        let line = lattice::spline(
            &[
                (v * 7. - V::z() * 10., 1.8),
                (v * 8. - V::z() * 7., 1.6),
                (V::zeros(), 1.2),
                (v * 4. + V::z() * 7., 1.5),
                (v * 6. + V::z() * 9., 2.),
            ],
            10,
        );
        for w in line.windows(2) {
            bins.add(Segment {
                a: w[0].0,
                b: w[1].0,
                ra: w[0].1,
                rb: w[1].1,
                k: 0.8,
                id: i,
            })
        }
    }
    let start = Instant::now();
    let m = meshing::mesh([81; 3], [-12.01; 3], 0.3, |_, p| {
        let [x, y, z] = p;
        match name {
            "organic" => bins.field(V::from(p)),
            "block" => Cell::Gyroid
                .field(V::from(p), 5., 0.42 + 0.018 * x)
                .max(rounded(x, y, 17., 17., 1.).max(z.abs() - 7.)),
            "curved" => {
                let arc = y.atan2(x) * 7.;
                let d = x.hypot(y) - 7.;
                let pitch = std::f64::consts::TAU * 7. / 10.;
                union(
                    diamond_skin(arc, z, d, pitch, 0.48, 0.2),
                    d.hypot(z.abs() - 8.) - 0.73,
                    0.3,
                )
                .max(z.abs() - 8.8)
            }
            #[cfg(feature = "optics")]
            "corridor" => corridor().margin(x, y, z).max(z.abs() - 8.),
            _ => unreachable!(),
        }
    });
    assert!(!m.indices.is_empty());
    println!(
        "{name} combined_field_mesh_ms={} triangles={}",
        start.elapsed().as_millis(),
        m.indices.len() / 3
    );
    meshing::stl(&m, root.join(format!("{name}.stl")).to_str().unwrap()).unwrap();
}
#[cfg(feature = "optics")]
fn corridor() -> optics::keepout::Envelope {
    use optics::keepout::*;
    Envelope {
        stops: vec![
            Stop {
                z: -8.,
                radius: 2.,
                half: [0.; 2],
            },
            Stop {
                z: 2.,
                radius: 4.,
                half: [0.; 2],
            },
            Stop {
                z: 8.,
                radius: 0.8,
                half: [6., 3.],
            },
        ],
    }
}
fn main() {
    let mut args = std::env::args().skip(1);
    let selection = args.next().unwrap_or_else(|| "all".into());
    let path = args.next().unwrap_or_else(|| "build/demo".into());
    let root = Path::new(&path);
    fs::create_dir_all(root).unwrap();
    let mut matched = false;
    for name in [
        "cantilever",
        "mbb",
        "bracket",
        "ring",
        "organic",
        "block",
        "curved",
        "insertion",
        "pruning",
        "tradeoff",
        #[cfg(feature = "optics")]
        "rays",
        #[cfg(feature = "optics")]
        "corridor",
    ] {
        if selection != "all" && selection != name {
            continue;
        }
        matched = true;
        match name {
            "cantilever" | "mbb" | "bracket" | "ring" => optimize_example(root, name),
            "insertion" => {
                let a = Bounds {
                    min: V::zeros(),
                    max: V::repeat(1.),
                };
                let b = Bounds {
                    min: V::x() * 4.,
                    max: V::x() * 4. + a.max,
                };
                println!("contact interval {:?}", insertion(a, 9. * V::x(), b))
            }
            "pruning" => println!(
                "terminal path {:?}",
                prune_leaves(6, &[(0, 1), (1, 2), (1, 3), (3, 4), (4, 5)], &[0, 2])
            ),
            "tradeoff" => {
                let mut costs = vec![];
                for height in 1..=10 {
                    let g = Grid::new([16, height, 1], Mode::Stress, [1.; 3], 1., 0.25);
                    let (b, f) = beam(&g, false);
                    costs.push([
                        g.cells.len() as f64,
                        g.solve(&vec![1.; g.cells.len()], &b, &[f])[0].compliance,
                    ]);
                }
                println!("volume and compliance frontier {:?}", pareto(&costs));
                fs::write(
                    root.join("tradeoff.json"),
                    serde_json::to_vec(&costs).unwrap(),
                )
                .unwrap();
            }
            #[cfg(feature = "optics")]
            "rays" => {
                use optics::*;
                for slope in [-0.1, 0., 0.1] {
                    println!(
                        "{:?}",
                        trace(
                            Ray { height: 0., slope },
                            &[
                                Surface::refracting(8., 5., 2., 1., 1.5),
                                Surface::refracting(1., -6., 2., 1.5, 1.)
                            ]
                        )
                        .unwrap()
                    )
                }
            }
            _ => shape(name, root),
        }
    }
    assert!(matched, "unknown or disabled example");
}
