// SPDX-License-Identifier: MIT OR Apache-2.0
use serde_json::{Value, json};
use topology::frame::*;
fn main() {
    let path = std::env::args().nth(1).unwrap();
    let s: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let nodes: Vec<[f64; 3]> = serde_json::from_value(s["nodes"].clone()).unwrap();
    let pts: Vec<_> = nodes.into_iter().map(V::from).collect();
    let edges: Vec<(usize, usize, f64, bool, f64)> =
        serde_json::from_value(s["edges"].clone()).unwrap();
    let beams: Vec<_> = edges
        .iter()
        .map(|&(i, j, r, _, e)| Beam::new(&pts, i, j, e, 0.33, r))
        .collect();
    let springs: Vec<f64> = serde_json::from_value(s["springs"].clone()).unwrap();
    let matrix = |key: &str| {
        let v: Vec<Vec<f64>> = serde_json::from_value(s[key].clone()).unwrap();
        Matrix::from_fn(v.len(), v[0].len(), |i, j| v[i][j])
    };
    let f = matrix("loads").transpose();
    let obs = matrix("obs");
    let weight = s["optical"].as_f64().unwrap();
    let budget = s["budget"].as_f64().unwrap();
    let dv: Vec<_> = edges
        .iter()
        .zip(&beams)
        .map(|(e, b)| if e.3 { 0. } else { b.length * e.2.powi(2) })
        .collect();
    let target = budget * dv.iter().sum::<f64>();
    let mut x: Vec<f64> = dv
        .iter()
        .map(|&w| if w > 0. { budget } else { 1. })
        .collect();
    let mut norm = vec![];
    let mut history = vec![];
    let it = s["steps"].as_u64().unwrap();
    for step in 0..=it {
        let result = solve(&beams, &x, &springs, &f, &obs, &norm, weight);
        if norm.is_empty() {
            norm = result.costs.clone();
            if it > 0 {
                continue;
            }
        }
        let score = result
            .costs
            .iter()
            .enumerate()
            .map(|(i, c)| c / norm[i].max(1e-12) * if i % 2 == 0 { 1. } else { weight })
            .sum::<f64>()
            / (f.ncols() as f64 * (1. + weight));
        history.push(score);
        if step == it {
            let u: Vec<Vec<_>> = result
                .u
                .column_iter()
                .map(|x| x.as_slice().to_vec())
                .collect();
            let stress: Vec<_> = beams
                .iter()
                .enumerate()
                .map(|(i, b)| {
                    let mut peak = 0f64;
                    let r = edges[i].2 * x[i].sqrt();
                    for j in 0..f.ncols() {
                        let q = (b.axial * x[i] + b.flex * x[i].powi(2)) * b.local(&result.u, j);
                        for p in [0, 6] {
                            peak = peak.max(
                                (q[p].abs() + 4. * q[p + 4].hypot(q[p + 5]) / r)
                                    / (std::f64::consts::PI * r * r),
                            )
                        }
                    }
                    peak
                })
                .collect();
            let mut keep = vec![true; edges.len()];
            let mut gradient = vec![];
            if let Some(g) = s.get("groups") {
                use topology::hierarchy::*;
                let adj = solve(&beams, &x, &springs, &f, &obs, &result.costs, weight);
                let members: Vec<_> = edges
                    .iter()
                    .enumerate()
                    .map(|(k, e)| Member {
                        ends: [e.0, e.1],
                        group: g[k].as_u64().unwrap() as usize,
                        radius: e.2,
                    })
                    .collect();
                let [count, length, junction, volume]: [f64; 4] =
                    serde_json::from_value(s["penalty"].clone()).unwrap();
                keep = simplify(
                    &pts,
                    &members,
                    &adj.grad,
                    &Penalty {
                        count,
                        length,
                        junction,
                        volume,
                    },
                    s["remove"].as_u64().unwrap() as usize,
                );
                gradient = adj.grad;
            }
            println!(
                "{}",
                json!({"keep":keep,"gradient":gradient,"areas":x,"stress":stress,"history":history,"costs":result.costs,"residual":result.residual,"u":u})
            );
            break;
        }
        let (mut lo, mut hi) = (-50., 50.);
        let mut next = x.clone();
        for _ in 0..50 {
            let mid: f64 = (lo + hi) / 2.;
            let lambda = mid.exp();
            let mut vol = 0.;
            for i in 0..x.len() {
                if dv[i] > 0. {
                    next[i] = (x[i] * (-result.grad[i] / dv[i] / lambda).max(1e-12).powf(0.31))
                        .clamp((x[i] - 0.14).max(0.018), (x[i] + 0.14).min(1.));
                    vol += next[i] * dv[i]
                }
            }
            if vol > target { lo = mid } else { hi = mid }
        }
        x = next;
    }
}
