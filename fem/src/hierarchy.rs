// SPDX-License-Identifier: MIT OR Apache-2.0
//! Adjoint-ranked beam removal with separate connectivity for each removable assembly.
use super::frame::*;
#[derive(Clone, Copy)]
pub struct Member {
    pub ends: [usize; 2],
    pub group: usize,
    pub radius: f64,
}
pub struct Penalty {
    pub count: f64,
    pub length: f64,
    pub junction: f64,
    pub volume: f64,
}
/// A nonzero group can lose an edge only when a path remains inside that group.
/// Input gradients are with respect to area multipliers at unity.
pub fn simplify(
    p: &[V],
    members: &[Member],
    gradient: &[f64],
    cost: &Penalty,
    remove: usize,
) -> Vec<bool> {
    assert_eq!(members.len(), gradient.len());
    let mut adj = vec![vec![]; p.len()];
    for (id, e) in members.iter().enumerate() {
        let [i, j] = e.ends;
        adj[i].push((j, id));
        adj[j].push((i, id));
    }
    let mut keep = vec![true; members.len()];
    let mut degree: Vec<_> = adj.iter().map(Vec::len).collect();
    for _ in 0..remove {
        let mut order = vec![];
        for (id, m) in members.iter().enumerate() {
            if !keep[id] || m.group == 0 {
                continue;
            }
            let [i, j] = m.ends;
            let l = (p[i] - p[j]).norm();
            let complexity = degree[i].saturating_sub(3) + degree[j].saturating_sub(3);
            let saving = cost.count
                + cost.length * l
                + cost.volume * l * m.radius * m.radius
                + cost.junction * complexity as f64;
            order.push((-gradient[id] / saving.max(1e-12), id));
        }
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut changed = false;
        for (_, id) in order {
            let m = members[id];
            let [i, j] = m.ends;
            let mut seen = vec![false; p.len()];
            let mut q = vec![i];
            seen[i] = true;
            while let Some(v) = q.pop() {
                for &(w, k) in &adj[v] {
                    if k != id && keep[k] && !seen[w] && members[k].group == m.group {
                        seen[w] = true;
                        q.push(w)
                    }
                }
            }
            if seen[j] {
                keep[id] = false;
                degree[i] -= 1;
                degree[j] -= 1;
                changed = true;
                break;
            }
        }
        if !changed {
            break;
        }
    }
    keep
}
#[test]
fn bridge_survives() {
    let p = [V::zeros(), V::x(), V::y(), V::z()];
    let edges = [[0, 1], [1, 2], [2, 0], [2, 3]].map(|ends| Member {
        ends,
        radius: 1.,
        group: 1,
    });
    assert_eq!(
        simplify(
            &p,
            &edges,
            &[-1., -2., -3., 0.],
            &Penalty {
                count: 1.,
                length: 0.,
                junction: 0.,
                volume: 0.
            },
            3
        ),
        [false, true, true, true]
    );
}
