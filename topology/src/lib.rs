// SPDX-License-Identifier: MIT OR Apache-2.0
pub use fem::*;
pub struct Settings {
    pub volume: f64,
    pub radius: f64,
    pub penalty: f64,
    pub continuation: f64,
    pub beta: f64,
    pub sensitivity: bool,
    pub mirror_y: bool,
    pub iterations: usize,
    pub tolerance: f64,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            volume: 0.45,
            radius: 1.6,
            penalty: 3.,
            continuation: 0.,
            beta: 0.,
            sensitivity: false,
            mirror_y: false,
            iterations: 160,
            tolerance: 0.005,
        }
    }
}
pub fn optimize(
    g: &Grid,
    bc: &[(usize, f64)],
    f: &[Vector],
    mask: &[i8],
    s: &Settings,
    mut visit: impl FnMut(usize, f64, f64, &[f64], &[ResultField]) -> bool,
) -> Vec<f64> {
    assert!(bc.iter().all(|b| b.1 == 0.) && s.radius > 0. && s.iterations > 0 && s.penalty >= 1.);
    let [nx, ny, _] = g.n;
    let n = g.cells.len();
    assert_eq!(mask.len(), n);
    let mirror = |i: usize| i % nx + nx * (ny - 1 - i / nx % ny + ny * (i / nx / ny));
    let mut filter = vec![vec![]; n];
    let rad = s.radius.ceil() as usize;
    for i in 0..n {
        if s.mirror_y {
            assert_eq!(mask[i], mask[mirror(i)])
        }
        let a = [i % nx, i / nx % ny, i / nx / ny];
        let range = |k: usize| a[k].saturating_sub(rad)..=(a[k] + rad).min(g.n[k] - 1);
        let mut sum = 0.;
        for z in range(2) {
            for y in range(1) {
                for x in range(0) {
                    let dist = ([x, y, z]
                        .iter()
                        .zip(a)
                        .map(|(&v, u)| v.abs_diff(u).pow(2))
                        .sum::<usize>() as f64)
                        .sqrt();
                    if dist < s.radius {
                        filter[i].push((x + nx * (y + ny * z), s.radius - dist));
                        sum += s.radius - dist
                    }
                }
            }
        }
        for v in &mut filter[i] {
            v.1 /= sum
        }
    }
    let target = s.volume * n as f64;
    let bound = |i: usize, x: f64| match mask[i] {
        1 => 1.,
        -1 => 0.,
        _ => x,
    };
    let physical = |x: &[f64]| {
        let mut y = vec![];
        let mut deriv = vec![];
        for i in 0..n {
            let a = if s.sensitivity {
                x[i]
            } else {
                filter[i].iter().map(|&(j, w)| x[j] * w).sum()
            };
            let t = (s.beta * (a - 0.5)).tanh();
            let b = (s.beta * 0.5).tanh();
            y.push(bound(i, if s.beta == 0. { a } else { 0.5 + 0.5 * t / b }));
            deriv.push(if mask[i] != 0 {
                0.
            } else if s.beta == 0. {
                1.
            } else {
                s.beta * (1. - t * t) / (2. * b)
            });
        }
        (y, deriv)
    };
    let mut x = vec![0.; n];
    let (mut lo, mut hi) = (0., 1.);
    for _ in 0..45 {
        let mid = (lo + hi) / 2.;
        for (i, value) in x.iter_mut().enumerate() {
            *value = bound(i, mid)
        }
        if physical(&x).0.iter().sum::<f64>() > target {
            hi = mid
        } else {
            lo = mid
        }
    }
    assert!(
        (physical(&x).0.iter().sum::<f64>() - target).abs() < 1e-5,
        "infeasible volume"
    );
    let mut change = 1.;
    for it in 0..s.iterations {
        let (rho, dp) = physical(&x);
        let p = if s.continuation > 0. {
            s.penalty.min(1. + it as f64 * s.continuation)
        } else {
            s.penalty
        };
        let w: Vec<_> = rho.iter().map(|r| 0.0001 + 0.9999 * r.powf(p)).collect();
        let fields = g.solve(&w, bc, f);
        if !visit(
            it,
            fields.iter().map(|r| r.compliance).sum(),
            change,
            &rho,
            &fields,
        ) || it + 1 == s.iterations
            || (change < s.tolerance && p == s.penalty)
        {
            return rho;
        }
        let mut dc = vec![0.; n];
        let mut dv = vec![0.; n];
        for i in 0..n {
            let grad = 2. * fields.iter().map(|r| r.energy[i]).sum::<f64>() / w[i]
                * 0.9999
                * p
                * rho[i].powf(p - 1.)
                * dp[i];
            for &(j, a) in &filter[i] {
                if s.sensitivity {
                    dc[j] += a * x[i] * grad / x[j].max(0.001);
                    dv[j] = dp[j]
                } else {
                    dc[j] += a * grad;
                    dv[j] += a * dp[i]
                }
            }
        }
        let mut next = x.clone();
        let (mut low, mut high) = (-60., 60.);
        for _ in 0..45 {
            let mid: f64 = (low + high) / 2.;
            for i in 0..n {
                let j = if s.mirror_y { mirror(i) } else { i };
                let ratio = (dc[i] + dc[j]).max(1e-30) / (dv[i] + dv[j]).max(1e-20);
                next[i] = bound(
                    i,
                    (x[i] * (ratio / mid.exp()).sqrt())
                        .clamp((x[i] - 0.2).max(0.0001), (x[i] + 0.2).min(1.)),
                )
            }
            if physical(&next).0.iter().sum::<f64>() > target {
                low = mid
            } else {
                high = mid
            }
        }
        change = x
            .iter()
            .zip(&next)
            .map(|(a, b)| (a - b).abs())
            .fold(0., f64::max);
        x = next
    }
    unreachable!()
}
pub fn beam(g: &Grid, mbb: bool) -> (Vec<(usize, f64)>, Vector) {
    let [x, y, z] = g.n;
    let mut bc = vec![];
    let mut f = Vector::zeros(g.size);
    for k in 0..if g.d == 3 { z + 1 } else { 1 } {
        for j in 0..=y {
            for a in 0..if mbb { 1 } else { g.d } {
                bc.push((g.dof(0, j, k) + a, 0.))
            }
        }
        if mbb {
            bc.push((g.dof(x, 0, k) + 1, 0.))
        }
        f[if mbb {
            g.dof(0, y, k)
        } else {
            g.dof(x, y / 2, k)
        } + 1] = -1.;
    }
    (bc, f)
}
/// Remove unprotected leaf branches, leaving terminal paths and cycles.
/// The caller must recheck mechanical stability after pruning.
pub fn prune_leaves(
    n: usize,
    edges: &[(usize, usize)],
    terminals: &[usize],
) -> Vec<(usize, usize)> {
    let mut out = edges.to_vec();
    loop {
        let mut d = vec![0; n];
        for &(a, b) in &out {
            d[a] += 1;
            d[b] += 1
        }
        let old = out.len();
        out.retain(|&(a, b)| [a, b].iter().all(|&i| d[i] > 1 || terminals.contains(&i)));
        if out.len() == old {
            return out;
        }
    }
}
/// Return indices of nondominated alternatives for two costs to minimize.
pub fn pareto(costs: &[[f64; 2]]) -> Vec<usize> {
    costs
        .iter()
        .enumerate()
        .filter(|(_, x)| {
            !costs
                .iter()
                .any(|y| y[0] <= x[0] && y[1] <= x[1] && (y[0] < x[0] || y[1] < x[1]))
        })
        .map(|(i, _)| i)
        .collect()
}
pub mod fidelity;
