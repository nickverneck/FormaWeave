// SPDX-License-Identifier: MIT OR Apache-2.0
//! Sequential simple-point thinning with an exterior zero halo.
//! Preserve foreground 26-connectivity and background 6-connectivity.
fn offsets(n: [usize; 3]) -> Vec<(isize, i32)> {
    let mut out = vec![];
    for z in -1i32..=1 {
        for y in -1i32..=1 {
            for x in -1i32..=1 {
                let r = x * x + y * y + z * z;
                if r > 0 {
                    out.push((
                        x as isize + n[0] as isize * (y as isize + n[1] as isize * z as isize),
                        r,
                    ))
                }
            }
        }
    }
    out
}
fn simple(mask: &[bool], i: usize, delta: &[(isize, i32)], adj: &[[u32; 2]]) -> bool {
    let mut fg = 0u32;
    let mut bg = 0u32;
    let mut faces = 0u32;
    for (j, &(d, r)) in delta.iter().enumerate() {
        if mask[i.wrapping_add_signed(d)] {
            fg |= 1 << j
        } else if r <= 2 {
            bg |= 1 << j;
            if r == 1 {
                faces |= 1 << j
            }
        }
    }
    if fg.count_ones() < 2 || faces == 0 {
        return false;
    }
    for (kind, component, required) in [(0, fg, fg), (1, bg, faces)] {
        let mut seen = 1u32 << required.trailing_zeros();
        let mut visit = seen;
        while visit != 0 {
            let j = visit.trailing_zeros() as usize;
            visit &= visit - 1;
            let next = adj[j][kind] & component & !seen;
            visit |= next;
            seen |= next;
        }
        if required & !seen != 0 {
            return false;
        }
    }
    true
}
pub fn skeleton(n: [usize; 3], rho: &[f64], threshold: f64) -> Vec<(usize, f64, Vec<usize>)> {
    assert!(n.iter().all(|&x| x >= 3) && n.iter().product::<usize>() == rho.len());
    let delta = offsets(n);
    let local = offsets([5; 3]);
    let mut adj = [[0; 2]; 26];
    for (j, &(a, _)) in local.iter().enumerate() {
        for (k, &(b, _)) in local.iter().enumerate() {
            if let Some((_, r)) = local.iter().find(|(d, _)| *d == a - b) {
                adj[j][0] |= 1 << k;
                if *r == 1 {
                    adj[j][1] |= 1 << k
                }
            }
        }
    }
    let mut mask: Vec<_> = rho.iter().map(|&x| x >= threshold).collect();
    let mut active: Vec<_> = (0..rho.len()).filter(|&i| mask[i]).collect();
    let mut dist = vec![0f64; rho.len()];
    for &i in &active {
        let xyz = [i % n[0], i / n[0] % n[1], i / (n[0] * n[1])];
        assert!(
            (0..3).all(|k| xyz[k] > 0 && xyz[k] + 1 < n[k]),
            "pad input with one empty voxel"
        );
        dist[i] = f64::INFINITY;
    }
    // Weighted chamfer transform to the nearest empty voxel centre.
    for reverse in [false, true] {
        if reverse {
            active.reverse()
        }
        for &i in &active {
            for &(d, r) in &delta {
                dist[i] = dist[i].min(dist[i.wrapping_add_signed(d)] + (r as f64).sqrt())
            }
        }
    }
    active.sort_by(|&a, &b| dist[a].total_cmp(&dist[b]));
    loop {
        let before = active.len();
        for &(d, r) in &delta {
            if r != 1 {
                continue;
            }
            let layer: Vec<_> = active
                .iter()
                .copied()
                .filter(|&i| mask[i] && !mask[i.wrapping_add_signed(d)])
                .collect();
            for i in layer {
                if simple(&mask, i, &delta, &adj) {
                    mask[i] = false
                }
            }
        }
        active.retain(|&i| mask[i]);
        if active.len() == before {
            break;
        }
    }
    active
        .into_iter()
        .map(|i| {
            (
                i,
                dist[i] - 0.5,
                delta
                    .iter()
                    .map(|&(d, _)| i.wrapping_add_signed(d))
                    .filter(|&j| mask[j])
                    .collect(),
            )
        })
        .collect()
}
#[test]
fn curved_loop() {
    let mut v = vec![0.; 25 * 25 * 25];
    for (i, x) in v.iter_mut().enumerate() {
        let a = (i % 25) as f64 - 12.;
        let b = (i / 25 % 25) as f64 - 12.;
        let c = (i / 625) as f64 - 12.;
        if (a.hypot(b) - 7.).powi(2) + (c - 0.55 * a).powi(2) < 6. {
            *x = 1.
        }
    }
    let g = skeleton([25; 3], &v, 0.5);
    assert!(g.len() > 25 && g.len() < 100);
    assert!(g.iter().all(|(_, _, v)| v.len() >= 2));
    assert!(g.iter().any(|(i, _, _)| i / 625 > 14));
}
