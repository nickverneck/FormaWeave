// SPDX-License-Identifier: MIT OR Apache-2.0
//! Z-ray voxelization of closed binary STL solids with stratified subcells.
use std::fs;
pub fn fractions(path: &str, n: [usize; 3], o: [f64; 3], h: [f64; 3], s: usize) -> Vec<f64> {
    let b = fs::read(path).unwrap();
    let [nx, ny, nz] = n;
    let mut cols = vec![Vec::new(); nx * ny * s * s];
    let step = [h[0] / s as f64, h[1] / s as f64];
    let count = u32::from_le_bytes(b[80..84].try_into().unwrap()) as usize;
    assert_eq!(b.len(), 84 + 50 * count);
    for t in b[84..].chunks_exact(50) {
        let p = |i: usize, k: usize| {
            let a = 12 + i * 12 + 4 * k;
            f32::from_le_bytes(t[a..a + 4].try_into().unwrap()) as f64 - o[k]
        };
        let range = |k: usize| {
            let a = [p(0, k), p(1, k), p(2, k)];
            (a.into_iter().fold(f64::INFINITY, f64::min) / step[k]).floor() as usize
                ..=((a.into_iter().fold(f64::NEG_INFINITY, f64::max) / step[k]).ceil() as usize)
                    .min(n[k] * s - 1)
        };
        let (a, b, c, d) = (
            p(1, 0) - p(0, 0),
            p(2, 0) - p(0, 0),
            p(1, 1) - p(0, 1),
            p(2, 1) - p(0, 1),
        );
        let det = a * d - b * c;
        if det.abs() < 1e-14 {
            continue;
        }
        for j in range(1) {
            for i in range(0) {
                let x = (i as f64 + 0.500013) * step[0] - p(0, 0);
                let y = (j as f64 + 0.500037) * step[1] - p(0, 1);
                let u = (x * d - y * b) / det;
                let v = (a * y - c * x) / det;
                if u >= 0. && v >= 0. && u + v <= 1. {
                    cols[i + j * nx * s].push((1. - u - v) * p(0, 2) + u * p(1, 2) + v * p(2, 2))
                }
            }
        }
    }
    let mut frac = vec![0.; nx * ny * nz];
    for (i, col) in cols.iter_mut().enumerate() {
        col.sort_by(f64::total_cmp);
        for pair in col.chunks_exact(2) {
            for k in 0..nz {
                let dz =
                    (pair[1].min((k + 1) as f64 * h[2]) - pair[0].max(k as f64 * h[2])).max(0.);
                frac[i % (nx * s) / s + nx * (i / (nx * s * s) + ny * k)] +=
                    dz / h[2] / (s * s) as f64
            }
        }
    }
    frac
}

#[test]
fn volume_of_closed_cube() {
    let p = std::env::temp_dir().join(format!("ge-cube-{}.stl", std::process::id()));
    let mut b = vec![0u8; 80];
    b.extend(12u32.to_le_bytes());
    for axis in 0..3 {
        for face in [0., 1.] {
            for tri in [[0, 1, 2], [1, 3, 2]] {
                b.extend([0; 12]);
                for a in tri {
                    let mut q = [0f32; 3];
                    q[axis] = face;
                    q[(axis + 1) % 3] = (a & 1) as f32;
                    q[(axis + 2) % 3] = (a >> 1) as f32;
                    for x in q {
                        b.extend(x.to_le_bytes())
                    }
                }
                b.extend([0; 2])
            }
        }
    }
    fs::write(&p, b).unwrap();
    let v = fractions(p.to_str().unwrap(), [6; 3], [-0.25; 3], [0.25; 3], 3);
    fs::remove_file(p).unwrap();
    assert!((v.iter().sum::<f64>() - 64.).abs() < 1e-9);
    assert_eq!(v[0], 0.);
}
