// SPDX-License-Identifier: MIT OR Apache-2.0
//! Conservative world-space exclusion for imported boxes and swept rigid parts.
use super::{V, assembly::Bounds};
/// World-aligned cell grid, x fastest, compatible with element density masks.
pub struct Domain {
    pub origin: V,
    pub pitch: f64,
    pub dimensions: [usize; 3],
}
/// Fixed hardware is excluded from the polymer solve. Its modulus is retained
/// separately for a coupled material analysis. Protected lands remain solid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Region {
    Land,
    Clearance,
    Hardware { modulus: f64 },
}
impl Domain {
    pub fn blank(&self) -> Vec<Option<Region>> {
        assert!(
            self.pitch.is_finite() && self.pitch > 0. && self.dimensions.iter().all(|&x| x > 0)
        );
        vec![None; self.dimensions.iter().product()]
    }
    /// Paint a closed box, including touching cells. Report incompatible requirements.
    pub fn add(&self, map: &mut [Option<Region>], b: Bounds, r: Region) -> Result<(), usize> {
        let [nx, ny, nz] = self.dimensions;
        assert_eq!(map.len(), nx * ny * nz);
        if let Region::Hardware { modulus } = r {
            assert!(modulus > 0. && modulus.is_finite());
        }
        let mut ranges = [0..nx, 0..ny, 0..nz];
        for (i, a) in ranges.iter_mut().enumerate() {
            let l = (b.min[i] - self.origin[i]) / self.pitch;
            let h = (b.max[i] - self.origin[i]) / self.pitch;
            assert!(l.is_finite() && h.is_finite() && l <= h);
            a.start = (l.ceil() - 1.) as usize;
            a.end = a.end.min((h.floor() + 1.) as usize);
        }
        let ranges = &ranges;
        let indices = || {
            ranges[2].clone().flat_map(|z| {
                ranges[1]
                    .clone()
                    .flat_map(move |y| ranges[0].clone().map(move |x| x + nx * (y + ny * z)))
            })
        };
        for i in indices() {
            if let Some(old) = map[i]
                && old != r
                && !matches!(
                    (old, r),
                    (Region::Hardware { .. }, Region::Clearance)
                        | (Region::Clearance, Region::Hardware { .. })
                )
            {
                return Err(i);
            }
        }
        for i in indices() {
            if !matches!(map[i], Some(Region::Hardware { .. })) {
                map[i] = Some(r)
            }
        }
        Ok(())
    }
}
pub fn polymer_mask(map: &[Option<Region>]) -> Vec<i8> {
    map.iter()
        .map(|x| match x {
            None => 0,
            Some(Region::Land) => 1,
            _ => -1,
        })
        .collect()
}
/// Rotation about local Z and simultaneous linear translation. Radians.
/// The second derivative bound expands endpoint hulls to include mid-step arcs.
pub fn sweep(b: Bounds, start: (V, f64), end: (V, f64), steps: usize) -> Vec<Bounds> {
    assert!(steps > 0);
    let da = (end.1 - start.1) / steps as f64;
    let mut out = Vec::with_capacity(steps);
    for i in 0..steps {
        let mut lo = V::repeat(f64::INFINITY);
        let mut hi = -lo;
        for x in [b.min.x, b.max.x] {
            for y in [b.min.y, b.max.y] {
                let e = x.hypot(y) * da * da / 8.;
                let pad = V::new(e, e, 0.);
                for j in [i, i + 1] {
                    let u = j as f64 / steps as f64;
                    let (s, c) = (start.1 + u * (end.1 - start.1)).sin_cos();
                    let p = start.0.lerp(&end.0, u) + V::new(c * x - s * y, s * x + c * y, 0.);
                    lo = lo.inf(&(p - pad + V::z() * b.min.z));
                    hi = hi.sup(&(p + pad + V::z() * b.max.z));
                }
            }
        }
        out.push(Bounds { min: lo, max: hi });
    }
    out
}
#[test]
fn curved_motion_and_land_conflict() {
    let d = Domain {
        origin: V::repeat(-5.),
        pitch: 1.,
        dimensions: [10; 3],
    };
    let mut cells = d.blank();
    let p = V::x() * 3.;
    let b = Bounds { min: p, max: p };
    for a in sweep(b, (V::zeros(), 0.), (V::zeros(), std::f64::consts::PI), 7) {
        d.add(&mut cells, a, Region::Clearance).unwrap();
    }
    assert_eq!(polymer_mask(&cells)[585], -1);
    assert!(d.add(&mut cells, b, Region::Land).is_err());
}

/// Imported shape handle and conservative local envelope. Dimensions and
/// reference frames belong to the caller. No nominal hardware is inferred.
pub struct Component<T> {
    pub shape: T,
    pub bounds: Bounds,
    pub modulus: f64,
    pub lands: Vec<Bounds>,
    pub clearance: f64,
    pub tolerance: f64,
    pub motion: Vec<(V, f64)>,
}
impl<T> Component<T> {
    /// Transactional rasterization. The first pose is installed. Lands describe
    /// adjacent material to preserve in the world frame.
    pub fn install(
        &self,
        domain: &Domain,
        cells: &mut [Option<Region>],
        steps: usize,
    ) -> Result<(), usize> {
        assert!(self.clearance >= 0. && self.tolerance >= 0. && !self.motion.is_empty());
        let mut trial = cells.to_vec();
        let p = self.motion[0];
        let installed = sweep(self.bounds, p, p, 1)[0];
        domain.add(
            &mut trial,
            installed,
            Region::Hardware {
                modulus: self.modulus,
            },
        )?;
        let pad = V::repeat(self.clearance + self.tolerance);
        let mut exclude = |b: Bounds| {
            domain.add(
                &mut trial,
                Bounds {
                    min: b.min - pad,
                    max: b.max + pad,
                },
                Region::Clearance,
            )
        };
        exclude(installed)?;
        for positions in self.motion.windows(2) {
            for b in sweep(self.bounds, positions[0], positions[1], steps) {
                exclude(b)?
            }
        }
        for &b in &self.lands {
            domain.add(&mut trial, b, Region::Land)?
        }
        cells.copy_from_slice(&trial);
        Ok(())
    }
}
#[test]
fn failed_component_leaves_no_partial_mask() {
    let grid = Domain {
        origin: V::zeros(),
        pitch: 1.,
        dimensions: [10; 3],
    };
    let mut cells = grid.blank();
    let bounds = Bounds {
        min: V::repeat(2.),
        max: V::repeat(3.),
    };
    let mut item = Component {
        shape: "slider",
        bounds,
        modulus: 100.,
        lands: vec![bounds],
        clearance: 0.2,
        tolerance: 0.1,
        motion: vec![(V::zeros(), 0.), (V::x() * 4., 0.)],
    };
    assert!(item.install(&grid, &mut cells, 2).is_err());
    assert_eq!(cells, grid.blank());
    item.lands.clear();
    item.install(&grid, &mut cells, 2).unwrap();
    assert_eq!(cells[226], Some(Region::Clearance));
}
