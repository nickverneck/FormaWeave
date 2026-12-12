// SPDX-License-Identifier: MIT OR Apache-2.0
use super::*;
use faer::{
    Mat, Side,
    prelude::Solve,
    sparse::{SparseColMat, Triplet},
};
use rayon::prelude::*;
impl Grid {
    pub fn stiffness(&self) -> &[f64] {
        self.k.as_slice()
    }
    /// Apply element stiffness on active cells without assembling a global matrix.
    pub fn product(&self, w: &[f64], u: &[f64], springs: &[f64], out: &mut [f64]) {
        for i in 0..self.size {
            out[i] = u[i] * springs[i]
        }
        let mut local = [0.; 24];
        for (ids, &a) in self.cells.iter().zip(w) {
            if a <= 0. {
                continue;
            }
            for (j, &id) in ids.iter().enumerate() {
                local[j] = u[id]
            }
            for (i, &id) in ids.iter().enumerate() {
                let mut val = 0.;
                for (j, &value) in local.iter().take(ids.len()).enumerate() {
                    val += self.k[(j, i)] * value
                }
                out[id] += a * val
            }
        }
    }
    /// Compact active DOFs and reuse a sparse Cholesky factor across loads.
    pub fn supported(&self, w: &[f64], springs: &[f64], loads: &[Vector]) -> Vec<ResultField> {
        let mut map = vec![usize::MAX; self.size];
        let mut n = 0;
        let mut trip = Vec::new();
        for (ids, &a) in self.cells.iter().zip(w) {
            if a <= 0. {
                continue;
            }
            for &i in ids {
                if map[i] == usize::MAX {
                    map[i] = n;
                    n += 1;
                }
            }
            for (i, &ii) in ids.iter().enumerate() {
                for (j, &jj) in ids[..=i].iter().enumerate() {
                    let (x, y) = (map[ii], map[jj]);
                    trip.push(Triplet::new(x.max(y), x.min(y), a * self.k[(i, j)]))
                }
            }
        }
        for (i, &s) in springs.iter().enumerate() {
            if s > 0. {
                assert!(map[i] < n);
                trip.push(Triplet::new(map[i], map[i], s))
            }
        }
        let matrix = SparseColMat::<usize, f64>::try_new_from_triplets(n, n, &trip).unwrap();
        drop(trip);
        let mut rhs = Mat::zeros(n, loads.len());
        for (j, f) in loads.iter().enumerate() {
            for i in 0..self.size {
                if f[i] != 0. {
                    rhs[(map[i], j)] = f[i]
                }
            }
        }
        let factor = matrix.sp_cholesky(Side::Lower).unwrap();
        let sol = factor.solve(&rhs);
        loads
            .par_iter()
            .enumerate()
            .map(|(j, f)| {
                let u = Vector::from_fn(
                    self.size,
                    |i, _| if map[i] < n { sol[(map[i], j)] } else { 0. },
                );
                let mut check = Vector::zeros(self.size);
                self.product(w, u.as_slice(), springs, check.as_mut_slice());
                let residual = (check - f).norm() / f.norm();
                assert!(residual < 1e-6, "equilibrium {residual}");
                let mut energy = Vec::new();
                let mut stress = Vec::new();
                let mut strain = Vec::new();
                for (ids, &a) in self.cells.iter().zip(w) {
                    if a <= 0. {
                        energy.push(0.);
                        stress.push(Vector::zeros(0));
                        strain.push(Vector::zeros(0));
                        continue;
                    }
                    let v = Vector::from_iterator(ids.len(), ids.iter().map(|&i| u[i]));
                    energy.push(0.5 * a * v.dot(&(&self.k * &v)));
                    let eps = &self.b * &v;
                    stress.push(&self.c * &eps * a);
                    strain.push(eps);
                }
                ResultField {
                    compliance: f.dot(&u),
                    u,
                    residual,
                    energy,
                    stress,
                    strain,
                }
            })
            .collect()
    }
}
impl Grid {
    /// H8 matrix-free PCG. Invert each 3x3 nodal diagonal block once.
    pub fn block_pcg(
        &self,
        w: &[f64],
        spring: &[f64],
        f: &Vector,
        tol: f64,
        limit: usize,
    ) -> Result<(Vector, usize, f64), String> {
        use geometry_core::na::{Matrix3, Vector3};
        if self.d != 3
            || w.len() != self.cells.len()
            || spring.len() != self.size
            || f.len() != self.size
        {
            return Err("bad grid or vector size".into());
        }
        let mut blocks = vec![Matrix3::<f64>::zeros(); self.size / 3];
        for (i, &a) in spring.iter().enumerate() {
            blocks[i / 3][(i % 3, i % 3)] = a
        }
        for (dofs, &a) in self.cells.iter().zip(w) {
            if a < 0. {
                return Err("negative modulus".into());
            }
            for j in 0..8 {
                blocks[dofs[3 * j] / 3] += self.k.fixed_view::<3, 3>(3 * j, 3 * j) * a;
            }
        }
        for b in &mut blocks {
            if b.norm_squared() > 0. {
                *b = b.try_inverse().ok_or("singular nodal block")?;
            }
        }
        let pre = |r: &Vector, z: &mut Vector| {
            for (i, b) in blocks.iter().enumerate() {
                z.fixed_rows_mut::<3>(3 * i)
                    .copy_from(&(b * Vector3::from_column_slice(&r.as_slice()[3 * i..3 * i + 3])));
            }
        };
        let mut x = Vector::zeros(self.size);
        let mut r = f.clone();
        let mut z = x.clone();
        let mut ap = x.clone();
        let norm = f.norm().max(1e-30);
        pre(&r, &mut z);
        let mut p = z.clone();
        let mut rz = r.dot(&z);
        for j in 0..=limit {
            if r.norm() <= tol * norm {
                self.product(w, x.as_slice(), spring, ap.as_mut_slice());
                let err = (&ap - f).norm() / norm;
                if err <= 2. * tol {
                    return Ok((x, j, err));
                }
                return Err(format!("true residual {err}"));
            }
            if j == limit {
                break;
            }
            self.product(w, p.as_slice(), spring, ap.as_mut_slice());
            let den = p.dot(&ap);
            if den <= 0. {
                return Err("unrestrained system".into());
            }
            let alpha = rz / den;
            x.axpy(alpha, &p, 1.);
            r.axpy(-alpha, &ap, 1.);
            pre(&r, &mut z);
            let next = r.dot(&z);
            p.axpy(1., &z, next / rz);
            rz = next;
        }
        Err("iteration limit reached".into())
    }
}
#[test]
fn agreement() {
    let g = Grid::new([8, 4, 3], Mode::Space, [1., 1.4, 0.6], 1100., 0.32);
    let f = g.load(&[(g.dof(8, 2, 2) + 1, -2.)]);
    let mut springs = vec![0.; g.size];
    for k in 0..4 {
        for j in 0..5 {
            for a in 0..3 {
                springs[g.dof(0, j, k) + a] = 24.
            }
        }
    }
    let w: Vec<_> = (0..96).map(|i| 0.2 + (i % 8) as f64 * 0.1).collect();
    let (u, n, e) = g.block_pcg(&w, &springs, &f, 1e-9, 2000).unwrap();
    let q = g.supported(&w, &springs, &[f]);
    let error = (&q[0].u - u).norm() / q[0].u.norm();
    println!("PCG {n} iterations residual {e} displacement error {error}");
    assert!(error < 1e-7);
}
