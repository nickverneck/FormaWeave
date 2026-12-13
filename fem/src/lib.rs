// SPDX-License-Identifier: MIT OR Apache-2.0
use geometry_core::na::{DMatrix as M, DVector as V};
pub type Vector = V<f64>;
#[derive(Clone, Copy)]
pub enum Mode {
    Stress,
    Strain,
    Space,
}
pub struct Grid {
    pub n: [usize; 3],
    pub d: usize,
    pub cells: Vec<Vec<usize>>,
    pub size: usize,
    k: M<f64>,
    b: M<f64>,
    c: M<f64>,
}
pub struct ResultField {
    pub u: Vector,
    pub compliance: f64,
    pub residual: f64,
    pub energy: Vec<f64>,
    pub stress: Vec<Vector>,
    pub strain: Vec<Vector>,
}
impl Grid {
    pub fn dof(&self, x: usize, y: usize, z: usize) -> usize {
        self.d * (x + (self.n[0] + 1) * (y + (self.n[1] + 1) * z))
    }
    pub fn new(n: [usize; 3], mode: Mode, h: [f64; 3], e: f64, nu: f64) -> Self {
        let d = if matches!(mode, Mode::Space) { 3 } else { 2 };
        assert!(
            n.iter().all(|&i| i > 0)
                && h.iter().all(|&x| x > 0.)
                && e > 0.
                && nu > -1.
                && nu < 0.5
                && (d == 3 || n[2] == 1)
        );

        let rows = d * (d + 1) / 2;
        let mu = e / (2. * (1. + nu));
        let lambda = if matches!(mode, Mode::Stress) {
            e * nu / (1. - nu * nu)
        } else {
            2. * mu * nu / (1. - 2. * nu)
        };
        let mut c = M::zeros(rows, rows);
        for i in 0..rows {
            for j in 0..rows {
                c[(i, j)] = if i < d && j < d {
                    lambda + if i == j { 2. * mu } else { 0. }
                } else if i == j {
                    mu
                } else {
                    0.
                }
            }
        }
        Self::integrate(n, h, d, c)
    }
    fn integrate(n: [usize; 3], h: [f64; 3], d: usize, c: M<f64>) -> Self {
        let nodes = 1 << d;
        let m = nodes * d;
        let rows = c.nrows();
        let sign = |i: usize, a: usize| if i & (1 << a) == 0 { -1. } else { 1. };
        let gradient = |g: usize, r: f64| {
            let mut b = M::zeros(rows, m);
            for i in 0..nodes {
                for a in 0..d {
                    let mut t = sign(i, a) / h[a];
                    for j in 0..d {
                        if j != a {
                            t *= (1. + sign(i, j) * sign(g, j) * r) / 2.
                        }
                    }
                    b[(a, i * d + a)] = t;
                    let mut row = d;
                    for j in 0..d {
                        for l in j + 1..d {
                            if j == a {
                                b[(row, i * d + l)] = t
                            }
                            if l == a {
                                b[(row, i * d + j)] = t
                            }
                            row += 1;
                        }
                    }
                }
            }
            b
        };
        let mut k = M::zeros(m, m);
        for g in 0..nodes {
            let b = gradient(g, 1. / 3f64.sqrt());
            k += b.transpose() * &c * b * (h.iter().product::<f64>() / nodes as f64)
        }
        let mut grid = Self {
            n,
            d,
            k,
            b: gradient(0, 0.),
            c,
            cells: vec![],
            size: d * n[..d].iter().map(|x| x + 1).product::<usize>(),
        };
        for z in 0..n[2] {
            for y in 0..n[1] {
                for x in 0..n[0] {
                    let mut ids = vec![];
                    for i in 0..nodes {
                        let a = grid.dof(x + (i & 1), y + ((i >> 1) & 1), z + (i >> 2));
                        ids.extend(a..a + d)
                    }
                    grid.cells.push(ids)
                }
            }
        }
        grid
    }
    pub fn load(&self, loads: &[(usize, f64)]) -> Vector {
        let mut f = V::zeros(self.size);
        for &(i, x) in loads {
            f[i] += x
        }
        f
    }
    pub fn solve(&self, w: &[f64], bc: &[(usize, f64)], forces: &[Vector]) -> Vec<ResultField> {
        assert_eq!(w.len(), self.cells.len());
        let mut fixed = vec![false; self.size];
        let mut base = V::zeros(self.size);
        for &(i, v) in bc {
            fixed[i] = true;
            base[i] = v
        }
        let mut rows = vec![std::collections::BTreeMap::new(); self.size];
        for (ids, &scale) in self.cells.iter().zip(w) {
            for (a, &i) in ids.iter().enumerate() {
                if !fixed[i] {
                    for (b, &j) in ids.iter().enumerate() {
                        *rows[i].entry(j).or_insert(0.) += scale * self.k[(a, b)]
                    }
                }
            }
        }
        let diag = V::from_fn(
            self.size,
            |i, _| if fixed[i] { 1. } else { 1. / rows[i][&i] },
        );
        let sparse: Vec<Vec<_>> = rows
            .into_iter()
            .map(|row| row.into_iter().collect())
            .collect();
        let apply = |v: &Vector| {
            V::from_fn(self.size, |i, _| {
                sparse[i].iter().map(|&(j, a)| a * v[j]).sum::<f64>()
            })
        };
        forces
            .iter()
            .map(|f| {
                let mut u = base.clone();
                let mut r = f - apply(&u);
                for &(i, _) in bc {
                    r[i] = 0.
                }
                let norm = r.norm().max(1e-25);
                let mut p = diag.component_mul(&r);
                let mut rz = p.dot(&r);
                for _ in 0..self.size * 3 {
                    if r.norm() < norm * 1e-9 {
                        break;
                    }
                    let q = apply(&p);
                    let alpha = rz / p.dot(&q);
                    u.axpy(alpha, &p, 1.);
                    r.axpy(-alpha, &q, 1.);
                    let z = diag.component_mul(&r);
                    let next = z.dot(&r);
                    p.axpy(1., &z, next / rz);
                    rz = next;
                }
                let mut check = f - apply(&u);
                for &(i, _) in bc {
                    check[i] = 0.
                }
                let residual = check.norm() / norm;
                assert!(residual < 1e-6, "PCG residual {residual}");
                let (mut energy, mut strain, mut stress) = (vec![], vec![], vec![]);
                for (ids, &scale) in self.cells.iter().zip(w) {
                    let v = V::from_iterator(ids.len(), ids.iter().map(|&i| u[i]));
                    energy.push(0.5 * scale * v.dot(&(&self.k * &v)));
                    let eps = &self.b * v;
                    stress.push(&self.c * &eps * scale);
                    strain.push(eps)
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
pub mod active;
pub mod frame;
pub mod multilevel;

pub mod hierarchy;
pub mod material;
pub mod mixed;
