// SPDX-License-Identifier: MIT OR Apache-2.0
//! Linear 3D Euler–Bernoulli frame. Node DOFs are translation and rotation.
pub use geometry_core::{
    V,
    na::{self, DMatrix as Matrix, SMatrix, SVector},
};
type Local = SMatrix<f64, 12, 12>;
pub struct Beam {
    pub idx: [usize; 12],
    pub length: f64,
    pub axial: Local,
    pub flex: Local,
}
impl Beam {
    pub fn new(nodes: &[V], i: usize, j: usize, e: f64, nu: f64, r: f64) -> Self {
        let diff = nodes[j] - nodes[i];
        let l = diff.norm();
        assert!(l > 1e-6 && r > 0.);
        let x = diff / l;
        let y = x
            .cross(&if x.z.abs() < 0.9 { V::z() } else { V::y() })
            .normalize();
        let z = x.cross(&y);
        let rot = na::Matrix3::from_columns(&[x, y, z]).transpose();
        let mut t = Local::zeros();
        for a in [0, 3, 6, 9] {
            t.fixed_view_mut::<3, 3>(a, a).copy_from(&rot)
        }
        let mut k = Local::zeros();
        let mut h = Local::zeros();
        let a = std::f64::consts::PI * r * r;
        let ei = e * a * r * r / 4.;
        for i in [0, 6] {
            for j in [0, 6] {
                let sign = if i == j { 1. } else { -1. };
                k[(i, j)] = sign * e * a / l;
                h[(i + 3, j + 3)] = sign * ei / ((1. + nu) * l)
            }
        }
        for (u, b, s) in [(1, 5, 1.), (2, 4, -1.)] {
            for i in [0, 6] {
                for j in [0, 6] {
                    h[(u + i, u + j)] = if i == j { 12. } else { -12. } * ei / l.powi(3);
                    h[(u + i, b + j)] = if i == 0 { 6. } else { -6. } * s * ei / l.powi(2);
                    h[(b + j, u + i)] = h[(u + i, b + j)];
                    h[(b + i, b + j)] = if i == j { 4. } else { 2. } * ei / l;
                }
            }
        }
        Self {
            length: l,
            idx: std::array::from_fn(|a| if a < 6 { 6 * i + a } else { 6 * j + a - 6 }),
            axial: t.transpose() * k * t,
            flex: t.transpose() * h * t,
        }
    }
    pub fn local(&self, u: &Matrix<f64>, load: usize) -> SVector<f64, 12> {
        SVector::from_fn(|i, _| u[(self.idx[i], load)])
    }
    pub fn add(&self, global: &mut Matrix<f64>, x: f64) {
        let k = self.axial * x + self.flex * (x * x);
        for (i, &a) in self.idx.iter().enumerate() {
            for (j, &b) in self.idx.iter().enumerate() {
                global[(a, b)] += k[(i, j)]
            }
        }
    }
}
pub struct Response {
    pub u: Matrix<f64>,
    pub costs: Vec<f64>,
    pub grad: Vec<f64>,
    pub residual: f64,
}
/// Jacobian rows in obs measure relative pose, with rotation scaled by a lever arm.
pub fn solve(
    beams: &[Beam],
    x: &[f64],
    springs: &[f64],
    loads: &Matrix<f64>,
    obs: &Matrix<f64>,
    norm: &[f64],
    weight: f64,
) -> Response {
    let n = springs.len();
    let mut k = Matrix::zeros(n, n);
    for (i, &v) in springs.iter().enumerate() {
        k[(i, i)] = v
    }
    for (b, a) in beams.iter().zip(x) {
        b.add(&mut k, *a)
    }
    let chol = k.clone().cholesky().expect("unrestrained frame");
    let u = chol.solve(loads);
    let res = (&k * &u - loads).norm() / loads.norm();
    assert!(res < 1e-5, "residual {res}");
    let q = obs * &u;
    let mut adj = obs.transpose() * &q;
    let mut costs = vec![];
    for j in 0..loads.ncols() {
        let c = loads.column(j).dot(&u.column(j));
        let o = q.column(j).norm_squared();
        costs.extend([c, o]);
        let a = norm.get(2 * j).copied().unwrap_or(1.).max(1e-12);
        let d = norm.get(2 * j + 1).copied().unwrap_or(1.).max(1e-12);
        for i in 0..n {
            adj[(i, j)] = loads[(i, j)] / a + 2. * weight * adj[(i, j)] / d
        }
    }
    let v = chol.solve(&adj);
    let grad = beams
        .iter()
        .zip(x)
        .map(|(b, a)| {
            let dk = b.axial + b.flex * (2. * a);
            -(0..loads.ncols())
                .map(|j| b.local(&v, j).dot(&(dk * b.local(&u, j))))
                .sum::<f64>()
        })
        .collect();
    Response {
        u,
        costs,
        grad,
        residual: res,
    }
}
#[test]
fn tip_and_adjoint() {
    let pts = [V::zeros(), V::x() * 30.];
    let bs = [Beam::new(&pts, 0, 1, 2000., 0.3, 2.)];
    let mut f = Matrix::zeros(12, 1);
    f[(8, 0)] = 1.;
    let mut obs = Matrix::zeros(1, 12);
    obs[(0, 8)] = 1.;
    obs[(0, 2)] = -1.;
    let mut spr = [0.; 12];
    spr[..6].fill(1e12);
    let run = |x: f64| solve(&bs, &[x], &spr, &f, &obs, &[], 0.5);
    let a = run(1.);
    assert!((a.u[(8, 0)] - 27000. / (3. * 2000. * 4. * std::f64::consts::PI)).abs() < 1e-7);
    let fun = |x| {
        let b = run(x);
        b.costs[0] + 0.5 * b.costs[1]
    };
    let fd = (fun(1.00001) - fun(0.99999)) / 0.00002;
    assert!((fd - a.grad[0]).abs() < 1e-6);
}
