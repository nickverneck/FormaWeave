// SPDX-License-Identifier: MIT OR Apache-2.0
//! One-parameter trust region. Model levels are supplied by the caller.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Level {
    Graph,
    Mixed,
    Coarse,
    Adaptive,
    Final,
}
#[derive(Clone, Copy)]
pub struct Reading {
    pub cost: f64,
    /// Smallest normalized margin. Negative is infeasible.
    pub margin: f64,
    pub topology: u64,
    pub contact: u64,
}
pub struct Trust {
    pub radius: f64,
    pub maximum: f64,
    pub guard: f64,
    pub levels: Vec<Level>,
}
pub struct Decision {
    pub accepted: bool,
    pub ratio: f64,
    pub discrepancy: f64,
    pub level: Level,
    pub candidate: f64,
}
impl Trust {
    /// Verify either a left or a right proposal. Supply only available levels.
    /// The caller must check the returned final design independently.
    pub fn step(
        &mut self,
        x: f64,
        bounds: [f64; 2],
        mut solve: impl FnMut(Level, f64) -> Reading,
    ) -> Decision {
        assert!(self.radius > 0. && self.maximum >= self.radius && !self.levels.is_empty());
        assert!(bounds[0] <= x && x <= bounds[1]);
        let lo = self.levels[0];
        let a = solve(lo, x);
        let (y, b) = [
            (x - self.radius).max(bounds[0]),
            (x + self.radius).min(bounds[1]),
        ]
        .map(|z| (z, solve(lo, z)))
        .into_iter()
        .min_by(|a, b| a.1.cost.total_cmp(&b.1.cost))
        .unwrap();
        let predicted = a.cost - b.cost;
        let mut ratio = if predicted > 0. { 1. } else { 0. };
        let mut error = 0f64;
        let mut last = lo;
        let mut feasible = b.margin >= 0.;
        let critical = |a: Reading, b: Reading| {
            a.margin.min(b.margin) < self.guard
                || a.contact != b.contact
                || a.topology != b.topology
        };
        let mut verify = critical(a, b) || predicted <= 0.;
        for &l in self.levels.iter().skip(1) {
            let old = solve(l, x);
            let new = solve(l, y);
            let improvement = old.cost - new.cost;
            ratio = if predicted > 0. {
                improvement / predicted
            } else {
                0.
            };
            error = error.max((improvement - predicted).abs() / predicted.abs().max(1e-12));
            feasible = new.margin >= 0.;
            last = l;
            verify |= critical(old, new) || !(0.75..=1.25).contains(&ratio);
            if !verify {
                break;
            }
        }
        let accepted = feasible && ratio.is_finite() && ratio > 0.1 && y != x;
        if !accepted || ratio < 0.25 {
            self.radius *= 0.5
        } else if ratio > 0.75 && (x - y).abs() > 0.95 * self.radius {
            self.radius = (self.radius * 1.5).min(self.maximum)
        }
        Decision {
            accepted,
            ratio,
            discrepancy: error,
            level: last,
            candidate: y,
        }
    }
}
/// Quadratic response through three distinct training samples.
pub fn quadratic(samples: [(f64, f64); 3], x: f64) -> f64 {
    samples
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| {
            samples
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .fold(b, |v, (_, &(p, _))| {
                    assert_ne!(a, p);
                    v * (x - p) / (a - p)
                })
        })
        .sum()
}
#[test]
fn disagreement() {
    use Level::*;
    let mut t = Trust {
        radius: 0.25,
        maximum: 0.5,
        guard: 0.1,
        levels: vec![Graph, Mixed, Coarse, Adaptive, Final],
    };
    let d = t.step(0.5, [0., 1.], |l, x| Reading {
        cost: if l == Graph { -x } else { x },
        margin: 1.,
        topology: 0,
        contact: 0,
    });
    assert!(!d.accepted && d.level == Final && t.radius == 0.125);
    let d = t.step(0.5, [0., 1.], |_, x| Reading {
        cost: x,
        margin: 1.,
        topology: 0,
        contact: u64::from(x < 0.5),
    });
    assert!(d.accepted && d.level == Final);
    assert!((quadratic([(0., 0.), (1., 1.), (2., 4.)], 1.5) - 2.25).abs() < 1e-12);
}
/// Deterministic uniform marginals. Include corner trials separately.
pub fn sample<const N: usize>(bounds: [[f64; 2]; N], seed: &mut u64) -> [f64; N] {
    bounds.map(|[a, b]| {
        assert!(a <= b);
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        a + (b - a) * ((*seed >> 11) as f64 / (1u64 << 53) as f64)
    })
}
/// Minimax selection with common scenarios. Include deterministic corners
/// alongside sampled scenarios. Reject any infeasible proposal.
pub fn robust<const N: usize>(
    options: &[f64],
    cases: &[[f64; N]],
    evaluate: impl Fn(f64, [f64; N]) -> Reading,
) -> Option<(f64, f64)> {
    assert!(!cases.is_empty());
    options
        .iter()
        .filter_map(|&x| {
            let mut worst = f64::NEG_INFINITY;
            for &s in cases {
                let a = evaluate(x, s);
                if !a.cost.is_finite() || !a.margin.is_finite() || a.margin < 0. {
                    return None;
                }
                worst = worst.max(a.cost);
            }
            Some((x, worst))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
}
#[test]
fn robust_selection() {
    let mut seed = 13;
    let cases = [[1.], [2.], sample([[1., 2.]], &mut seed)];
    let ans = robust(&[1., 2., 3.], &cases, |x, [load]| Reading {
        cost: x,
        margin: x - load,
        topology: 0,
        contact: 0,
    });
    assert_eq!(ans, Some((2., 2.)));
}
