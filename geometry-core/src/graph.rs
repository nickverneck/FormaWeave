// SPDX-License-Identifier: MIT OR Apache-2.0
//! Typed, deterministic scalar design DAG. Inputs must precede their users.
//! Evaluation caches are per graph. Use invalidate() when external data changes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Op {
    Input(f64),
    Add(usize, usize),
    Multiply(usize, usize),
    Max(usize, usize),
}
impl Op {
    fn parents(self) -> Vec<usize> {
        match self {
            Self::Input(_) => vec![],
            Self::Add(a, b) | Self::Multiply(a, b) | Self::Max(a, b) => vec![a, b],
        }
    }
}
#[derive(Default)]
pub struct Graph {
    ops: Vec<Op>,
    cache: Vec<Option<f64>>,
}
impl Graph {
    pub fn push(&mut self, op: Op) -> Result<usize, &'static str> {
        let id = self.ops.len();
        if op.parents().iter().any(|&p| p >= id) {
            return Err("forward reference");
        }
        self.ops.push(op);
        self.cache.push(None);
        Ok(id)
    }
    pub fn invalidate(&mut self, id: usize) {
        let mut dirty = vec![false; self.ops.len()];
        dirty[id] = true;
        for i in id..self.ops.len() {
            if dirty[i] || self.ops[i].parents().iter().any(|&p| dirty[p]) {
                dirty[i] = true;
                self.cache[i] = None;
            }
        }
    }
    pub fn change(&mut self, id: usize, value: f64) -> Result<(), &'static str> {
        if !matches!(self.ops.get(id), Some(Op::Input(_))) {
            return Err("expected an input");
        }
        self.ops[id] = Op::Input(value);
        self.invalidate(id);
        Ok(())
    }
    pub fn value(&mut self, id: usize) -> f64 {
        if let Some(v) = self.cache[id] {
            return v;
        }
        let v = match self.ops[id] {
            Op::Input(v) => v,
            Op::Add(a, b) => self.value(a) + self.value(b),
            Op::Multiply(a, b) => self.value(a) * self.value(b),
            Op::Max(a, b) => self.value(a).max(self.value(b)),
        };
        self.cache[id] = Some(v);
        v
    }
}
#[test]
fn local_change() {
    let mut g = Graph::default();
    assert!(g.push(Op::Add(0, 0)).is_err());
    g.push(Op::Input(2.)).unwrap();
    g.push(Op::Input(3.)).unwrap();
    g.push(Op::Multiply(0, 1)).unwrap();
    assert_eq!(g.value(2), 6.);
    g.change(0, 4.).unwrap();
    assert_eq!(g.cache, [None, Some(3.), None]);
    assert_eq!(g.value(2), 12.);
}

impl Graph {
    /// Topological order makes this resumable after cancellation. Only dirty
    /// nodes consume work. Progress callbacks receive the completed node index.
    pub fn resume(
        &mut self,
        cancel: &std::sync::atomic::AtomicBool,
        mut completed: impl FnMut(usize),
    ) -> bool {
        for i in 0..self.ops.len() {
            if cancel.load(std::sync::atomic::Ordering::Relaxed) {
                return false;
            }
            if self.cache[i].is_none() {
                self.value(i);
                completed(i);
            }
        }
        true
    }
}
#[test]
fn resume_after_pause() {
    use std::sync::atomic::{AtomicBool, Ordering};
    let mut g = Graph::default();
    g.push(Op::Input(2.)).unwrap();
    g.push(Op::Multiply(0, 0)).unwrap();
    let stop = AtomicBool::new(false);
    assert!(!g.resume(&stop, |_| stop.store(true, Ordering::Relaxed)));
    stop.store(false, Ordering::Relaxed);
    assert!(g.resume(&stop, |i| assert_eq!(i, 1)));
    assert_eq!(g.value(1), 4.);
}
