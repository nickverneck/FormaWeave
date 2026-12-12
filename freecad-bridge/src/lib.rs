// SPDX-License-Identifier: MIT OR Apache-2.0
#![cfg(feature = "freecad")]
use pyo3::prelude::*;
use serde_json::{Value, json};
use topology::*;
fn invalid(msg: &str) -> PyErr {
    pyo3::exceptions::PyValueError::new_err(msg.to_owned())
}
#[pyfunction]
fn run(config: &str, callback: Py<PyAny>, py: Python<'_>) -> PyResult<Vec<f64>> {
    let v: Value = serde_json::from_str(config)
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
    let num = |k: &str, d: f64| v[k].as_f64().unwrap_or(d);
    let n: [usize; 3] = serde_json::from_value(v["grid"].clone())
        .map_err(|_| invalid("Expected grid [nx, ny, nz]"))?;
    let count = n
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .ok_or_else(|| invalid("Grid overflow"))?;
    if n.contains(&0)
        || count > 500000
        || (n[2] > 1 && v["mode"] != "solid")
        || num("radius", 1.6) <= 0.
        || num("radius", 1.6) > 64.
        || num("iterations", 80.) < 1.
        || num("penalty", 3.) < 1.
        || !(0.0..=1.0).contains(&num("volume", 0.45))
        || num("E", 1.) <= 0.
        || !(-0.999..0.5).contains(&num("nu", 0.3))
    {
        return Err(invalid("Invalid grid, material or solver options"));
    }
    let spacing: [f64; 3] = if v["spacing"].is_null() {
        [1.; 3]
    } else {
        serde_json::from_value(v["spacing"].clone())
            .map_err(|_| invalid("Expected spacing [dx,dy,dz]"))?
    };
    if spacing.iter().any(|&a| a <= 0.) {
        return Err(invalid("Spacing must be positive"));
    }
    let g = Grid::new(
        n,
        match v["mode"].as_str() {
            Some("solid") => Mode::Space,
            Some("strain") => Mode::Strain,
            _ => Mode::Stress,
        },
        spacing,
        num("E", 1.),
        num("nu", 0.3),
    );
    let (mut bc, f) = beam(&g, v["mbb"] == true);
    let mut cases = vec![f];
    if !v["fixed"].is_null() {
        bc = serde_json::from_value(v["fixed"].clone())
            .map_err(|_| invalid("Invalid support list"))?;
        if bc.is_empty() || bc.iter().any(|&(i, u)| i >= g.size || u != 0.) {
            return Err(invalid(
                "Optimization requires homogeneous supports on valid DOFs",
            ));
        }
    }
    if !v["loads"].is_null() {
        let l: Vec<Vec<(usize, f64)>> = serde_json::from_value(v["loads"].clone())
            .map_err(|_| invalid("Invalid load cases"))?;
        if l.is_empty() || l.iter().flatten().any(|&(i, _)| i >= g.size) {
            return Err(invalid("Missing load cases or invalid DOF"));
        }
        cases = l.iter().map(|a| g.load(a)).collect()
    }
    let mask: Vec<i8> = if v["mask"].is_null() {
        vec![0; count]
    } else {
        serde_json::from_value(v["mask"].clone()).map_err(|_| invalid("Invalid mask"))?
    };
    if mask.len() != count || mask.iter().any(|a| !(-1..=1).contains(a)) {
        return Err(invalid("Use -1, 0 or 1 per cell"));
    }
    let s = Settings {
        volume: num("volume", 0.45),
        iterations: num("iterations", 80.) as usize,
        radius: num("radius", 1.6),
        penalty: num("penalty", 3.),
        beta: num("beta", 0.),
        mirror_y: v["mirror"] == true,
        sensitivity: v["sensitivity"] == true,
        continuation: num("continuation", 0.),
        tolerance: num("tolerance", 0.005),
    };
    let mut error = None;
    let out=py.detach(||optimize(&g,&bc,&cases,&mask,&s,|i,c,d,r,fields|{
 let t=&fields[0];
 let j=json!({"iteration":i,"compliance":c,"change":d,"density":r,"stress":t.stress.iter().map(|a|a.norm()).collect::<Vec<_>>(),"displacement":t.u.as_slice().chunks(g.d).map(|a|a.iter().map(|x|x*x).sum::<f64>().sqrt()).collect::<Vec<_>>()});
 Python::attach(|py|match callback.call1(py,(j.to_string(),)).and_then(|o|o.extract::<bool>(py)){Ok(v)=>v,Err(e)=>{error=Some(e);false}})
 }));
    if let Some(e) = error {
        return Err(e);
    }
    Ok(out)
}
#[pymodule]
fn freecad_bridge(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(surface, m)?)?;
    m.add_function(wrap_pyfunction!(run, m)?)
}

/// Trilinear cell-centered reconstruction with optional lattice in a volume of interest.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn surface(
    py: Python<'_>,
    file: String,
    grid: [usize; 3],
    spacing: [f64; 3],
    origin: [f64; 3],
    rho: Vec<f64>,
    pitch: f64,
    radius: f64,
    step: f64,
    region: [f64; 6],
    kind: &str,
) -> PyResult<()> {
    use lattice::*;
    if grid.contains(&0)
        || grid.iter().try_fold(1usize, |x, y| x.checked_mul(*y)) != Some(rho.len())
        || step <= 0.
        || pitch <= 0.
        || spacing.iter().any(|v| *v <= 0.)
    {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "Invalid field or sampling interval",
        ));
    }
    let size: [f64; 3] = std::array::from_fn(|k| grid[k] as f64 * spacing[k]);
    let n = size.map(|a| (a / step).ceil() as u32);
    if n.iter().fold(1u64, |a, b| a.saturating_mul(*b as u64 + 5)) > 40000000 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "Increase Step to keep below 40 million samples",
        ));
    }
    let cell = match kind {
        "Gyroid" => Some(Cell::Gyroid),
        "Schwarz" => Some(Cell::Schwarz),
        "Octet" => Some(Cell::Octet),
        "Honeycomb" => Some(Cell::Honeycomb),
        "Diamond" => Some(Cell::Diamond),
        _ => None,
    };
    py.detach(|| {
        let m = meshing::mesh(
            n.map(|i| i + 5),
            origin.map(|a| a - 2.03 * step),
            step,
            |_, p| {
                let mut q = [0.; 3];
                let mut edge = f64::NEG_INFINITY;
                let mut roi = edge;
                for k in 0..3 {
                    let x = p[k] - origin[k];
                    edge = edge.max((-x).max(x - size[k]));
                    roi = roi.max((region[k] - p[k]).max(p[k] - region[k + 3]));
                    q[k] = (x / spacing[k] - 0.5).clamp(0., grid[k] as f64 - 1.);
                }
                if edge > step {
                    return edge;
                }
                let mut value = 0.;
                for i in 0..8 {
                    let mut weight = 1.;
                    let mut index = 0;
                    for k in (0..3).rev() {
                        let side = (i >> k) & 1;
                        weight *= if side == 1 {
                            q[k].fract()
                        } else {
                            1. - q[k].fract()
                        };
                        index = index * grid[k] + (q[k] as usize + side).min(grid[k] - 1)
                    }
                    value += weight * rho[index]
                }
                let solid = ((0.45 - value) * spacing[0]).max(edge);
                if let Some(c) = &cell {
                    solid.max(c.field(V::from(p), pitch, radius).min(-roi))
                } else {
                    solid
                }
            },
        );
        meshing::stl(&m, &file)
    })?;
    Ok(())
}
