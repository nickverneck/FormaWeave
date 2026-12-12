# Generative Engineering

A Rust toolkit for exploring how loads, geometry and manufacturing constraints shape a design. Start with a structured elastic model, optimize material distribution, and use the result to generate an implicit solid. The solver, command-line tools and FreeCAD workbench share one numerical core.

**0.1.0-alpha candidate.** Research software for comparative studies. Check convergence, mesh dependence and boundary conditions before drawing engineering conclusions.

| Cantilever | Half MBB beam |
|---|---|
| ![Cantilever density](docs/cantilever.svg) | ![Half beam density](docs/mbb.svg) |

The images are density fields from synthetic 30 × 10 plane-stress examples. Darker cells contain more material. The example budget of 14 iterations makes rapid comparisons possible and does not imply convergence.

## First run

Use a current stable Rust toolchain with Cargo, a native linker and a C toolchain. The core development build was tested on Linux x86-64 with Rust 1.95.0. macOS and Windows builds are configured in CI and await runner results.

```sh
cargo test --locked --release -p validation
cargo run --locked --release --bin ge-cli -- all
cargo doc --workspace --no-deps --open
```

Open build/demo/cantilever.svg or inspect the generated CSV history. Replace all with one name below. An optional second argument selects a directory. Existing files with generated names are replaced.

| Examples | Output and interpretation |
|---|---|
| cantilever, mbb | Two load and support configurations, density JSON and SVG |
| bracket | 3D masked design domain, full density and centre slice |
| ring | Annular design mask, preserved rims and optimized web |
| organic | Blended spline struts sampled to STL |
| block, curved | Graded gyroid block and diamond sleeve in arc coordinates |
| rays, corridor | Meridional refraction trace and a convex clearance loft |
| insertion | Contact interval for a translating box |
| pruning | Remove redundant terminal-free twigs |
| tradeoff | Nondominated elastic compliance and volume across beam heights |

The frame-sizing example reads a separate JSON format. Run it from the repository root.

```sh
cargo run --release --locked --features advanced --bin linkage > target/linkage.json
cargo run --release --locked --features advanced --bin frame -- target/linkage.json
```

## Rust API

Depend on the topology directory by local path or pin the repository with a full Git commit. This workspace does not publish to a package registry.

```rust
use topology::{Grid, Mode, Settings, beam, optimize};

let grid = Grid::new([16, 6, 1], Mode::Stress, [1.; 3], 1., 0.3);
let (fixed, load) = beam(&grid, false);
let mask = vec![0; grid.cells.len()];
let settings = Settings { iterations: 8, ..Default::default() };
let density = optimize(&grid, &fixed, &[load], &mask, &settings,
    |step, compliance, change, _, _| {
        println!("{step} {compliance} {change}");
        true
    });
assert_eq!(density.len(), mask.len());
```

## What works today

| Area | Status |
|---|---|
| Linear elasticity | CPU quad plane stress and strain, voxel hexahedra, prescribed displacements, multiple load cases, energy, stress and strain. Patch and beam tests included. |
| Optimization | CPU SIMP with volume control, optional projection, filtering, symmetry and preserved or excluded cells. Experimental adjoint frame sizing and two-cost Pareto selection. |
| Solvers | Sparse direct solve for active domains, matrix-free products, block Jacobi and a regular-grid multigrid prototype. |
| Geometry | Smooth booleans, rounded sections, spline sweeps, sparse segment bins, trilinear interpolation, lattice fields, surface nets, binary STL voxelization and volumetric thinning. |
| Optics and assembly | First-order rays, field estimates, convex ray bounds and translational axis-aligned collision intervals. |
| Integration | CLI, PyO3 and an installable FreeCAD alpha. Interactive jobs run on CPU. |
| Experimental | Batched GPU H8 and a fixed cantilever OC loop. Rotated orthotropic stiffness and a scalar dependency graph have limited tests. |

BESO, level-set evolution, adaptive finite elements, nonlinear contact and general multibody dynamics are outside this release. Linear static compliance cannot predict impact resistance.

## Features and validation

CPU and optics are the default CLI features. Select the ge-cli package with --no-default-features --features cpu to omit optics. Advanced examples require advanced. The bridge is a separate workspace member with its own freecad feature. GPU builds require vulkan or metal, which enable gpu. The resident and large binaries additionally require experimental. Backend selection alone does not demonstrate hardware execution.

```sh
cargo run --locked --release --features experimental,vulkan --bin resident
bash scripts/bench.sh
```

On a Linux Vulkan test system the small two-load benchmark agreed with double-precision displacement within 0.002% relative norm. The larger tests missed the independent residual gate. Read [benchmark definitions and failures](docs/BENCHMARKS.md) before relying on timings.

- [Install the FreeCAD workbench](docs/FREECAD.md)
- [Architecture](docs/ARCHITECTURE.md) and [API conventions](docs/API.md)
- [Contributions](CONTRIBUTING.md), [security](SECURITY.md), [roadmap](ROADMAP.md) and [changes](CHANGELOG.md)
- [Distribution scope](PUBLIC_FILES.txt) and [third-party notices](THIRD_PARTY.md)

Original contributions are offered under either [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE) at your option. Third-party materials retain their own terms. User-supplied projects and generated design files are outside this grant.
