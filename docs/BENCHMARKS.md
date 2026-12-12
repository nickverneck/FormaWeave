# Benchmark record

Single development-machine runs on Linux x86-64, AMD Ryzen 7 2700X (16 logical CPUs), NVIDIA GeForce RTX 3080 with Vulkan, Rust 1.95.0 stable, wgpu 26 and the committed lockfile. Timings are illustrative, subject to concurrent load and shader cache effects. They are not a speedup claim.

Run bash scripts/bench.sh for the CPU cases. BACKEND=vulkan adds hardware tests. BACKEND=metal is an unverified option on compatible systems. Set LARGE=1 only after reviewing the allocations in the large and scale binaries. The GPU backend rejects CPU adapters. Hosted CI compiles the optional paths without executing GPU tests.

### CPU

- The validation suite checks prescribed displacement, constant-strain patches, beam optimization, material constraints and sphere extraction. The frame test compares a cantilever against the analytic response and its adjoint against finite differences.
- [Multigrid](data/mg.txt) uses a 16 × 8 × 8 clamp with positive nonuniform stiffness and a 1e−8 relative PCG stopping rule. Scalar Jacobi took 210 iterations and 58.0 ms, nodal block Jacobi 204 and 56.4 ms. One and two coarsenings took 27 and 19 iterations, 51.2 and 30.5 ms. The comparison includes setup of each preconditioner.
- [Field processing](data/fields.txt) times gyroid and signed-distance sampling, subsequent extraction from the field and independent thinning. At 96³ these took 58.4, 34.8 and 29.7 ms. The grid is dense.
- [Synthetic examples](data/examples.txt) give problem sizes, last evaluated compliance, density change and residual. The small iteration budgets do not establish convergence.

### GPU

[Stiffness products](data/products.txt) compare f64 CPU and f32 device calculations. CPU time averages five matrix-free products. GPU batch time includes a dispatch batch of 30 and a copy and wait, divided by 30. Whole-call time also covers allocation, conversion, a warm-up product and final mapping. These are wall measurements. Separate kernel timestamps, isolated dispatch and PCIe transfer costs, and measured peak VRAM are unavailable. VmHWM is process high-water RSS in KiB on Linux, cumulative within a run.

[Resident checks](data/resident.txt) compare the 6 × 4 × 4 and 12 × 6 × 6 cantilevers with two loads at zero and four OC updates. Reference displacements and raw sensitivities come from CPU solves using the returned material weights. Both relative errors are under 4e−5. This checks the final operator, not an independent CPU optimization trajectory. GPU resources persist within a call. Reductions still use one workgroup per load. The resident solver has hardwired homogeneous end restraint and a projected 50% volume target.

[Large tests](data/large.txt) include one OC update and two solves in f32. Each solve has 560 CG dispatch slots. Stopping the recurrence does not cancel later dispatches. Times include setup and readback, excluding construction of the host grid and the f64 recomputation of the final residual.

| Elements | Wall seconds | Recomputed relative residual |
|---:|---:|---:|
| 100,000 | 2.22 | 2.68e−5 |
| 250,000 | 5.64 | 1.74e−4 |
| 500,000 | 11.28 | 5.63e−5 |
| 1,000,000 | 22.56 | 4.81e−5 |
| 2,000,000 | 45.75 | 1.46e−4 |
| 5,000,000 | 121.26 | 1.70e−3 |

**All six failed the independent 1e−5 residual criterion.** Recursive f32 residuals can drift, and some solves hit the iteration limit. Use a verified CPU solution for final assessment. Reliable residual replacement, higher precision reductions and stronger preconditioning need testing before any production claim.
