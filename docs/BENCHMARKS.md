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

### Tiled reduction experiment

Run `cargo run --release --features vulkan,experimental --bin refine -- largest` with ample RAM and VRAM. One Linux RTX 3080 Vulkan run on 200 × 250 × 100 unit bricks took 37.20 s through the resident update and 74.87 s total including verification and correction, versus 247.10 s total with the previous single-workgroup reductions. Both used 560 solver slots per equilibrium, one OC update and 1100 correction slots. Timing begins with grid construction after adapter connection. This single comparison includes transfers. The tiled shader uses up to 4096 partial groups per RHS and compensated sequential sums before tree reductions.

The host f64 true residual was 1.91e-3 before correction and 5.76e-6 after (target below 1e-5, unit RHS). A normalized residual restarts the f32 device solver at fixed densities with host f64 displacement accumulation. Only the final equilibrium gets corrected. The 432-element relative displacement difference against CPU f64 was 9.06e-11. The 100000-element run took 0.966 s including correction. This measures one update, with no claim about design convergence, full-size sensitivity accuracy or Metal performance.

### Block stiffness traversal

The updated shader accesses a three-component block per neighboring node and omits diagonal evaluation in repeated products. Build with `cargo build --release --locked --features vulkan,experimental --bin refine`, then run `python scripts/profile.py` on Linux with an NVIDIA device at index zero. The profiler samples whole-device memory at roughly half-second intervals. Background allocations count and short peaks may be missed.

One RTX 3080 Vulkan run at the same five-million-cell settings took 27.076 s through the resident update, 28.697 s through the failing 1.879e-3 host check and 55.141 s through correction at 5.901e-6. Adapter memory rose from 1223 to a sampled 1688 MiB, child peak RSS was 4390984 KiB. The small reference relative displacement error was 1.42e-10. The 30 s end-to-end target remains open. Overlapping development runs took 87.69 s with the older shader and 66.56 s with the new shader. Do not infer a controlled speedup from these runs. The correction still crosses the host boundary.

### End-to-end fidelity comparison

Run `cargo run --release --locked --bin fidelity`. Five local runs on Linux Ryzen 7 2700X, stable Cargo 1.95, f64. Each workflow includes model construction, training if any, candidate scoring and verification. Minimize unit transverse load compliance by splitting a fixed modulus budget between two halves of a cantilever. The common fine model has 256 Hex8 cells. The reference enumerates 25 allocations. Screening workflows check three shortlisted designs, with training solves also eligible. The managed workflow evaluates a continuous trust region and retains its best verified candidate.

|Method|Median seconds|Fine solves|Allocation|Verified compliance|
|---|---:|---:|---:|---:|
|Fine enumeration|0.358155|25|0.70|0.430423654|
|Coarse to fine|0.062209|3|0.70|0.430423654|
|Frame and brick|0.038524|3|0.75|0.433506185|
|Managed levels|0.165723|11|0.70|0.430423654|
|Reduced basis|0.077853|6|0.70|0.430423654|
|Quadratic|0.090817|6|0.70|0.430423654|

The mixed result loses 0.716% and is excluded from equal-quality comparisons. Direct solve residuals below 1e-11. This small affine family does not establish generalization or convergence to continuum physics. No adaptive FEM timing.

### Compact GPU operator

Run `cargo run --release --locked --features vulkan,experimental --bin compact`. Occupied regular cells are ordered by two brick keys, with sparse coordinate lookup on the host and compact node and incidence tables on the GPU. Timed averages include one final copy and synchronization per 60 applications after warmup. RTX 3080 Vulkan f32 vs CPU f64. At 32 cubed, 6697 active cells, uniform 31.77 microseconds and compact 35.10. At 64 cubed, 27721 active cells, uniform 111.98 and compact 47.03. Relative errors below 7.1e-8. Compact connectivity used 530016 and 2173536 bytes. Compact setup plus batch took 25.5 and 26.8 ms. These are unconstrained stiffness applications with zero input on one boundary, including reactions. No sparse CG loop, coarse-fine interfaces or Metal execution. The reference harness allocates the dense model independently.

The unchanged dense profile.py repeat took 53.828 s through correction (5.901e-6), including 26.571 s through resident update. True residual before correction was 1.879e-3. Peak child RSS 4352300 KiB, device-wide sampled memory 1124 to 1590 MiB. The 30 s goal remains open.
