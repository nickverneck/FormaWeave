# Architecture

The core takes arrays and scalar fields in consistent user units. No CAD application, display server or external model is needed for numerical examples.

| Module | Responsibility |
|---|---|
| geometry-core | nalgebra types, segment queries, translating boxes and a scalar expression graph |
| fem | Element integration, sparse active solves, matrix-free products, multilevel preconditioning, beam frames and material tensors |
| topology | SIMP settings, design masks, optimizer callbacks, graph pruning and Pareto selection |
| implicit | Smooth signed fields, variable-radius sweeps, contact envelopes and sparse local branch bins |
| lattice | Periodic and seed-based fields, custom beams and conformal struts |
| meshing | Regular sampling, surface nets, STL export, fractional voxelization and thinning |
| optics | Paraxial propagation, refracting surfaces and convex bounds between stations |
| compute | Rayon execution and optional wgpu kernels |
| ge-cli | Synthetic examples, sizing, visualization and benchmarks |
| freecad-bridge | JSON adapter and mesh export through the Python stable ABI |
| validation | Cross-crate analytical and regression tests |

A regular-grid problem has explicit spacing, global degrees of freedom, prescribed values, load vectors and material masks. The SIMP loop computes physical densities, stiffness weights, response fields and sensitivities before its constrained update. The callback sees the evaluated state. Recompute on the returned geometry before comparing performance.

Reconstruction is optional. A volumetric graph can be extracted from a thresholded field. Each vertex stores a linear index, approximate radius and neighbours. Thin structures can disconnect under threshold changes. Sparse branch bins bound local segment queries while surface extraction still allocates a dense grid.

Beam optimization accepts a user-supplied ground structure. It uses a dense Cholesky factor and an adjoint to measure compliance and relative-frame errors. The user defines frame observables, springs and loads. Solver and geometry code never import the FreeCAD workbench.

The scalar graph caches input, sum, product and maximum nodes. It rejects forward references. Invalidating a node clears dependent values. CAD graph serialization and persistent field caches are future work.
