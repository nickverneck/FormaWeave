# Licensing and origin

Original Rust, WGSL, Python, scripts, tests and documentation are offered under MIT OR Apache-2.0. This applies only to the original contributions in this distribution. Third-party license texts, notices and dependencies keep their own terms. No rights to unrelated designs, external inputs, generated project documents, or other repositories are granted.

The implementation uses standard mathematical methods, including linear elasticity, density penalization, conjugate gradients and paraxial propagation. The two WGSL programs implement the numerical kernels in this tree. Illustrations are generated from the CLI examples using rectangles in SVG. Surface extraction calls fast-surface-nets. No external CAD files, software logos, fonts or renderer assets are required.

See [dependency inventory](docs/dependencies.csv) for the declared SPDX expressions and source links for the full lockfile including optional and target-specific dependencies. [Collected notices](docs/NOTICES.txt) include upstream license files and attribution. Alternative grants permit choosing a compatible option. For r-efi choose Apache-2.0. The LGPL alternative is unnecessary. Keep mandatory Unicode notices and applicable exception text. No third-party crate is relicensed.

The Python workbench imports FreeCAD, Part, Mesh and the host's PySide runtime. These programs are separately installed. Their code, artwork and runtime libraries are excluded from the archives. FreeCAD's [licensing FAQ](https://github.com/FreeCAD/FreeCAD-documentation/blob/main/wiki/Frequently_asked_questions.md) describes LGPL-2.1 licensing and independently licensed modules. Any redistribution of host components needs a separate compliance review. The native extension is built with PyO3. Packaging includes license texts and the inventory alongside binaries.

For a dependency change, regenerate the inventory with python scripts/inventory.py, examine changes to terms and upstream copyright files, update notices, and run cargo deny --all-features check advisories licenses sources. Review the actual selected target artifacts before distribution. Automated metadata checks cannot establish ownership or patent clearance.

### Additional upstream notices

faer 0.24.4 declares MIT. Its distribution also contains notices for Eigen (MPL-2.0), LAPACK and SuiteSparse AMD and COLAMD (BSD). Preserve the included texts. For any covered code in a binary, the exact unmodified crate source is available from [crates.io](https://crates.io/api/v1/crates/faer/0.24.4/download). Keep this source pointer with distributions. See the [Mozilla guidance](https://www.mozilla.org/en-US/MPL/2.0/FAQ/) on source availability and file-level obligations. Review any changes to covered files separately. Upstream terms are not overridden by the license of this project.

The inventory records declared metadata, including non-host targets. Some published crates omit standalone license files. The notice collection supplements registry text with upstream repository licenses and package README attribution where available. Confirm the selected target's complete notices before any public binary release.
