# Contributing

Start with a minimal synthetic problem and a numerical acceptance criterion. Keep the solver independent of GUI state. Document units, restraints, grid resolution, tolerances, accuracy and failure cases. Add a regression test and update the API notes when behavior changes.

Run bash scripts/check.sh with stable Rust, Python 3 and cargo-deny installed. For optional hardware work include the adapter, operating system, precision, a CPU reference, the final independently checked residual and wall-clock boundaries. A shader compiling is insufficient evidence of execution.

Only submit material you can distribute under MIT OR Apache-2.0. Preserve upstream attribution. Never include confidential projects, customer measurements, credentials or third-party artwork. Derive an independent example. Stage specific paths and review PUBLIC_FILES.txt for any additions or removals. Run python scripts/scope.py before requesting review. Updating the manifest does not replace human inspection.

Releases are manual. scripts/release.sh creates candidate archives locally from a clean reviewed commit. The Rust distribution is a locked source workspace. No crates are uploaded to a registry. Inspect the generated archive contents, notices, binary paths and hashes and obtain explicit release approval before tagging or publishing.
