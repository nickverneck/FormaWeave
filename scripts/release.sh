#!/usr/bin/env bash
# SPDX-License-Identifier: MIT OR Apache-2.0
# Local packaging only. Requires a reviewed, committed source tree.
set -euo pipefail
test -z "$(git status --porcelain)" || { echo 'Review all source changes first'; exit 1; }
python3 scripts/scope.py
cargo fmt --all --check
cargo clippy --locked --workspace --all-targets --all-features -- -D warnings
cargo test --release --locked --workspace --all-features
cargo deny --all-features check advisories licenses sources
python3 scripts/inventory.py --check
bash scripts/build-local.sh
python3 scripts/package.py
python3 scripts/binding_test.py
git archive --format=zip --prefix=generative-engineering/ -o dist/rust-workspace.zip HEAD
