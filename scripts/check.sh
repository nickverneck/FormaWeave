#!/usr/bin/env bash
# SPDX-License-Identifier: MIT OR Apache-2.0
set -euo pipefail
cargo fmt --all --check
cargo clippy --release --all-features --workspace --all-targets --locked -- -D warnings
cargo test --release --all-features --workspace --locked
cargo build --release --all-features --workspace --locked
cargo check --locked -p ge-cli --no-default-features --features cpu
RUSTDOCFLAGS='-D warnings' cargo doc --release --workspace --all-features --no-deps --locked
cargo deny --all-features check advisories licenses sources
python3 scripts/inventory.py --check
target/release/linkage >target/linkage.json
target/release/frame target/linkage.json >target/sized.json
target/release/ge-cli all
