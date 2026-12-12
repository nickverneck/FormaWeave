#!/usr/bin/env bash
# SPDX-License-Identifier: MIT OR Apache-2.0
set -eu
rustc -Vv
cargo test --release --locked -p validation
cargo build --locked --release -p ge-cli --features advanced
target/release/ge-cli all
target/release/mg
target/release/fields
if [ -n "${BACKEND:-}" ]; then
    cargo build --locked --release -p ge-cli --features "experimental,$BACKEND"
    target/release/resident
    if [ "${LARGE:-0}" = 1 ]; then
        target/release/scale
        target/release/large
    fi
fi
