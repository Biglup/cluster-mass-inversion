#!/bin/bash
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

# Check both checkout builds and a separate consumer of the source archive.
set -euo pipefail
cd "$(dirname "$0")"
export CARGO_NET_OFFLINE=true
cargo fmt --check
cargo clippy --offline --all-targets -- -D warnings
cargo test --offline

consumer=$(mktemp -d)
trap 'rm -rf "$consumer"' EXIT
if [[ ! -e vendor ]]; then
    bash vendor.sh
    trap 'rm -rf "$consumer" vendor' EXIT
fi
cargo package --offline --allow-dirty

package="cluster-mass-inversion-$(cat ../../VERSION)"
tar -xzf "${CARGO_TARGET_DIR:-target}/package/$package.crate" -C "$consumer"
for name in LICENSE NOTICE VERSION; do
    cmp "../../$name" "$consumer/$package/vendor/$name"
done
mkdir "$consumer/src" "$consumer/tests"
cp "$consumer/$package/examples/predict.rs" "$consumer/src/main.rs"
python3 tests/forward.py > "$consumer/tests/forward.rs"
cat > "$consumer/Cargo.toml" <<EOF_MANIFEST
[package]
name = "consumer"
version = "0.1.0"
edition = "2024"

[dependencies]
cluster-mass-inversion = { path = "$package" }
EOF_MANIFEST

(
    cd "$consumer"
    export CARGO_TARGET_DIR="$consumer/target"
    cargo run --offline
    cargo test --offline
)
