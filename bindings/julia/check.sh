#!/usr/bin/env bash
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -euo pipefail
cd "$(dirname "$0")"
export JULIA_PKG_OFFLINE=true
export JULIA_LOAD_PATH="@:@stdlib"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

root=$(cd ../.. && pwd)
package="$work/packages/ClusterMassInversion"
mkdir -p "$package/deps" "$work/consumer"
cp -R Project.toml README.md LICENSE NOTICE src test examples "$package"
cp deps/build.jl "$package/deps/"

julia --startup-file=no --project=. deps/build.jl
julia --startup-file=no --project=. test/runtests.jl

cd "$package"
CMI_SOURCE="$root" julia --startup-file=no --project=. deps/build.jl
julia --startup-file=no --project=. test/runtests.jl

cp examples/predict.jl "$work/consumer"
cd "$work/consumer"
JULIA_LOAD_PATH="$work/packages:@stdlib" julia --startup-file=no predict.jl
