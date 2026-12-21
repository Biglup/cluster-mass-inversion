#!/bin/bash
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p build/proofs
cbmc --version
for name in entry prepare layout sampling scatter halo; do
  files=("proofs/cbmc/$name.c")
  unwind=6
  if [[ $name == entry ]]; then files+=(lib/src/model.c lib/src/sample.c lib/src/prepare.c); fi
  if [[ $name == prepare ]]; then files+=(lib/src/prepare.c); fi
  if [[ $name == scatter ]]; then
    files+=(lib/src/scatter.c)
    unwind=1
  fi
  if [[ $name == halo ]]; then
    files+=(lib/src/nfw.c lib/src/covariance.c lib/src/fit.c lib/src/posterior.c)
    unwind=1
  fi
  log="build/proofs/$name.log"
  timeout 270 cbmc "${files[@]}" -Ilib/include -Ilib/src --c11 --function main \
    --unwind "$unwind" --unwinding-assertions --bounds-check --pointer-check --pointer-overflow-check \
    --signed-overflow-check --unsigned-overflow-check --conversion-check --div-by-zero-check \
    --undefined-shift-check >"$log" 2>&1 || { tail -25 "$log"; exit 1; }
  grep -q 'VERIFICATION SUCCESSFUL' "$log" || { tail "$log"; exit 1; }
  echo "$name"
  tail -2 "$log"
done
