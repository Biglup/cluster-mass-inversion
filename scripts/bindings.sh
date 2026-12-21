#!/bin/bash
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

# Build installable archives and run the examples outside the checkout package trees.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p build
base=$(mktemp -d "$PWD/build/packages.XXXXXXXX")
mkdir -p "$base"/{python,npm,consumer/bindings/typescript/tests}
(
  cd bindings/python
  python3 setup.py -q sdist --dist-dir "$base/python"
)
python3 -m pip wheel --no-index --no-deps --no-build-isolation --wheel-dir "$base/wheels" "$base"/python/*.tar.gz
python3 -m pip install --no-index --no-deps --target "$base/site" "$base"/wheels/*.whl
PYTHONPATH="$base/site" python3 bindings/python/tests/conformance.py
PYTHONPATH="$base/site" python3 bindings/python/tests/export_profile.py
PYTHONPATH="$base/site" python3 bindings/python/tests/annuli.py
PYTHONPATH="$base/site" python3 bindings/python/tests/cosmology.py
PYTHONPATH="$base/site" python3 bindings/python/tests/halo.py
PYTHONPATH="$base/site" python3 bindings/python/tests/reference_data.py
PYTHONPATH="$base/site" python3 bindings/python/examples/predict.py
PYTHONPATH="$base/site" python3 examples/check_validation.py
(
  cd bindings/typescript
  tsc --version
  npm pack --offline --pack-destination "$base/npm"
)
cp -r testdata "$base/consumer/"
cp bindings/typescript/tests/*.mjs "$base/consumer/bindings/typescript/tests/"
cp bindings/typescript/examples/{predict.mjs,compare.ts} "$base/consumer/"
(
  cd "$base/consumer"
  echo '{"private":true,"type":"module"}' >package.json
  npm install --offline --ignore-scripts --no-audit --no-fund "$base"/npm/*.tgz
  tsc --noEmit --strict --module es2020 --moduleResolution node --target es2020 compare.ts
  node predict.mjs
  node bindings/typescript/tests/conformance.mjs
)
PYTHONPATH="$base/site" python3 bindings/python/tests/scatter.py "$base/consumer/bindings/typescript/tests/scatter.mjs"
PYTHONPATH="$base/site" python3 bindings/python/tests/spherical_parity.py "$base/consumer/bindings/typescript/tests/spherical_parity.mjs"
PYTHONPATH="$base/site" python3 bindings/python/tests/halo_parity.py "$base/consumer/bindings/typescript/tests/halo_parity.mjs"
PYTHONPATH="$base/site" python3 bindings/python/tests/posterior.py "$base/consumer/bindings/typescript/tests/posterior.mjs"
PYTHONPATH="$base/site" python3 scripts/check-docs.py "$base/consumer"
python3 scripts/check-version.py "$base"
printf '%s\n' "$base" >build/checked-packages
