#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p build
(
  cd bindings/python
  python3 setup.py -q sdist
  python3 -m pip install --no-index --no-deps --no-build-isolation --target ../../build/installed dist/*.tar.gz
)
PYTHONPATH="$PWD/build/installed" python3 bindings/python/tests/conformance.py
(
  cd bindings/typescript
  sh build-wasm.sh
  tsc --version
  tsc
  node tests/conformance.mjs
)
