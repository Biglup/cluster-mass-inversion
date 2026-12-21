#!/bin/sh
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -eu
cd "$(dirname "$0")"
mkdir -p build
mkdir -p dist
cp ../../LICENSE ../../NOTICE dist/
clang --target=wasm32 -mbulk-memory -ffreestanding -nostdlib -std=c11 -O3 -ffp-contract=off \
  -Wl,-z,stack-size=262144 -Wl,--no-entry -Wl,--allow-undefined -Wl,--export=input_buffer -Wl,--export=draw_buffer \
  -Wl,--export=parameter_buffer -Wl,--export=projected -Wl,--export=prepare -Wl,--export=solve \
  -Wl,--export=scatter_buffer -Wl,--export=lss_covariance -Wl,--export=intrinsic_covariance ../../lib/src/scatter.c \
  -Wl,--export=radius_buffer -Wl,--export=evaluate_spherical \
  -Wl,--export=nfw_profile -Wl,--export=nfw_kappa -Wl,--export=compose_covariance -Wl,--export=fit_nfw \
  ../../lib/src/nfw.c ../../lib/src/covariance.c ../../lib/src/fit.c ../../lib/src/posterior.c -Wl,--export=nfw_posterior \
  -Wl,--export=distances -Wl,--export=calibrate ../../lib/src/cosmology.c \
  -I../../lib/include ../../lib/src/model.c ../../lib/src/sample.c ../../lib/src/prepare.c bridge.c -o build/solver.wasm
python3 -c "import base64,pathlib; b=pathlib.Path('build/solver.wasm').read_bytes(); pathlib.Path('src/wasm.ts').write_text('export const wasm: string = '+repr(base64.b64encode(b).decode())+';\\n')"
