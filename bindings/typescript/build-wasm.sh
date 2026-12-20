#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
mkdir -p dist
cp ../../LICENSE ../../NOTICE dist/
clang --target=wasm32 -mbulk-memory -ffreestanding -nostdlib -std=c11 -O3 -ffp-contract=off \
  -Wl,--no-entry -Wl,--allow-undefined -Wl,--export=input_buffer -Wl,--export=draw_buffer \
  -Wl,--export=parameter_buffer -Wl,--export=projected -Wl,--export=prepare -Wl,--export=solve \
  -Wl,--export=distances -Wl,--export=calibrate ../../lib/src/cosmology.c \
  -I../../lib/include ../../lib/src/model.c ../../lib/src/sample.c ../../lib/src/prepare.c bridge.c -o build/solver.wasm
python3 -c "import base64,pathlib; b=pathlib.Path('build/solver.wasm').read_bytes(); pathlib.Path('src/wasm.ts').write_text('export const wasm: string = '+repr(base64.b64encode(b).decode())+';\\n')"
