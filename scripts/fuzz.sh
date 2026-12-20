#!/bin/sh
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -eu
cd "$(dirname "$0")/.."
mkdir -p build/corpus
python3 -c "import pathlib,struct; [pathlib.Path('build/corpus/seed%d'%i).write_bytes(bytes([i])+struct.pack('=d',float('nan'))) for i in range(31)]"
clang-18 -std=c11 -O1 -g -fno-omit-frame-pointer -ffp-contract=off \
  -fsanitize=fuzzer,address,undefined,float-cast-overflow -fno-sanitize-recover=all \
  -Ilib/include lib/src/model.c lib/src/sample.c lib/src/prepare.c fuzz/profile.c -lm -o build/profile-fuzz
build/profile-fuzz -runs=512 -max_len=9 -seed=19321 -timeout=10 build/corpus
