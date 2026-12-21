#!/bin/sh
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

# Stage the native source and notices for standalone source distribution.
set -eu
cd "$(dirname "$0")"
mkdir vendor
mkdir -p vendor/lib/src
cp ../../LICENSE ../../NOTICE vendor/
cp -R ../../lib/include vendor/lib/
cp ../../lib/src/*.h ../../lib/src/prepare.c ../../lib/src/model.c ../../lib/src/cosmology.c vendor/lib/src/
cp ../../VERSION vendor/
