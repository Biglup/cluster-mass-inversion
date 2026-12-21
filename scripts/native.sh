#!/bin/sh
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -eu
cd "$(dirname "$0")/.."
cmake -S . -B build/native -DTESTING_ENABLED=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/native --parallel 2
ctest --test-dir build/native --output-on-failure
cmake --install build/native --prefix "$PWD/build/install"
cmp LICENSE build/install/share/licenses/cmi/LICENSE
cmp NOTICE build/install/share/licenses/cmi/NOTICE
cmake -S examples -B build/consumer -DCMAKE_PREFIX_PATH="$PWD/build/install"
cmake --build build/consumer --parallel 2
build/consumer/cmi_example
cmake -S . -B build/san -DTESTING_ENABLED=ON -DSANITIZERS_ENABLED=ON -DCMAKE_BUILD_TYPE=Debug
cmake --build build/san --parallel 2
ctest --test-dir build/san --output-on-failure
for test in test_profile test_boundaries test_cosmology test_scatter test_halo test_fit test_posterior; do
  valgrind --error-exitcode=1 --leak-check=full --errors-for-leak-kinds=all build/native/lib/tests/"$test"
done
