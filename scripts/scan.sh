#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
cppcheck --enable=all --std=c11 --language=c --error-exitcode=1 -Ilib/include \
  --suppress=missingIncludeSystem --suppress=unusedFunction --suppress=checkersReport \
  lib/src bindings/typescript/bridge.c
clang-format-18 --dry-run --Werror lib/src/*.[ch] lib/include/cmi/*.h lib/include/cmi/simple/*.h \
  bindings/typescript/bridge.[ch] lib/tests/*.c proofs/cbmc/*.c fuzz/*.c examples/*.c
for header in lib/include/cmi/*.h lib/include/cmi/simple/*.h lib/src/*.h bindings/typescript/bridge.h; do
  cc -std=c11 -pedantic-errors -Wall -Wextra -Werror -fsyntax-only -Ilib/include -x c "$header"
done
mkdir -p build/api
doxygen Doxyfile
