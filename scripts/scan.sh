#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p build
cppcheck --version
targets=(lib/src bindings/typescript/bridge.c)
flags=(--std=c11 -Ilib/include --error-exitcode=1 --template='{file}:{line}:{id}')
# Without style diagnostics a missing or inactive MISRA add-on can look like a clean scan.
echo 'int probe(int x) { return x; }' >build/misra-probe.c
status=0
cppcheck "${flags[@]}" --enable=style --addon=misra build/misra-probe.c 2>build/probe.log || status=$?
if [[ $status != 1 ]] || ! grep -Fq 'misra-c2012-8.4' build/probe.log; then
  cat build/probe.log
  echo "Expected MISRA control finding was absent" >&2
  exit 1
fi
cppcheck "${flags[@]}" --enable=warning,style,performance,portability "${targets[@]}"
cppcheck "${flags[@]}" --enable=style --addon=misra "${targets[@]}" 2>build/misra.log || { cat build/misra.log; exit 1; }
if [[ -s build/misra.log ]]; then cat build/misra.log; exit 1; fi
clang-format-18 --dry-run --Werror lib/src/*.[ch] lib/include/cmi/simple/simple.h bindings/typescript/bridge.c lib/tests/*.c proofs/cbmc/*.c fuzz/*.c examples/*.c
