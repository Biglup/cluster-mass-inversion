#!/bin/bash
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -euo pipefail
cd "$(dirname "$0")/../.."
out=scripts/misra/.results
mkdir -p "$out"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cppcheck --version
targets=(lib/src bindings/typescript/bridge.c)
opts=(--std=c11 --language=c -Ilib/include --enable=style --error-exitcode=1 --addon=misra
      --template='{file}:{line}:{column}: {severity}: Cppcheck diagnostic [{id}]')
# Require a real MISRA diagnosis, rather than just a nonzero exit code.
echo 'int probe(int x) { return x; }' >"$work/probe.c"
status=0
cppcheck "${opts[@]}" "$work/probe.c" 2>"$work/control" || status=$?
if [[ $status != 1 ]] || ! grep -Fq '[misra-c2012-8.4]' "$work/control"; then
  cat "$work/control" >&2
  echo 'MISRA control failed. Check the add-on installation.' >&2
  exit 1
fi
status=0
cppcheck "${opts[@]}" --cppcheck-build-dir="$work" "${targets[@]}" >"$out/log" 2>"$out/results" || status=$?
cat "$out/log" "$out/results"
if [[ ! -s "$work/files.txt" ]] || grep -Eiq 'internal error|internalError|failed to execute' "$out/log" "$out/results"; then
  echo 'Incomplete MISRA scan' >&2
  exit 1
fi
cp "$work/files.txt" "$out/files.txt"
for file in lib/src/*.c bindings/typescript/bridge.c; do
  grep -Fq "::$file" "$out/files.txt" || { echo "Missing translation unit $file"; exit 1; }
done
{
  echo '## MISRA C:2012'
  echo
  echo "Measured with $(cppcheck --version) and its open-source MISRA add-on."
  echo "Control finding 8.4 detected. No project suppressions."
  echo
  echo '### Translation units'
  cut -d: -f3- "$out/files.txt" | sort -u | sed 's/^/- /'
  echo
  if [[ -s "$out/results" || $status != 0 ]]; then
    echo 'Scan failed. See the diagnostic log.'
  else
    echo 'Zero findings in the implemented subset. Manual review remains open.'
  fi
} >"$out/summary.md"
cat "$out/summary.md"
if [[ -n ${GITHUB_STEP_SUMMARY:-} ]]; then cat "$out/summary.md" >>"$GITHUB_STEP_SUMMARY"; fi
[[ $status == 0 && ! -s "$out/results" ]]
