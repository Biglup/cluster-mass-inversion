#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
bash scripts/scan.sh
bash scripts/misra/check_misra.sh
sh scripts/native.sh
sh scripts/fuzz.sh
bash scripts/bindings.sh
bash scripts/run-cbmc.sh
