#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
bash scripts/scan.sh
sh scripts/native.sh
sh scripts/fuzz.sh
sh scripts/bindings.sh
bash scripts/run-cbmc.sh
