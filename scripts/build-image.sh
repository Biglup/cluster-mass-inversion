#!/bin/sh
set -eu
cd "$(dirname "$0")"
tar cf - install-cbmc.sh tools.Dockerfile | docker --context mac build -q -t agent-cmi-tools -f tools.Dockerfile -
