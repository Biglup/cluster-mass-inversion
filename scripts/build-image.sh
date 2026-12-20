#!/bin/sh
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -eu
cd "$(dirname "$0")"
tar cf - install-cbmc.sh tools.Dockerfile | docker --context mac build -q -t agent-cmi-tools -f tools.Dockerfile -
