#!/bin/sh
# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

set -eu
case "$(dpkg --print-architecture)" in
  arm64) arch=arm64-; digest=9eb8f41a7dcda8eac6338b8367d77831431f767691e4535209925bd85e315ae7 ;;
  amd64) arch=; digest=b3721aa541038384d7801ea3aeabbcddc3e8845ac8f1cbff637cf8dec7481ac8 ;;
  *) echo 'CBMC installer requires Ubuntu 24.04 arm64 or amd64' >&2; exit 1 ;;
esac
tmp=$(mktemp -d)
trap 'rm -f "$tmp/cbmc.deb"; rmdir "$tmp"' EXIT
curl -fsSL --retry 3 "https://github.com/diffblue/cbmc/releases/download/cbmc-6.11.0/ubuntu-24.04-${arch}cbmc-6.11.0-Linux.deb" -o "$tmp/cbmc.deb"
printf '%s  %s\n' "$digest" "$tmp/cbmc.deb" | sha256sum -c -
apt-get install -y --no-install-recommends "$tmp/cbmc.deb"
cbmc --version
