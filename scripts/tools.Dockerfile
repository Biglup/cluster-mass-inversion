# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends ca-certificates curl gcc libc6-dev cmake make python3 python3-pip python3-dev python3-wheel python3-setuptools python3-numpy python3-scipy python3-astropy python3-cffi nodejs node-typescript clang-18 lld-18 clang-format-18 cppcheck valgrind libclang-rt-18-dev
COPY install-cbmc.sh /tmp/install-cbmc.sh
RUN sh /tmp/install-cbmc.sh
ENV PATH=/usr/lib/llvm-18/bin:$PATH HOME=/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
RUN apt-get update && apt-get install -y --no-install-recommends npm doxygen
