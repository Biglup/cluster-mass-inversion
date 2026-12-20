# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

cmake_minimum_required(VERSION 3.16)
project(cmi_consumer LANGUAGES C)
find_package(cmi CONFIG REQUIRED)
add_executable(cmi_example predict.c)
target_link_libraries(cmi_example PRIVATE cmi::cmi)
