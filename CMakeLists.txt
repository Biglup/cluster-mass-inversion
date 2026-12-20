# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

cmake_minimum_required(VERSION 3.16)
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" CMI_VERSION LIMIT_COUNT 1)
project(cmi VERSION ${CMI_VERSION} LANGUAGES C)
option(TESTING_ENABLED "Build C and shared numerical checks" OFF)
option(SANITIZERS_ENABLED "Enable address and undefined behavior sanitizers" OFF)
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(SANITIZERS_ENABLED)
  add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()
if(TESTING_ENABLED)
  enable_testing()
endif()
add_subdirectory(lib)
