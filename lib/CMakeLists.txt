# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

include(GNUInstallDirs)
add_library(cmi src/prepare.c src/model.c src/sample.c src/cosmology.c
  src/nfw.c src/covariance.c src/fit.c src/posterior.c src/scatter.c)
add_library(cmi::cmi ALIAS cmi)
target_include_directories(cmi PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
if(NOT MSVC)
  target_compile_options(cmi PRIVATE -Wall -Wextra -Wpedantic -Werror -Wshadow
    -Wstrict-prototypes -Wmissing-prototypes -Wundef -Wvla -ffp-contract=off)
  target_link_libraries(cmi PUBLIC m)
endif()
install(TARGETS cmi EXPORT CMITargets)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT CMITargets NAMESPACE cmi:: FILE cmiConfig.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/cmi)
if(TESTING_ENABLED)
  add_subdirectory(tests)
endif()
install(FILES ../LICENSE ../NOTICE
  DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/cmi)
