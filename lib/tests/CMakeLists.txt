# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

find_package(Python3 COMPONENTS Interpreter REQUIRED)
set(FIXTURE "${CMAKE_CURRENT_BINARY_DIR}/fixture.h")
add_custom_command(OUTPUT "${FIXTURE}"
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/fixture.py" "${FIXTURE}"
  DEPENDS fixture.py ../../testdata/weak.json ../../testdata/manifest.json VERBATIM)
add_executable(test_profile check.c "${FIXTURE}")
target_include_directories(test_profile PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
target_link_libraries(test_profile PRIVATE cmi)
add_test(NAME reference_profile COMMAND test_profile)
add_executable(test_boundaries boundaries.c)
target_link_libraries(test_boundaries PRIVATE cmi)
add_test(NAME compact_boundaries COMMAND test_boundaries)
add_executable(test_cosmology cosmology.c)
target_link_libraries(test_cosmology PRIVATE cmi)
add_test(NAME cosmology COMMAND test_cosmology)
add_executable(test_scatter scatter.c)
target_link_libraries(test_scatter PRIVATE cmi)
add_test(NAME scatter COMMAND test_scatter)
add_executable(test_halo halo.c)
target_link_libraries(test_halo PRIVATE cmi)
add_test(NAME halo COMMAND test_halo)
add_executable(test_fit fit.c)
target_link_libraries(test_fit PRIVATE cmi)
add_test(NAME nfw_fit COMMAND test_fit)
add_executable(test_posterior posterior.c)
target_link_libraries(test_posterior PRIVATE cmi)
add_test(NAME nfw_posterior COMMAND test_posterior)
