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
