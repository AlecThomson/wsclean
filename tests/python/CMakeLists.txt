# The 'source' symbolic link simplifies running python tests manually inside
# ${CMAKE_CURRENT_BINARY_DIR}:
# It allows using 'python3 -m pytest [OPTIONS] source/basic_checks.py' instead of
# 'python3 -m pytest [OPTIONS] ../../wsclean/tests/tests/python/basic_checks.py'.
execute_process(
  COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_SOURCE_DIR}
          ${CMAKE_CURRENT_BINARY_DIR}/source)

configure_file(config_vars.py.in config_vars.py)

add_custom_target(
  integrationchecks
  COMMAND
    python3 -B -m pytest --exitfirst -v --durations=0
    --junitxml=${CMAKE_BINARY_DIR}/check_integration.xml
    ${CMAKE_CURRENT_SOURCE_DIR}/basic_checks.py
    ${CMAKE_CURRENT_SOURCE_DIR}/image_cache_checks.py
    ${CMAKE_CURRENT_SOURCE_DIR}/mpi_checks.py
    ${CMAKE_CURRENT_SOURCE_DIR}/reuse_reorder_checks.py
    ${CMAKE_CURRENT_SOURCE_DIR}/spectral_imaging_checks.py)

if(BUILD_DASK)
  add_custom_target(
    daskchecks
    COMMAND
      ${CMAKE_COMMAND} -E env PYTHONPATH=${CMAKE_BINARY_DIR}/python python3 -B
      -m pytest --exitfirst -v --durations=0
      --junitxml=${CMAKE_BINARY_DIR}/check_dask.xml
      ${CMAKE_CURRENT_SOURCE_DIR}/dask_checks.py)
  add_dependencies(daskchecks wsclean wsclean_dask_core)
endif()

add_custom_target(
  featurechecks
  COMMAND
    ${CMAKE_COMMAND} -E env RUN_EXPENSIVE_TESTS=false python3 -B -m pytest
    --exitfirst -v --durations=0
    --junitxml=${CMAKE_BINARY_DIR}/check_features.xml
    ${CMAKE_CURRENT_SOURCE_DIR}/feature_checks.py)

if(EVERYBEAM_FOUND)
  add_dependencies(featurechecks lofar_3c196_ms)
endif()

add_custom_target(
  facetchecks
  COMMAND
    ${CMAKE_COMMAND} -E env RUN_EXPENSIVE_TESTS=false python3 -B -m pytest
    --exitfirst -v --durations=0
    --junitxml=${CMAKE_BINARY_DIR}/check_facets.xml
    ${CMAKE_CURRENT_SOURCE_DIR}/facet_checks.py)

add_custom_target(
  longfacetchecks
  COMMAND
    ${CMAKE_COMMAND} -E env RUN_EXPENSIVE_TESTS=true python3 -B -m pytest
    --exitfirst -v --durations=0
    --junitxml=${CMAKE_BINARY_DIR}/check_facets_long.xml
    ${CMAKE_CURRENT_SOURCE_DIR}/facet_checks.py::TestFacets::test_shared_facet_reads_and_writes
)

add_custom_target(
  gridderchecks
  COMMAND
    python3 -B -m pytest --exitfirst -v --durations=0
    --junitxml=${CMAKE_BINARY_DIR}/check_gridder.xml
    ${CMAKE_CURRENT_SOURCE_DIR}/gridder_checks.py)

add_custom_target(
  subpixelrendererchecks
  COMMAND
    python3 -B -m pytest --exitfirst -v --durations=0
    --junitxml=${CMAKE_BINARY_DIR}/check_gridder.xml
    ${CMAKE_CURRENT_SOURCE_DIR}/sub_pixel_renderer_checks.py)

# Test a number of wsclean commands, which can be considered system level tests
add_custom_target(
  longsystemchecks
  COMMAND
    python3 -B -m pytest --exitfirst -v --durations=0
    --junitxml=${CMAKE_BINARY_DIR}/check_long_system.xml
    ${CMAKE_CURRENT_SOURCE_DIR}/vela_deconvolution_checks.py
    ${CMAKE_CURRENT_SOURCE_DIR}/aterms_checks.py
    ${CMAKE_CURRENT_SOURCE_DIR}/long_system_checks.py)
