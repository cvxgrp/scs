# csvlog flake experiment (scratch branch, never merged; see README.md).
# run_arm.sh appends this to CMakeLists.txt of a scratch copy of the tree: the
# driver is built like scs_add_test's targets (same definitions, libraries
# and include directories), without a ctest entry.
if(BUILD_TESTING)
  function(csvx_add_driver NAME LINK_TARGET)
    add_executable(${NAME} experiment/csvlog_flake/csvx_driver.c)
    target_compile_definitions(${NAME} PRIVATE ${COMPILER_OPTS})
    target_link_libraries(${NAME} PRIVATE ${LINK_TARGET}
                                          ${SCS_TEST_LINK_LIBRARIES})
    target_include_directories(
      ${NAME}
      PRIVATE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/test;${SCS_BUILD_INCLUDE_DIR};${CMAKE_CURRENT_SOURCE_DIR}/${LINSYS}>"
    )
  endfunction()
  csvx_add_driver(csvx_driver_direct scs::scsdir)
  csvx_add_driver(csvx_driver_indirect scs::scsindir)
endif()
