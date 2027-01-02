# Keep the release and build trees relocatable. Resolve helpers relative to
# the executable only, never relative to an input directory or PATH.

install(TARGETS fqdup RUNTIME DESTINATION bin COMPONENT fqdup)
if(NOT FQDUP_BALANCED_ENDS)
    message(STATUS "Explicit compatibility build with the previous R8 merger")
    return()
endif()
if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux" OR NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
    message(FATAL_ERROR "Balanced Ends requires x86-64 Linux. For the previous engine set FQDUP_BALANCED_ENDS=OFF.")
endif()
set(FQDUP_BALANCED_ARCHIVE "${CMAKE_CURRENT_SOURCE_DIR}/vendor/fqdup-balanced-named.tar.gz"
    CACHE FILEPATH "Pinned private Balanced Ends runtime archive")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${FQDUP_BALANCED_ARCHIVE}")
if(NOT EXISTS "${FQDUP_BALANCED_ARCHIVE}")
    message(FATAL_ERROR "Provide -DFQDUP_BALANCED_ARCHIVE=/path/to/fqdup-balanced-named.tar.gz or explicitly select the compatibility build with -DFQDUP_BALANCED_ENDS=OFF")
endif()
file(SHA256 "${FQDUP_BALANCED_ARCHIVE}" digest)
if(NOT digest STREQUAL "48b5dd61aa6ba150132b5226c87c8120ecce2b487a1335fbe0ac8df3301be175")
    message(FATAL_ERROR "Unexpected Balanced Ends archive digest: ${digest}")
endif()
set(stage "${CMAKE_CURRENT_BINARY_DIR}/balanced-${digest}")
file(MAKE_DIRECTORY "${stage}")
execute_process(COMMAND "${CMAKE_COMMAND}" -E tar xzf "${FQDUP_BALANCED_ARCHIVE}"
                WORKING_DIRECTORY "${stage}" RESULT_VARIABLE unpack)
if(NOT unpack EQUAL 0)
    message(FATAL_ERROR "Could not unpack Balanced Ends")
endif()
set(component "fqdup-balanced-0dcc24c3782147a0")
set(engine "${stage}/fqdup-balanced-named")
configure_file(src/balanced_scratch.sh "${engine}/balanced_scratch.sh" COPYONLY)
set_property(TARGET fqdup APPEND PROPERTY LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/balanced_scratch.sh")
target_compile_definitions(fqdup PRIVATE FQDUP_BALANCED_DIR="${component}")
add_custom_command(TARGET fqdup POST_BUILD
    COMMAND "${CMAKE_COMMAND}" -E copy_directory "${engine}" "$<TARGET_FILE_DIR:fqdup>/${component}"
    VERBATIM)
install(DIRECTORY "${engine}/" DESTINATION "bin/${component}" COMPONENT fqdup
        FILE_PERMISSIONS OWNER_READ GROUP_READ WORLD_READ PATTERN "fqdup" PERMISSIONS OWNER_READ OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE
        PATTERN "balanced_scratch.sh" PERMISSIONS OWNER_READ OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE
        PATTERN "libexec/*" PERMISSIONS OWNER_READ OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
add_test(NAME balanced_merge COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/balanced_merge.sh" $<TARGET_FILE:fqdup>)
add_test(NAME merge_alleles COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/merge_alleles.sh" $<TARGET_FILE:fqdup>)
add_test(NAME merge_derep_evidence COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/merge_derep_evidence.sh" $<TARGET_FILE:fqdup>)
