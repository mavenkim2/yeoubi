find_package(OpenVDB CONFIG QUIET HINTS "${OPENVDB_ROOT}")
if (NOT OpenVDB_FOUND)
    message(STATUS "OpenVDB was not found at ${OPENVDB_ROOT}: ${OpenVDB_NOT_FOUND_MESSAGE}")
    return()
endif()

message(STATUS "OpenVDB found at ${OpenVDB_DIR}")

add_library(ybi_openvdb STATIC openvdb_volume.cpp)
target_include_directories(ybi_openvdb PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_include_directories(ybi_openvdb SYSTEM PUBLIC
    "${PROJECT_SOURCE_DIR}/third_party/openvdb/nanovdb")
target_compile_definitions(ybi_openvdb PRIVATE NANOVDB_USE_OPENVDB)
target_link_libraries(ybi_openvdb PRIVATE OpenVDB::openvdb)

set_property(TARGET TBB::tbb PROPERTY MAP_IMPORTED_CONFIG_RELWITHDEBINFO Release)
if (WIN32)
    get_target_property(openvdb_runtime OpenVDB::openvdb_shared IMPORTED_LOCATION_RELEASE)
    get_target_property(onetbb_runtime TBB::tbb IMPORTED_LOCATION_RELEASE)
    set(YBI_OPENVDB_RUNTIME_FILES "${openvdb_runtime};${onetbb_runtime}" PARENT_SCOPE)
endif()

set(WITH_OPENVDB ON PARENT_SCOPE)

