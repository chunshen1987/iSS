set(ISS_SMASH_BUILD_JOBS 1 CACHE STRING "Parallel jobs when building SMASH dependencies")

block()
    set(deps "${CMAKE_CURRENT_BINARY_DIR}/_deps/iss-smash")
    file(MAKE_DIRECTORY "${deps}")

    # Probe in a child configure because SMASH's config requires its dependencies
    # even when the outer find_package call is optional.
    set(search "${deps}/search.cmake")
    file(WRITE "${search}" "")
    foreach(var IN ITEMS
            CMAKE_CXX_COMPILER CMAKE_CXX_COMPILER_LAUNCHER CMAKE_TOOLCHAIN_FILE
            CMAKE_OSX_ARCHITECTURES CMAKE_OSX_DEPLOYMENT_TARGET CMAKE_OSX_SYSROOT
            CMAKE_PREFIX_PATH CMAKE_FIND_ROOT_PATH CMAKE_MODULE_PATH
            SMASH_DIR SMASH_ROOT Pythia_DIR Pythia_ROOT PYTHIA_ROOT_DIR Pythia_CONFIG_EXECUTABLE
            Pythia_INCLUDE_DIR Pythia_LIBRARY Pythia_XMLDOC_DIR Eigen3_DIR GSL_ROOT_DIR)
        if(DEFINED ${var} AND NOT "${${var}}" MATCHES "-NOTFOUND$")
            file(APPEND "${search}" "set(${var} [==[${${var}}]==] CACHE STRING \"\" FORCE)\n")
        endif()
    endforeach()

    set(probe_source "${CMAKE_CURRENT_LIST_DIR}/smash-probe")
    set(bootstrap "${CMAKE_CURRENT_LIST_DIR}/bootstrap_smash.cmake")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
        "${bootstrap}" "${probe_source}/CMakeLists.txt")
    set(probe_result "${deps}/found.cmake")
    set(probe_command "${CMAKE_COMMAND}" --fresh -S "${probe_source}" -B "${deps}/probe"
        -C "${search}" "-DISS_SMASH_PROBE_RESULT=${probe_result}")
    execute_process(COMMAND ${probe_command}
        RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE error)
    file(WRITE "${deps}/probe.log" "${output}\n${error}")

    set(managed "${deps}/managed.cmake")
    if(NOT result EQUAL 0 AND EXISTS "${managed}")
        execute_process(COMMAND ${probe_command} -C "${managed}"
            RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE error)
        file(WRITE "${deps}/managed-probe.log" "${output}\n${error}")
    endif()

    if(NOT result EQUAL 0)
        message(STATUS "SMASH 3.4.2 or a required dependency was not found. Building dependencies in ${deps}")
        execute_process(
            COMMAND "${CMAKE_COMMAND}" "-DISS_SMASH_DEPS_DIR=${deps}"
                "-DISS_SMASH_SEARCH=${search}" "-DISS_SMASH_BUILD_JOBS=${ISS_SMASH_BUILD_JOBS}"
                -P "${bootstrap}"
            RESULT_VARIABLE bootstrap_result)
        if(NOT bootstrap_result EQUAL 0)
            message(FATAL_ERROR
                "SMASH dependency setup failed. See ${deps}/probe.log and the bootstrap output above.")
        endif()
        execute_process(COMMAND ${probe_command} -C "${managed}" COMMAND_ERROR_IS_FATAL ANY)
    endif()

    include("${probe_result}")
    # Prefer Eigen's config package over SMASH 3.4.2's legacy FindEigen3 module.
    set(CMAKE_FIND_PACKAGE_PREFER_CONFIG TRUE)
    find_package(SMASH 3.4.2 EXACT CONFIG REQUIRED COMPONENTS Core)
endblock()
