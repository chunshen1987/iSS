cmake_minimum_required(VERSION 3.28)

if(NOT ISS_SMASH_BUILD_JOBS MATCHES "^[1-9][0-9]*$")
    message(FATAL_ERROR "ISS_SMASH_BUILD_JOBS must be a positive integer")
endif()

include("${ISS_SMASH_SEARCH}")
set(deps "${ISS_SMASH_DEPS_DIR}")
file(MAKE_DIRECTORY "${deps}")
file(LOCK "${deps}/bootstrap.lock" GUARD PROCESS)

set(smash_source "${deps}/smash-src")
set(smash_commit d5713070acbd3f124b312ca1fe8056478f5d2cc8)
set(smash_tag refs/tags/SMASH-3.4.2)
find_program(git NAMES git REQUIRED)
if(NOT EXISTS "${smash_source}/.git")
    message(STATUS "Downloading SMASH-3.4.2 at commit ${smash_commit}")
    set(checkout "${deps}/smash-download")
    execute_process(COMMAND "${git}" -c init.defaultBranch=main init --quiet "${checkout}"
        COMMAND_ERROR_IS_FATAL ANY)
    # SMASH uses the release tag to name its install directory. Fetch the tag
    # as metadata and explicitly check out the commit it points to.
    execute_process(COMMAND "${git}" -C "${checkout}" fetch --depth 1 --no-tags
        https://github.com/smash-transport/smash.git "${smash_commit}" "${smash_tag}:${smash_tag}"
        COMMAND_ERROR_IS_FATAL ANY)
    execute_process(COMMAND "${git}" -C "${checkout}" rev-parse "${smash_tag}^{commit}"
        OUTPUT_VARIABLE tag_commit OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
    if(NOT tag_commit STREQUAL smash_commit)
        message(FATAL_ERROR "SMASH-3.4.2 points to ${tag_commit}, expected ${smash_commit}")
    endif()
    execute_process(COMMAND "${git}" -C "${checkout}" checkout --quiet --detach "${smash_commit}"
        COMMAND_ERROR_IS_FATAL ANY)
    file(RENAME "${checkout}" "${smash_source}")
endif()
execute_process(COMMAND "${git}" rev-parse HEAD WORKING_DIRECTORY "${smash_source}"
    OUTPUT_VARIABLE revision OUTPUT_STRIP_TRAILING_WHITESPACE COMMAND_ERROR_IS_FATAL ANY)
if(NOT revision STREQUAL smash_commit)
    message(FATAL_ERROR "Expected SMASH revision ${smash_commit} in ${smash_source}, found ${revision}")
endif()

set(pythia_result "${deps}/pythia.cmake")
execute_process(
    COMMAND "${CMAKE_COMMAND}" --fresh -S "${CMAKE_CURRENT_LIST_DIR}/smash-probe" -B "${deps}/pythia-probe"
        -C "${ISS_SMASH_SEARCH}" "-DISS_SMASH_PROBE_PYTHIA_MODULE=${smash_source}/cmake"
        "-DISS_SMASH_PROBE_RESULT=${pythia_result}"
    RESULT_VARIABLE pythia_status OUTPUT_VARIABLE output ERROR_VARIABLE error)
file(WRITE "${deps}/pythia-probe.log" "${output}\n${error}")

if(pythia_status EQUAL 0)
    include("${pythia_result}")
    message(STATUS "Using existing PYTHIA 8.316 at ${Pythia_LIBRARY}")
else()
    set(pythia_source "${deps}/pythia8316")
    set(Pythia_CONFIG_EXECUTABLE "${pythia_source}/bin/pythia8-config")
    set(Pythia_LIBRARY "${pythia_source}/lib/libpythia8.a")
    set(Pythia_INCLUDE_DIR "${pythia_source}/include")
    set(Pythia_XMLDOC_DIR "${pythia_source}/share/Pythia8/xmldoc")
    if(NOT EXISTS "${deps}/pythia-built" OR NOT EXISTS "${Pythia_LIBRARY}"
            OR NOT EXISTS "${Pythia_XMLDOC_DIR}/Version.xml")
        find_program(make NAMES gmake make REQUIRED)
        set(archive "${deps}/pythia8316.tgz")
        set(pythia_hash 1d99301aafd6896b57435edd73850e53f368f0021a647b12cf25584d77313489)
        set(cached_hash "")
        if(EXISTS "${archive}")
            file(SHA256 "${archive}" cached_hash)
        endif()
        if(NOT cached_hash STREQUAL pythia_hash)
            find_program(curl NAMES curl REQUIRED)
            message(STATUS "Downloading PYTHIA 8.316")
            execute_process(COMMAND "${curl}" --fail --location --silent --show-error
                https://pythia.org/releases/pythia83/pythia8316.tgz --output "${archive}.partial"
                COMMAND_ERROR_IS_FATAL ANY)
            file(SHA256 "${archive}.partial" downloaded_hash)
            if(NOT downloaded_hash STREQUAL pythia_hash)
                message(FATAL_ERROR "Unexpected SHA256 for the downloaded PYTHIA 8.316 archive")
            endif()
            file(RENAME "${archive}.partial" "${archive}")
        endif()
        file(ARCHIVE_EXTRACT INPUT "${archive}" DESTINATION "${deps}")
        message(STATUS "Building PYTHIA 8.316 with ${ISS_SMASH_BUILD_JOBS} jobs")
        execute_process(COMMAND "${CMAKE_COMMAND}" -E env "CXX=${CMAKE_CXX_COMPILER}"
            ./configure "--prefix=${pythia_source}" "--cxx-common=-std=c++17 -O3 -fPIC -pthread"
            WORKING_DIRECTORY "${pythia_source}" COMMAND_ERROR_IS_FATAL ANY)
        execute_process(COMMAND "${make}" "-j${ISS_SMASH_BUILD_JOBS}" lib/libpythia8.a
            WORKING_DIRECTORY "${pythia_source}" OUTPUT_FILE "${deps}/pythia-build.log"
            ERROR_FILE "${deps}/pythia-build.log" RESULT_VARIABLE build_result)
        if(NOT build_result EQUAL 0)
            message(FATAL_ERROR "PYTHIA build failed. See ${deps}/pythia-build.log.")
        endif()
        file(TOUCH "${deps}/pythia-built")
    endif()
endif()

message(STATUS "Building SMASH 3.4.2 Core with ${ISS_SMASH_BUILD_JOBS} jobs")
set(smash_build "${deps}/smash-build")
set(smash_prefix "${deps}/install")
execute_process(
    COMMAND "${CMAKE_COMMAND}" -S "${smash_source}" -B "${smash_build}" -C "${ISS_SMASH_SEARCH}"
        "-DCMAKE_INSTALL_PREFIX=${smash_prefix}" -DCMAKE_FIND_PACKAGE_PREFER_CONFIG=ON
        "-DPythia_CONFIG_EXECUTABLE=${Pythia_CONFIG_EXECUTABLE}" "-DPythia_LIBRARY=${Pythia_LIBRARY}"
        "-DPythia_INCLUDE_DIR=${Pythia_INCLUDE_DIR}" "-DPythia_XMLDOC_DIR=${Pythia_XMLDOC_DIR}"
        -DTRY_USE_ROOT=OFF -DTRY_USE_HEPMC=OFF -DTRY_USE_RIVET=OFF
        # SMASH defaults to -march=native. A library tuned for the build CPU
        # stops with an illegal instruction on older grid nodes.
        "-DSMASH_ARCH_FLAG="
    COMMAND_ERROR_IS_FATAL ANY)
execute_process(COMMAND "${CMAKE_COMMAND}" --build "${smash_build}" --parallel "${ISS_SMASH_BUILD_JOBS}"
    OUTPUT_FILE "${deps}/smash-build.log" ERROR_FILE "${deps}/smash-build.log"
    RESULT_VARIABLE build_result)
if(NOT build_result EQUAL 0)
    message(FATAL_ERROR "SMASH build failed. See ${deps}/smash-build.log.")
endif()
execute_process(COMMAND "${CMAKE_COMMAND}" --install "${smash_build}"
    OUTPUT_FILE "${deps}/smash-install.log" ERROR_FILE "${deps}/smash-install.log"
    RESULT_VARIABLE install_result)
if(NOT install_result EQUAL 0)
    message(FATAL_ERROR "SMASH installation failed. See ${deps}/smash-install.log.")
endif()

set(SMASH_DIR "${smash_prefix}/smash-3.4.2/lib/cmake/SMASH")
file(WRITE "${deps}/managed.cmake" "")
foreach(var IN ITEMS SMASH_DIR Pythia_LIBRARY Pythia_INCLUDE_DIR Pythia_XMLDOC_DIR)
    file(APPEND "${deps}/managed.cmake" "set(${var} [==[${${var}}]==] CACHE STRING \"\" FORCE)\n")
endforeach()
