set(ISS_MICROCANONICAL_SOURCE_DIR "" CACHE PATH "Local microcanonical_cooper_frye sources")

if (ISS_MICROCANONICAL_SOURCE_DIR)
    set(microcanonical_source "${ISS_MICROCANONICAL_SOURCE_DIR}")
else ()
    if (CMAKE_VERSION VERSION_LESS 3.18)
        message(FATAL_ERROR "Provide ISS_MICROCANONICAL_SOURCE_DIR or use CMake 3.18 or newer to download the sampler")
    endif ()
    include(FetchContent)
    FetchContent_Declare(iss_microcanonical_source
        GIT_REPOSITORY https://github.com/chunshen1987/microcanonical_cooper_frye.git
        GIT_TAG a14d61e54614f92bfdc89674e74655bf120d11d6
        # Configure below so the upstream library is static and its CLI is excluded.
        SOURCE_SUBDIR include)
    FetchContent_MakeAvailable(iss_microcanonical_source)
    set(microcanonical_source "${iss_microcanonical_source_SOURCE_DIR}")
endif ()

if (NOT EXISTS "${microcanonical_source}/third_party/smash/src/random.cc")
    message(FATAL_ERROR "Update the microcanonical sampler checkout to a14d61e54614f92bfdc89674e74655bf120d11d6 or newer with bundled SMASH utilities")
endif ()

function(add_microcanonical_dependency source)
    set(BUILD_SHARED_LIBS OFF)
    add_subdirectory("${source}" "${CMAKE_CURRENT_BINARY_DIR}/microcanonical-upstream" EXCLUDE_FROM_ALL)
endfunction()
add_microcanonical_dependency("${microcanonical_source}")

add_library(iss_microcanonical STATIC
    "${PROJECT_SOURCE_DIR}/src/microcanonical_sampler.cpp")
set_target_properties(iss_microcanonical microcanonical_sampling
    PROPERTIES POSITION_INDEPENDENT_CODE ON)
find_package(Threads REQUIRED)
target_link_libraries(iss_microcanonical PRIVATE microcanonical_sampling Threads::Threads)

# Keep the bundled SMASH symbols and RNG separate from the cascade library.
target_compile_definitions(iss_microcanonical PRIVATE smash=iss_microcanonical_smash)
target_compile_definitions(microcanonical_sampling PRIVATE smash=iss_microcanonical_smash)
# Upstream's OpenMP loops share mutable sampler state. Build them serially.
if (OpenMP_CXX_FOUND)
    target_compile_options(microcanonical_sampling PRIVATE -fno-openmp)
endif ()
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(microcanonical_sampling PRIVATE -Wno-unknown-pragmas)
endif ()
