set(ISS_JAM_SOURCE_DIR "" CACHE PATH "Local JAM2 source checkout")
set(ISS_JAM_PYTHIA_SOURCE_DIR "" CACHE PATH "Local modified PYTHIA 8.244mod2 source tree")

if (NOT ISS_JAM_SOURCE_DIR OR NOT ISS_JAM_PYTHIA_SOURCE_DIR)
    if (CMAKE_VERSION VERSION_LESS 3.18)
        message(FATAL_ERROR "Use CMake 3.18 or newer to fetch JAM2, or supply both JAM2 source paths")
    endif ()
    include(FetchContent)
endif ()

if (ISS_JAM_SOURCE_DIR)
    set(jam_source "${ISS_JAM_SOURCE_DIR}")
else ()
    FetchContent_Declare(iss_jam_source
        GIT_REPOSITORY https://github.com/ynara305/jam2.0.git
        GIT_TAG a8399018b8028e609b327aaf7fe27b413a7ab097)
    FetchContent_MakeAvailable(iss_jam_source)
    set(jam_source "${iss_jam_source_SOURCE_DIR}")
endif ()

if (ISS_JAM_PYTHIA_SOURCE_DIR)
    set(jam_pythia "${ISS_JAM_PYTHIA_SOURCE_DIR}")
else ()
    FetchContent_Declare(iss_jam_pythia
        URL "https://drive.usercontent.google.com/download?id=10ZKyqbM0tE-Ca6EUCRCgvHniImAchK0v&export=download&confirm=t"
        DOWNLOAD_NAME pythia-8.244mod2.tar.gz
        URL_HASH SHA256=aab8093ff201a866d63c0d616331628aadcb790d0faf98cf3e252c149f2a98c6)
    FetchContent_MakeAvailable(iss_jam_pythia)
    set(jam_pythia "${iss_jam_pythia_SOURCE_DIR}")
endif ()

set(jam_xml "${jam_pythia}/share/Pythia8/xmldoc")
if (NOT EXISTS "${jam_source}/jam2/JAM.cxx" OR NOT EXISTS "${jam_xml}/Index.xml")
    message(FATAL_ERROR "JAM requires the JAM2 source tree and the modified PYTHIA 8.244mod2 source tree from the JAM2 README")
endif ()

# Adapt build-tree copies and leave users' checkouts intact.
function(iss_jam_copy_with_replacement source output old new)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${source}")
    file(READ "${source}" contents)
    string(FIND "${contents}" "${old}" offset)
    if (offset EQUAL -1)
        message(FATAL_ERROR "Unexpected JAM2 or modified PYTHIA source at ${source}")
    endif ()
    string(REPLACE "${old}" "${new}" contents "${contents}")
    file(GENERATE OUTPUT "${output}" CONTENT "${contents}")
endfunction()

set(jam_generated "${CMAKE_CURRENT_BINARY_DIR}/jam-bridge")
iss_jam_copy_with_replacement("${jam_source}/jam2/JAM.cxx" "${jam_generated}/JAM.cxx"
    "pythia->readFile(fname);" "if (!fname.empty()) pythia->readFile(fname);")
iss_jam_copy_with_replacement("${jam_source}/jam2/initcond/InitialCondition.h"
    "${jam_generated}/jam2/initcond/InitialCondition.h"
    "particleData = jamParticleData->getParticleData();"
    "particleData = pd ? pd->getParticleData() : nullptr;")
iss_jam_copy_with_replacement("${jam_source}/jam2/hadrons/JamParticleData.h"
    "${jam_generated}/jam2/hadrons/JamParticleData.h" "int pid(int id) {"
    "bool hasPid(int id) const { return pID.count(std::abs(id)) != 0; }\n    int pid(int id) {")
# JAM and SMASH can load their own XML data even when PYTHIA8DATA is set.
iss_jam_copy_with_replacement("${jam_pythia}/src/Pythia.cc" "${jam_generated}/Pythia.cc"
    "\"PYTHIA8DATA\"" "\"ISS_JAM_PYTHIA8DATA\"")
file(GENERATE OUTPUT "${jam_generated}/config.h" CONTENT "#define PACKAGE_VERSION \"2.0097\"\n")

file(GLOB jam_pythia_sources "${jam_pythia}/src/*.cc")
list(REMOVE_ITEM jam_pythia_sources "${jam_pythia}/src/Pythia.cc")
add_library(iss_jam_pythia8244 STATIC ${jam_pythia_sources} "${jam_generated}/Pythia.cc")
target_include_directories(iss_jam_pythia8244 SYSTEM PRIVATE "${jam_pythia}/include")
target_compile_definitions(iss_jam_pythia8244 PRIVATE "XMLDIR=\"${jam_xml}\"")
target_link_libraries(iss_jam_pythia8244 PRIVATE ${CMAKE_DL_LIBS})

set(jam_sources "${jam_generated}/JAM.cxx" "${jam_source}/jam2/JamAna.cxx"
    "${jam_source}/jam2/fluid/cornelius.cpp")
foreach(directory collision fluid hadrons initcond interaction meanfield xsection)
    file(GLOB units "${jam_source}/jam2/${directory}/*.cxx")
    list(APPEND jam_sources ${units})
endforeach ()
set_source_files_properties(${jam_sources} PROPERTIES OBJECT_DEPENDS
    "${jam_generated}/jam2/initcond/InitialCondition.h;${jam_generated}/jam2/hadrons/JamParticleData.h")
add_library(iss_jam2 STATIC ${jam_sources})
target_include_directories(iss_jam2 SYSTEM PRIVATE "${jam_generated}" "${jam_source}" "${jam_pythia}/include")
target_link_libraries(iss_jam2 PRIVATE iss_jam_pythia8244)

add_library(iss_jam STATIC "${PROJECT_SOURCE_DIR}/src/jam_transport.cpp")
target_include_directories(iss_jam SYSTEM PRIVATE "${jam_generated}" "${jam_source}" "${jam_pythia}/include")
target_compile_definitions(iss_jam PRIVATE ISS_WITH_JAM "ISS_JAM_XMLDIR=\"${jam_xml}\"")
find_package(Threads REQUIRED)
target_link_libraries(iss_jam PRIVATE iss_jam2 Threads::Threads)

# SMASH uses PYTHIA 8.316. Keep the two C++ namespaces and symbols distinct.
foreach(target iss_jam_pythia8244 iss_jam2 iss_jam)
    target_compile_definitions(${target} PRIVATE Pythia8=iss_jam_Pythia8)
    target_compile_features(${target} PRIVATE cxx_std_17)
    set_target_properties(${target} PROPERTIES POSITION_INDEPENDENT_CODE ON)
endforeach ()
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    foreach(target iss_jam_pythia8244 iss_jam2)
        target_compile_options(${target} PRIVATE -O2 -g0 -w)
    endforeach ()
endif ()
