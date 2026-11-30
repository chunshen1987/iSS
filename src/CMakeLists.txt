set (SOURCES
    iSS.cpp
    arsenal.cpp
    ParameterReader.cpp
    RandomVariable1DArray.cpp
    RandomVariable2DArray.cpp
    Random.cpp
    TableFunction.cpp
    Table.cpp
    eos_4D.cpp
    emissionfunction.cpp
    readindata.cpp
    particle_decay.cpp
    pretty_ostream.cpp
    MomentumSamplerShell.cpp
    BosonMomentumSampler.cpp
    FermionMomentumSampler.cpp
    MomentumSamplerBase.cpp
    FSSW.cpp
    urqmd_output.cpp
    urqmd_transport.cpp
    smash_transport.cpp
    spin_polarization.cpp
    Histogram.cpp
    Spectators.cpp
)

if (NOT ISS_ENABLE_JAM)
    list(APPEND SOURCES jam_transport.cpp)
endif ()

function(enable_smash target)
    target_compile_definitions(${target} PRIVATE ISS_WITH_SMASH)
    target_compile_features(${target} PRIVATE cxx_std_17)
    target_link_libraries(${target} SMASH::smash Threads::Threads)
    set_property(TARGET ${target} PROPERTY INSTALL_RPATH_USE_LINK_PATH TRUE)
    # CMake omits in-tree link directories from the automatic install RPATH.
    # Keep the directory of the selected SMASH library on each direct user.
    set_property(TARGET ${target} APPEND PROPERTY INSTALL_RPATH
        "$<TARGET_FILE_DIR:SMASH::smash>")
endfunction()

add_library(${lib_name} SHARED ${SOURCES})
if (APPLE)
    set_target_properties (${lib_name} PROPERTIES COMPILE_FLAGS "-DAPPLE")
endif (APPLE)
target_link_libraries (${lib_name} ${LIBS} ${ZLIB_LIBRARIES})
if (ISS_ENABLE_URQMD)
    target_compile_definitions(${lib_name} PRIVATE ISS_WITH_URQMD)
    target_link_libraries(${lib_name} iss_urqmd_fortran Threads::Threads)
endif ()
if (ISS_ENABLE_SMASH)
    enable_smash(${lib_name})
endif ()

if (link_with_lib)
    add_executable(${exe_name} main.cpp)
    target_link_libraries (${exe_name} ${lib_name} ${LIBS} ${ZLIB_LIBRARIES})
else (link_with_lib)
    add_executable(${exe_name} main.cpp ${SOURCES})
    target_link_libraries (${exe_name} ${LIBS} ${ZLIB_LIBRARIES})
    if (ISS_ENABLE_URQMD)
        target_compile_definitions(${exe_name} PRIVATE ISS_WITH_URQMD)
        target_link_libraries(${exe_name} iss_urqmd_fortran Threads::Threads)
    endif ()
endif (link_with_lib)

set_target_properties(${exe_name} PROPERTIES
    INSTALL_RPATH "$<IF:$<PLATFORM_ID:Darwin>,@loader_path/lib,$ORIGIN/lib>")
if (ISS_ENABLE_SMASH AND NOT link_with_lib)
    enable_smash(${exe_name})
endif ()

if (ISS_ENABLE_MICROCANONICAL)
    target_compile_definitions(${lib_name} PRIVATE ISS_WITH_MICROCANONICAL)
    target_link_libraries(${lib_name} iss_microcanonical)
    if (NOT link_with_lib)
        target_compile_definitions(${exe_name} PRIVATE ISS_WITH_MICROCANONICAL)
        target_link_libraries(${exe_name} iss_microcanonical)
    endif ()
endif ()

if (ISS_ENABLE_JAM)
    target_link_libraries(${lib_name} iss_jam)
    if (NOT link_with_lib)
        target_link_libraries(${exe_name} iss_jam)
    endif ()
endif ()

if (APPLE)
    set_target_properties (${exe_name} PROPERTIES COMPILE_FLAGS "-DAPPLE")
endif (APPLE)
install(TARGETS ${exe_name} ${lib_name}
        RUNTIME DESTINATION ${CMAKE_HOME_DIRECTORY}
        LIBRARY DESTINATION lib
        ARCHIVE DESTINATION lib/static)

if (unittest)
    add_executable (unittest_Spectators.e Spectators_UnitTest.cpp)
    target_link_libraries (unittest_Spectators.e ${lib_name} ${LIBS})
    install(TARGETS unittest_Spectators.e ${lib_name}
            RUNTIME DESTINATION ${CMAKE_HOME_DIRECTORY}/tests
            LIBRARY DESTINATION lib
            ARCHIVE DESTINATION lib/static)
endif (unittest)

if (ISS_ENABLE_SMASH OR ISS_ENABLE_URQMD OR ISS_ENABLE_MICROCANONICAL OR ISS_ENABLE_JAM)
    find_program(ISS_PYTHON_EXECUTABLE python3)
endif ()

if (ISS_ENABLE_MICROCANONICAL AND ISS_PYTHON_EXECUTABLE)
    add_test(NAME microcanonical_sampling
             COMMAND "${ISS_PYTHON_EXECUTABLE}"
                     "${PROJECT_SOURCE_DIR}/tests/TestMicrocanonicalSampling.py"
                     $<TARGET_FILE:${exe_name}> "${ISS_ENABLE_URQMD}" "${ISS_ENABLE_SMASH}")
endif ()

if (ISS_ENABLE_SMASH OR ISS_ENABLE_URQMD OR ISS_ENABLE_JAM)
    add_executable(test_transport_sample_batch ../tests/TestTransportSampleBatch.cpp)
    target_include_directories(test_transport_sample_batch PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(test_transport_sample_batch ${lib_name})
    add_test(NAME transport_sample_batch COMMAND test_transport_sample_batch)
endif ()

if (ISS_ENABLE_JAM)
    add_executable(test_jam_transport ../tests/TestJAMTransport.cpp)
    target_include_directories(test_jam_transport PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(test_jam_transport ${lib_name})
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/jam-test")
    add_test(NAME jam_transport COMMAND test_jam_transport
             WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/jam-test")
    set_tests_properties(jam_transport PROPERTIES
        ENVIRONMENT "ISS_JAM_TABULATIONS=${CMAKE_CURRENT_BINARY_DIR}/jam-test")
    if (ISS_PYTHON_EXECUTABLE)
        add_test(NAME jam_in_memory_cli
                 COMMAND "${ISS_PYTHON_EXECUTABLE}"
                         "${PROJECT_SOURCE_DIR}/tests/TestJAMTransport.py"
                         $<TARGET_FILE:${exe_name}> "${ISS_ENABLE_MICROCANONICAL}")
        set_tests_properties(jam_in_memory_cli PROPERTIES DEPENDS jam_transport
            ENVIRONMENT "ISS_JAM_TABULATIONS=${CMAKE_CURRENT_BINARY_DIR}/jam-test")
    endif ()
endif ()

if (ISS_ENABLE_SMASH AND ISS_PYTHON_EXECUTABLE)
    add_test(NAME smash_in_memory_cli
             COMMAND "${ISS_PYTHON_EXECUTABLE}"
                     "${PROJECT_SOURCE_DIR}/tests/TestSMASHTransport.py"
                     $<TARGET_FILE:${exe_name}>)
endif ()

if (ISS_ENABLE_SMASH)
    add_executable(test_smash_transport ../tests/TestSMASHTransport.cpp)
    target_include_directories(test_smash_transport PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(test_smash_transport ${lib_name})
    add_test(NAME smash_transport COMMAND test_smash_transport)
endif ()

if (ISS_ENABLE_URQMD)
    add_executable(test_urqmd_transport ../tests/TestUrQMDTransport.cpp)
    target_include_directories(test_urqmd_transport PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(test_urqmd_transport ${lib_name})
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/urqmd-test")
    add_test(NAME urqmd_transport
             COMMAND test_urqmd_transport
             WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/urqmd-test")
    set_tests_properties(urqmd_transport PROPERTIES ENVIRONMENT "URQMD_TAB=tables.dat")

    if (ISS_PYTHON_EXECUTABLE)
        add_test(NAME urqmd_in_memory_cli
                 COMMAND "${ISS_PYTHON_EXECUTABLE}"
                         "${PROJECT_SOURCE_DIR}/tests/TestUrQMDTransport.py"
                         $<TARGET_FILE:${exe_name}>)
    endif ()
endif ()
