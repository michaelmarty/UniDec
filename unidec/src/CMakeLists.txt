cmake_minimum_required(VERSION 3.25)
project(UniDec C)

set(CMAKE_C_STANDARD 11)

option(UNIDEC_REQUIRE_INTELLLVM "Fail configuration unless IntelLLVM is the C compiler" OFF)
if(UNIDEC_REQUIRE_INTELLLVM AND NOT CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    message(FATAL_ERROR
            "UNIDEC_REQUIRE_INTELLLVM is enabled, but CMake selected ${CMAKE_C_COMPILER_ID} "
            "(${CMAKE_C_COMPILER}).")
endif()

# Removes annoying warnings to define this
if(MSVC)
    add_definitions(-D_CRT_SECURE_NO_WARNINGS)
endif()

# Set the UniDec directory
#set(UNIDEC_DIR "${CMAKE_CURRENT_SOURCE_DIR}../")
cmake_path(GET CMAKE_CURRENT_SOURCE_DIR PARENT_PATH UNIDEC_DIR)
message(STATUS "UniDec Dir: ${UNIDEC_DIR}")

# Set the installation directory
set(INSTALL_DIR "${UNIDEC_DIR}/bin")

# The net in netflag 1 is optional. Empty builds the stub; a folder with src/unidecnet.c builds the net and
# deploys to that folder's bin, so these binaries never replace the ones in unidec/bin.
set(UNIDEC_NET_DIR "" CACHE PATH "Folder with src/unidecnet.c; empty builds the stub")
if(UNIDEC_NET_DIR)
    if(NOT EXISTS "${UNIDEC_NET_DIR}/src/unidecnet.c")
        message(FATAL_ERROR "UNIDEC_NET_DIR has no src/unidecnet.c: ${UNIDEC_NET_DIR}")
    endif()
    set(UNIDEC_NET_SOURCE "${UNIDEC_NET_DIR}/src/unidecnet.c")
    set(INSTALL_DIR "${UNIDEC_NET_DIR}/bin")
else()
    set(UNIDEC_NET_SOURCE unidecnet_stub.c)
endif()
message(STATUS "Install Dir: ${INSTALL_DIR}")

# Discover HDF5 through CMake so Homebrew, Linux distributions, and custom
# prefixes all work without hard-coded include or library directories.
if(MSVC AND NOT DEFINED HDF5_ROOT AND EXISTS "C:/Program Files/HDF_Group/HDF5/2.1.1")
    set(HDF5_ROOT "C:/Program Files/HDF_Group/HDF5/2.1.1" CACHE PATH "HDF5 installation directory")
endif()
find_package(HDF5 REQUIRED COMPONENTS C HL)
message(STATUS "HDF5 version: ${HDF5_VERSION}")
message(STATUS "HDF5 include directories: ${HDF5_INCLUDE_DIRS}")

add_library(unideclib SHARED udmain.c udmain.h
        udcompat.h
        udfastmath.h
        udtools.c
        udtools.h
        udstruct.c
        udstruct.h
        udio.c
        udio.h
        udcore.c
        udcore.h
        h5io.c
        h5io.h
        UD_score.c
        UD_score.h
        UD_analysis.c
        UD_analysis.h
        UD_dataproc.c
        UD_dataproc.h
        UD_conv.h
        UD_conv.c
        UniDecIM.c
        UniDecIM.h
        ${UNIDEC_NET_SOURCE}
        unidecnet.h
        unidec_api.h
)
#target_include_directories(unideclib INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
add_executable(unidec
        UniDec.c
        UniDec.h
        udcompat.h
        udfastmath.h
        udtools.c
        udtools.h
        udstruct.c
        udstruct.h
        udio.c
        udio.h
        udmain.c
        udmain.h
        udcore.c
        udcore.h
        h5io.c
        h5io.h
        UD_dataproc.c
        UD_dataproc.h
        UD_analysis.c
        UD_analysis.h
        UD_score.c
        UD_score.h
        UD_conv.h
        UD_conv.c
        UniDecIM.c
        UniDecIM.h
        UniDecIM_Main.c
        UniDecIM_Main.h
        UD_charge.h
        UD_charge.c
        UniDecCD_Main.c
        UniDecCD_Main.h
        UCCD_Main.c
        UCCD_Main.h
        UniChrom_Main.c
        UniChrom_Main.h
        UniChrom_Nonlinear.c
        UniChrom_Nonlinear.h
        MetaUniDec_Main.c
        MetaUniDec_Main.h
        ${UNIDEC_NET_SOURCE}
        unidecnet.h
)

target_include_directories(unidec PRIVATE ${HDF5_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(unideclib PRIVATE ${HDF5_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR})

# The Python package launches the executable from unidec/bin. Emit the target
# there directly; the generator expression prevents multi-config generators
# from appending a configuration subdirectory.
set_target_properties(unidec PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "$<1:${INSTALL_DIR}>"
)

# The ctypes wrapper loads the shared library from unidec/bin. Deploy it next
# to the platform executable for normal IDE builds and CI builds alike.
add_custom_command(TARGET unideclib POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory "${INSTALL_DIR}"
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
                "$<TARGET_FILE:unideclib>"
                "${INSTALL_DIR}/$<TARGET_FILE_NAME:unideclib>"
        COMMENT "Deploying UniDec shared library to ${INSTALL_DIR}"
)

#target_link_libraries(unidec PRIVATE unideclib)
#target_include_directories(unideclib INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(unideclib PRIVATE UNIDEC_BUILD_DLL)
set_target_properties(unideclib PROPERTIES LINKER_LANGUAGE C)

# Set linking for HDF5 libraries
target_link_libraries(unidec PUBLIC ${HDF5_LIBRARIES} ${HDF5_HL_LIBRARIES})
target_link_libraries(unideclib PUBLIC ${HDF5_LIBRARIES} ${HDF5_HL_LIBRARIES})
# IF not msvc add this
if(NOT MSVC)
    target_link_libraries(unidec PUBLIC m ${CMAKE_DL_LIBS})
    target_link_libraries(unideclib PUBLIC m ${CMAKE_DL_LIBS})
    # If linux
    if (UNIX AND NOT APPLE)
        set_target_properties(unidec PROPERTIES OUTPUT_NAME "unideclinux")
    elseif (APPLE)
        set_target_properties(unidec PROPERTIES OUTPUT_NAME "unidecmac")
    endif()
endif()

#target_link_libraries(unidec PUBLIC unideclib)

# Set linking for the Fourier transforms. MKL is used where it is found, and the
# bundled PocketFFT everywhere else. Both provide the same FFTW functions.
option(UNIDEC_REQUIRE_MKL "Fail configuration unless Intel MKL is found" OFF)
if(WIN32)
    # Link the Windows MKL implementation into both binaries so they can run
    # from unidec/bin after an MKL upgrade without finding versioned DLLs on PATH.
    set(MKL_LINK static)
    set(MKL_INTERFACE lp64)
endif()
find_package(MKL QUIET)
if (MKL_FOUND)
    message(STATUS "Fourier transforms: Intel MKL")
    target_compile_definitions(unidec PRIVATE UNIDEC_USE_MKL)
    target_include_directories(unidec PRIVATE "${MKL_ROOT}/include")
    if (WIN32)
        target_link_libraries(unidec PRIVATE MKL::MKL)
        target_link_libraries(unideclib PRIVATE MKL::MKL)
    else()
        target_link_libraries(unidec PUBLIC ${MKL_LIBRARIES} mkl_rt)
        target_link_libraries(unideclib PUBLIC mkl_rt)
    endif()
    include_directories(${MKL_INCLUDE_DIRS})
    set(FFTW_DIR "${MKL_ROOT}/include/fftw")
    include_directories("${FFTW_DIR}")
    message(STATUS "MKL Include: ${MKL_INCLUDE_DIRS}")
elseif(UNIDEC_REQUIRE_MKL)
    message(FATAL_ERROR "UNIDEC_REQUIRE_MKL is enabled, but CMake did not find Intel MKL.")
else()
    message(STATUS "Fourier transforms: PocketFFT")
    enable_language(CXX)
    find_package(Threads REQUIRED)
    foreach(target unidec unideclib)
        # Visual Studio projects ignore the C++17 setting of a target that links as C.
        set_property(TARGET ${target} PROPERTY LINKER_LANGUAGE CXX)
        target_sources(${target} PRIVATE pocketfft/udfft.cpp)
        target_compile_features(${target} PRIVATE cxx_std_17)
        target_include_directories(${target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/pocketfft")
        target_link_libraries(${target} PUBLIC Threads::Threads)
        if(MSVC)
            # Link the C++ runtime statically, because an older msvcp140.dll next to the
            # program crashes in std::mutex. The C runtime stays shared with HDF5.
            set_property(TARGET ${target} PROPERTY MSVC_RUNTIME_LIBRARY MultiThreaded)
            target_link_options(${target} PRIVATE /NODEFAULTLIB:libucrt.lib /DEFAULTLIB:ucrt.lib)
        endif()
    endforeach()
endif()
# MKL and PocketFFT plan single-threaded transforms unless they are told otherwise.
target_compile_definitions(unidec PRIVATE UNIDEC_USE_FFTW_THREADS)

option(UNIDEC_ENABLE_OPENMP "Build UniDec with OpenMP parallelism" ON)
option(UNIDEC_PROFILE_UNICHROM "Emit UniChrom wall-time phase timings" OFF)
if(UNIDEC_PROFILE_UNICHROM)
    target_compile_definitions(unidec PRIVATE UNICHROM_PROFILE)
endif()
if(UNIDEC_ENABLE_OPENMP)
    find_package(OpenMP)
endif()
if(UNIDEC_ENABLE_OPENMP AND OpenMP_C_FOUND)
    target_link_libraries(unidec PUBLIC OpenMP::OpenMP_C)
    target_link_libraries(unideclib PUBLIC OpenMP::OpenMP_C)
elseif(UNIDEC_ENABLE_OPENMP)
    message(STATUS "OpenMP not found, proceeding without it.")
else()
    message(STATUS "OpenMP explicitly disabled; building serial UniDec targets.")
endif()

# Optimization
target_compile_options(unidec PRIVATE
        $<$<AND:$<C_COMPILER_ID:MSVC>,$<CONFIG:Release>>:/O2>
        $<$<AND:$<NOT:$<C_COMPILER_ID:MSVC>>,$<CONFIG:Release>>:-O3>
)
# Optimization
target_compile_options(unideclib PRIVATE
        $<$<AND:$<C_COMPILER_ID:MSVC>,$<CONFIG:Release>>:/O2>
        $<$<AND:$<NOT:$<C_COMPILER_ID:MSVC>>,$<CONFIG:Release>>:-O3>
)

# Keep the arithmetic feeding the iterative deconvolution consistent across compilers.
# udstruct.c converts the peak width. One rounding difference there grows over the iterations.
if(WIN32 AND CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    set_property(SOURCE udcore.c udmain.c udstruct.c APPEND PROPERTY COMPILE_OPTIONS /fp:precise)
elseif(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    set_property(SOURCE udcore.c udmain.c udstruct.c udtools.c APPEND PROPERTY COMPILE_OPTIONS -ffp-contract=off)
endif()

# Install the executable
install(TARGETS unidec unideclib
        RUNTIME DESTINATION ${INSTALL_DIR}
        LIBRARY DESTINATION ${INSTALL_DIR}
        ARCHIVE DESTINATION ${INSTALL_DIR})

