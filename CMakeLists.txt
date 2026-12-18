cmake_minimum_required(VERSION 3.16)
project(v4zip VERSION 3.2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_SIZEOF_VOID_P EQUAL 8)
    message(FATAL_ERROR "v4zip requires a 64-bit build")
endif()

option(V4ZIP_ENABLE_CUDA "Enable native NVIDIA CUDA backend" OFF)

find_package(Threads REQUIRED)
find_path(ZSTD_INCLUDE_DIR NAMES zstd.h)
find_library(ZSTD_LIBRARY NAMES zstd)
if(NOT ZSTD_INCLUDE_DIR OR NOT ZSTD_LIBRARY)
    message(FATAL_ERROR "Install the libzstd development headers and library")
endif()

set(V4ZIP_CORE_SOURCES
    src/dna.cpp
    src/archive.cpp
    src/archive2.cpp
    src/side_streams.cpp
    src/compute/cpu_motif_scanner.cpp
    src/compute/vulkan_motif_scanner.cpp
    src/compute/motif_scanner_factory.cpp
    src/governance/os_resource_adapters.cpp
    src/io/atomic_file_stream.cpp
    src/io/disk_sequence_swap_store.cpp
    src/io/archive_stream_pipeline.cpp
    src/ontology/ontological_dna_codec.cpp
    src/ontology/ontological_dna_decoder.cpp
    src/ontology/persistent_homology_session.cpp
)

set(V4ZIP_EXTRA_LIBS Threads::Threads)
set(V4ZIP_EXTRA_DEFS "")

if(UNIX)
    list(APPEND V4ZIP_EXTRA_LIBS ${CMAKE_DL_LIBS})
endif()

if(APPLE)
    enable_language(OBJCXX)
    set(CMAKE_OBJCXX_STANDARD 17)
    set(CMAKE_OBJCXX_STANDARD_REQUIRED ON)
    find_library(METAL_FRAMEWORK Metal)
    find_library(FOUNDATION_FRAMEWORK Foundation)
    if(METAL_FRAMEWORK AND FOUNDATION_FRAMEWORK)
        list(APPEND V4ZIP_CORE_SOURCES src/compute/metal_motif_scanner.mm)
        list(APPEND V4ZIP_EXTRA_LIBS "${METAL_FRAMEWORK}" "${FOUNDATION_FRAMEWORK}")
        list(APPEND V4ZIP_EXTRA_DEFS V4ZIP_HAS_METAL=1)
        set_source_files_properties(src/compute/metal_motif_scanner.mm PROPERTIES COMPILE_FLAGS "-fobjc-arc")
    endif()
endif()

if(V4ZIP_ENABLE_CUDA)
    include(CheckLanguage)
    check_language(CUDA)
    if(NOT CMAKE_CUDA_COMPILER)
        message(FATAL_ERROR "V4ZIP_ENABLE_CUDA=ON requested, but no CUDA compiler was found")
    endif()
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES "75;80;86;89;90")
    endif()
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 17)
    list(APPEND V4ZIP_CORE_SOURCES src/compute/cuda_motif_scanner.cu)
    list(APPEND V4ZIP_EXTRA_DEFS V4ZIP_HAS_CUDA=1)
endif()

add_library(v4zip_core STATIC ${V4ZIP_CORE_SOURCES})
add_library(v4zip::core ALIAS v4zip_core)
target_include_directories(v4zip_core
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
    PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
        "${ZSTD_INCLUDE_DIR}"
)
target_link_libraries(v4zip_core PUBLIC "${ZSTD_LIBRARY}" ${V4ZIP_EXTRA_LIBS})
target_compile_definitions(v4zip_core PRIVATE V4ZIP_VERSION="${PROJECT_VERSION}" ${V4ZIP_EXTRA_DEFS})

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(v4zip_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -Wpedantic>)
endif()

add_executable(v4zip src/main.cpp)
target_include_directories(v4zip PRIVATE src "${ZSTD_INCLUDE_DIR}")
target_link_libraries(v4zip PRIVATE v4zip_core)
target_compile_definitions(v4zip PRIVATE V4ZIP_VERSION="${PROJECT_VERSION}" ${V4ZIP_EXTRA_DEFS})
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(v4zip PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    add_executable(v4zip_regression_test tests/v4zip_regression_test.cpp)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(v4zip_regression_test PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    add_executable(v4zip_api_test tests/v4zip_api_test.cpp)
    target_include_directories(v4zip_api_test PRIVATE src "${ZSTD_INCLUDE_DIR}")
    target_link_libraries(v4zip_api_test PRIVATE v4zip_core)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(v4zip_api_test PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    enable_testing()
    add_test(NAME v4zip_help COMMAND v4zip --help)
    add_test(NAME v4zip_regression COMMAND v4zip_regression_test $<TARGET_FILE:v4zip>)
    add_test(NAME v4zip_api COMMAND v4zip_api_test)
endif()

install(TARGETS v4zip v4zip_core
    RUNTIME DESTINATION bin
    ARCHIVE DESTINATION lib
)
install(DIRECTORY include/v4zip DESTINATION include)
