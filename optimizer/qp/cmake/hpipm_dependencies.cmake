include(FetchContent)

# Both upstream projects call their CPU option TARGET, with distinct allowed values.
function(add_qp_libraries)
    FetchContent_Declare(blasfeo
        URL https://codeload.github.com/giaf/blasfeo/tar.gz/1fe2654d7a1c645b8c0bca4c20c4cc32267c2212
        URL_HASH SHA256=7d41e255ae9a92ad8c03bef9b5ef41f328c5f5ad96e45b3494944dcb69caf31c)
    FetchContent_Declare(hpipm
        URL https://codeload.github.com/giaf/hpipm/tar.gz/refs/tags/0.1.4
        URL_HASH SHA256=1af1041fb6610f5bfcde3e8d8c02731dc52a937e589d65db73e28dcfa8c4cef3)

    set(BLASFEO_EXAMPLES OFF CACHE BOOL "Skip BLASFEO examples")
    set(HPIPM_TESTING OFF CACHE BOOL "Skip HPIPM examples")
    set(BLAS_API OFF CACHE BOOL "Only build native BLASFEO API")
    if(APPLE AND CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64")
        set(TARGET ARMV8A_APPLE_M1)
    else()
        set(TARGET GENERIC)
    endif()
    # Ensure older upstream CMake policies preserve the normal variable above.
    set(TARGET GENERIC CACHE STRING "Default CPU for HPIPM")
    FetchContent_MakeAvailable(blasfeo)
    set(TARGET GENERIC)
    set(BLASFEO_PATH "${blasfeo_SOURCE_DIR}")
    FetchContent_MakeAvailable(hpipm)
endfunction()
add_qp_libraries()
