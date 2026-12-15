# Exercise the real executable. A crash or an unintended success must fail.
function(expect_error message_pattern)
    execute_process(COMMAND "${SQP_MP}" ${ARGN}
                    RESULT_VARIABLE rc ERROR_VARIABLE diagnostic OUTPUT_QUIET)
    if(NOT "${rc}" STREQUAL "1" OR NOT diagnostic MATCHES "${message_pattern}")
        message(FATAL_ERROR "Expected exit 1 and '${message_pattern}', got ${rc}: ${diagnostic}")
    endif()
endfunction()

set(dir "${CMAKE_CURRENT_BINARY_DIR}/results/error_cases")
file(MAKE_DIRECTORY "${dir}")
expect_error("Usage: sqp_mp")
expect_error("Unknown solver" invalid default fixed "${dir}")
expect_error("Unknown scene" official missing fixed "${dir}")
expect_error("Unknown scene or weights" official default missing "${dir}")

# Force failures without relying on permissions or the host filesystem.
file(WRITE "${dir}/file" "not a directory")
expect_error("Cannot create" official default fixed "${dir}/file/subdir")
foreach(name IN ITEMS trajectory trace metrics)
    set(out "${dir}/blocked_${name}")
    file(MAKE_DIRECTORY "${out}/${name}.csv")
    expect_error("Cannot write .*${name}[.]csv" official default fixed "${out}")
endforeach()
