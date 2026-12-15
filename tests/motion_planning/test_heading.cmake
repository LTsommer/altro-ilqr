# Exercise both file formats through the real executable, including rematching.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/scenarios/heading")
file(MAKE_DIRECTORY "${dir}")
file(READ "${MP_CONFIG}" soft)
execute_process(COMMAND "${MP}" "${dir}" --summary
                RESULT_VARIABLE rc OUTPUT_VARIABLE log)
if(NOT rc EQUAL 0 OR NOT log MATCHES "HeadingCostFunc is loaded"
        OR log MATCHES "HeadingDiffConstraint is loaded")
    message(FATAL_ERROR "Expected the default soft heading term: ${log}")
endif()

string(REGEX REPLACE "weight.heading=[^\n]+\n" "" missing "${soft}")
file(WRITE "${dir}/missing.conf" "${missing}")
execute_process(COMMAND "${MP}" "${dir}" --config "${dir}/missing.conf"
                RESULT_VARIABLE rc ERROR_VARIABLE error)
if(rc EQUAL 0 OR NOT error MATCHES "weight.heading")
    message(FATAL_ERROR "Missing heading weight was not rejected")
endif()

# Keep the original rematching fixture independent of the current mp defaults.
file(READ "${MP_XY_CONFIG}" xy)
string(REGEX REPLACE "weight.heading=[^\n]+\n" "" hard "${xy}")
string(REPLACE "offset,heading," "offset," hard "${hard}")
string(REPLACE "safe,vel," "safe,heading,vel," hard "${hard}")
file(WRITE "${dir}/hard.conf" "${hard}\nlimit.yaw_diff_min=-0.1\nlimit.yaw_diff_max=0.1\nconstraint.heading.dual=1\nconstraint.heading.penalty=10\n")
execute_process(COMMAND "${MP}" "${dir}" --scenario alternating --weights fixed --config "${dir}/hard.conf" --summary
                RESULT_VARIABLE rc OUTPUT_VARIABLE log)
if(NOT rc EQUAL 0 OR NOT log MATCHES "HeadingDiffConstraint is loaded"
        OR log MATCHES "HeadingCostFunc is loaded" OR NOT log MATCHES "Reference check : passed"
        OR NOT log MATCHES "Reference corrections : [1-9]")
    message(FATAL_ERROR "Expected the hard-heading case to recheck and correct: ${log}")
endif()
