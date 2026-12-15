# Compare the real zero-argument entry point with the selected six-state profile.
set(dir "${CMAKE_CURRENT_BINARY_DIR}/scenarios/default-cli")
file(MAKE_DIRECTORY "${dir}" "${dir}/explicit")
execute_process(COMMAND "${MP}" WORKING_DIRECTORY "${dir}" RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "mp failed with no arguments")
endif()
execute_process(COMMAND "${MP}" "${dir}/explicit" riccati --scenario default
                --weights adaptive --active-set predictive --config "${MP_CONFIG}" --summary
                RESULT_VARIABLE rc OUTPUT_VARIABLE log)
if(NOT rc EQUAL 0 OR NOT log MATCHES "LateralCost is loaded"
        OR NOT log MATCHES "AL-iLQR us .* : [0-9]+ [0-9]+ [0-9]+ [0-9]+"
        OR NOT log MATCHES "AL-iLQR counts .* : [1-9][0-9]* [1-9][0-9]* [1-9][0-9]* [1-9][0-9]* [1-9][0-9]*"
        OR NOT log MATCHES "Heading searches : [1-9]"
        OR NOT log MATCHES "Heading segment checks : [1-9]"
        OR NOT log MATCHES "Heading cache hits : [1-9]"
        OR NOT log MATCHES "TerminalLateralCost is loaded"
        OR NOT log MATCHES "ProgressCost is loaded"
        OR NOT log MATCHES "DotCurveCostFunc is loaded"
        OR NOT log MATCHES "CentripetalJerkCostFunc is loaded")
    message(FATAL_ERROR "Expected the six-state baseline: ${log}")
endif()
foreach(file IN ITEMS mp_trajectory.csv mp_road.csv mp_path_validation.json)
    execute_process(COMMAND "${CMAKE_COMMAND}" -E compare_files
                    "${dir}/${file}" "${dir}/explicit/${file}" RESULT_VARIABLE rc)
    if(NOT rc EQUAL 0)
        message(FATAL_ERROR "Default and explicit adaptive runs differ in ${file}")
    endif()
endforeach()
