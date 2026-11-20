# Test of the examples: kff_write_file writes a file, kff_read_kmers and kff_read_blocks must
# print its kmers (expected_kmers.txt), kff_read_sections must describe it.
# Variables: WRITE, READ_KMERS, READ_BLOCKS, READ_SECTIONS (programs), EXPECTED, WORK (directory).
set(FILE ${WORK}/example.kff)
file(REMOVE ${FILE})

execute_process(COMMAND ${WRITE} ${FILE} RESULT_VARIABLE status ERROR_VARIABLE errors)
if (NOT status EQUAL 0)
    message(FATAL_ERROR "kff_write_file failed: ${errors}")
endif()

file(READ ${EXPECTED} expected)
foreach(reader ${READ_KMERS} ${READ_BLOCKS})
    execute_process(COMMAND ${reader} ${FILE} RESULT_VARIABLE status OUTPUT_VARIABLE kmers ERROR_VARIABLE errors)
    if (NOT status EQUAL 0)
        message(FATAL_ERROR "${reader} failed: ${errors}")
    endif()
    if (NOT kmers STREQUAL expected)
        message(FATAL_ERROR "${reader} printed:\n${kmers}\nexpected:\n${expected}")
    endif()
endforeach()

execute_process(COMMAND ${READ_SECTIONS} ${FILE} RESULT_VARIABLE status OUTPUT_VARIABLE description ERROR_VARIABLE errors)
if (NOT status EQUAL 0)
    message(FATAL_ERROR "kff_read_sections failed: ${errors}")
endif()
foreach(line "metadata: kff-cpp-api example" "section r: 2 blocks" "  3 kmers: ACTAAACTGATT"
             "section m: minimizer AAACTGAT, 2 blocks" "  3 kmers: ACT[AAACTGAT]T" "  1 kmers: [AAACTGAT]CG")
    string(FIND "${description}" "${line}" found)
    if (found EQUAL -1)
        message(FATAL_ERROR "kff_read_sections did not print \"${line}\":\n${description}")
    endif()
endforeach()
message(STATUS "${description}")
