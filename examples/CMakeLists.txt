# Example programs, also used by the README. With the tests, ctest runs them on a written file.
foreach(example write_file read_kmers read_blocks read_sections)
    add_executable(kff_${example} ${example}.cpp)
    target_link_libraries(kff_${example} PRIVATE kff)
    if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(kff_${example} PRIVATE -Wall -Wextra)
    endif()
endforeach()

if (KFF_BUILD_TESTS)
    add_test(NAME examples COMMAND ${CMAKE_COMMAND}
        -DWRITE=$<TARGET_FILE:kff_write_file>
        -DREAD_KMERS=$<TARGET_FILE:kff_read_kmers>
        -DREAD_BLOCKS=$<TARGET_FILE:kff_read_blocks>
        -DREAD_SECTIONS=$<TARGET_FILE:kff_read_sections>
        -DEXPECTED=${CMAKE_CURRENT_SOURCE_DIR}/expected_kmers.txt
        -DWORK=${CMAKE_CURRENT_BINARY_DIR}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/run_examples.cmake)
endif()
