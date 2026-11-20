add_executable(kff_tests
    main.cpp
    test_header.cpp
    test_variables.cpp
    test_raw.cpp
    test_minimizer.cpp
    test_minimizer_reference.cpp
    test_index.cpp
    test_reader.cpp
    test_file.cpp
    test_block_writes.cpp
    test_block_reads.cpp
    test_errors.cpp
    test_malformed.cpp
    test_lifecycle.cpp
)
target_link_libraries(kff_tests PRIVATE kff)
target_compile_features(kff_tests PRIVATE cxx_std_17)
if (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(kff_tests PRIVATE -Wall -Wextra)
endif()

add_test(NAME kff_tests COMMAND kff_tests)

# The C++ code of the README comes from the compiled examples
add_executable(kff_readme_check readme_check.cpp)
target_compile_features(kff_readme_check PRIVATE cxx_std_17)
add_test(NAME readme_examples COMMAND kff_readme_check ${PROJECT_SOURCE_DIR}/README.md ${PROJECT_SOURCE_DIR})
