include(CTest)

set(UNIT_TESTS
    test_differential
    test_eigen_decomposition
    test_complex_eigen_decomposition
    test_schur_decomposition
    test_invariant_subspace
    test_spectrum
    test_determinant
    test_validated_root_contractors
    test_algebra
    test_expansion
    test_graded
    test_matrix
    test_matrix_exponential
    test_matrix_phi_functions
    test_matrix_semigroup
    test_multi_index
    test_polynomial
    test_chebyshev_polynomial
    test_chebyshev_polynomial_linkage
    test_bernstein_polynomial
    test_positive_definiteness
    test_cholesky_decomposition
    test_positive_definite_solve
    test_linear_independence
    test_sweeper
    test_symmetric_matrix
    test_univariate_differential
    test_series
    test_vector
)

foreach(TEST ${UNIT_TESTS})
    add_executable(${TEST} ${TEST}.cpp)
    target_link_libraries(${TEST} PRIVATE ariadne-algebra algebra ariadne-testing)
    add_test(NAME ${TEST} COMMAND $<TARGET_FILE:${TEST}> --concise)
    if(WIN32)
        set_tests_properties(${TEST} PROPERTIES
            ENVIRONMENT_MODIFICATION
                "PATH=path_list_prepend:$<TARGET_FILE_DIR:ariadne-algebra>"
        )
    endif()
endforeach()

add_custom_target(tests)
add_dependencies(tests ${UNIT_TESTS})
