include_directories(${Python3_INCLUDE_DIRS})

get_target_property(PYTHON_COMMON_SOURCE_DIR pyariadne-python-common SOURCE_DIR)

add_library(pyariadne-algebra-submodule-obj OBJECT
    algebra_submodule.cpp
    graded_submodule.cpp
    nested_graded_submodule.cpp
    linear_algebra_submodule.cpp
    spectral_submodule.cpp
    invariant_subspace_submodule.cpp
    matrix_functions_submodule.cpp
    polynomial_submodule.cpp
    differentiation_submodule.cpp
    fixed_univariate_differential_submodule.cpp
    fixed_differential_submodule.cpp
)
target_include_directories(pyariadne-algebra-submodule-obj PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}"
    "${PYTHON_COMMON_SOURCE_DIR}/include"
    $<TARGET_PROPERTY:pyariadne-interval,INTERFACE_INCLUDE_DIRECTORIES>
)
target_link_libraries(pyariadne-algebra-submodule-obj PRIVATE
    pyariadne-python-common
    pybind11::module
    algebra
)
set_target_properties(pyariadne-algebra-submodule-obj PROPERTIES POSITION_INDEPENDENT_CODE ON)
if(MSVC)
    target_compile_options(pyariadne-algebra-submodule-obj PRIVATE
        /bigobj
        /wd4702
    )
endif()

add_library(pyariadne-algebra INTERFACE)
target_sources(pyariadne-algebra INTERFACE
    $<TARGET_OBJECTS:pyariadne-algebra-submodule-obj>
)
target_include_directories(pyariadne-algebra INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<TARGET_PROPERTY:pyariadne-interval,INTERFACE_INCLUDE_DIRECTORIES>
)
target_link_libraries(pyariadne-algebra INTERFACE
    pyariadne-interval
)

ariadne_add_python_module(
    NAME algebra
    MODULE_IMPORT_NAME pyariadne_algebra
    MODULE_SOURCE algebra_module.cpp
)
