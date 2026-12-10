# Source files of the fatrop library: the common part, then one group per problem type
set(FATROP_SOURCES
    linear_algebra/lu_factorization.cpp
    linear_algebra/vector.cpp
    ip_algorithm/ip_filter.cpp
    ip_algorithm/ip_utils.cpp
)

if(FATROP_WITH_OCP)
    list(APPEND FATROP_SOURCES
        ocp/dims.cpp
        ocp/problem_info.cpp
        ocp/jacobian.cpp
        ocp/hessian.cpp
        ocp/aug_system_solver.cpp
        ocp/pd_system_orig.cpp
        ocp/pd_solver_orig.cpp
        ocp/pd_system_resto.cpp
        ocp/instantiate.cpp
    )
endif()

if(FATROP_WITH_DENSE)
    list(APPEND FATROP_SOURCES
        dense/dims.cpp
        dense/problem_info.cpp
        dense/jacobian.cpp
        dense/hessian.cpp
        dense/aug_system_solver.cpp
        dense/pd_system_orig.cpp
        dense/pd_solver_orig.cpp
        dense/pd_system_resto.cpp
        dense/nlp_dense.cpp
        dense/instantiate.cpp
    )
endif()

if(FATROP_WITH_GRAPH)
    list(APPEND FATROP_SOURCES
        graph/block_sparsity.cpp
        graph/block_pd_matrix.cpp
        graph/linear_system.cpp
        graph/elimination_order.cpp
        graph/symbolic_factorization.cpp
        graph/linear_solver.cpp
        graph/dims.cpp
        graph/problem_info.cpp
        graph/hessian.cpp
        graph/jacobian.cpp
        graph/nlp_graph.cpp
        graph/graph_blockwise_adapter.cpp
        graph/aug_system_solver.cpp
        graph/pd_system_orig.cpp
        graph/pd_solver_orig.cpp
        graph/pd_system_resto.cpp
        graph/instantiate.cpp
    )
endif()

# The soft-constraint layer, instantiated for the OCP and dense problem types
if(FATROP_WITH_OCP AND FATROP_WITH_DENSE)
    list(APPEND FATROP_SOURCES
        soft/ip_alg_builder.cpp
        soft/ip_algorithm.cpp
        soft/ip_convergence_check.cpp
        soft/ip_convergence_check_resto.cpp
        soft/ip_data.cpp
        soft/ip_eq_mult_initializer.cpp
        soft/ip_initializer.cpp
        soft/ip_initializer_resto.cpp
        soft/ip_iterate.cpp
        soft/ip_iteration_output.cpp
        soft/ip_iteration_output_resto.cpp
        soft/ip_linesearch.cpp
        soft/ip_mu_update.cpp
        soft/ip_nlp_orig.cpp
        soft/ip_nlp_resto.cpp
        soft/ip_resto_phase_min_cl1.cpp
        soft/ip_search_dir.cpp
        soft/nlp_soft.cpp
        soft/pd_solver_orig.cpp
        soft/pd_solver_resto.cpp
        soft/pd_system_orig.cpp
        soft/pd_system_resto.cpp
        soft/problem_info.cpp
    )
endif()

# Create the fatrop library (shared or static, per BUILD_SHARED_LIBS)
add_library(fatrop ${FATROP_SOURCES})
target_compile_definitions(fatrop PRIVATE FATROP_VERSION="${PROJECT_VERSION}")

# Set properties for the fatrop target
set_target_properties(fatrop PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION} # ABI not stable across releases
)

# Link fatrop with blasfeo
target_link_libraries(fatrop PUBLIC blasfeo)

# Specify include directories for the target
target_include_directories(fatrop
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)


# Define install targets
set(INSTALL_TARGETS fatrop)

# Export the target
install(TARGETS ${INSTALL_TARGETS}
    EXPORT fatropTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

# Install header files (only .hpp)
install(DIRECTORY ${CMAKE_SOURCE_DIR}/include/fatrop
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        FILES_MATCHING PATTERN "*.hpp")

# Install the export
install(EXPORT fatropTargets
        FILE fatropTargets.cmake
        NAMESPACE fatrop::
        DESTINATION ${CMAKE_INSTALL_DIR})
