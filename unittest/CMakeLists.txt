# Option to use system Google Test (default is OFF)
option(WITH_BUILD_GTEST "Use system-installed Google Test" OFF)

if(NOT WITH_BUILD_GTEST)
  # Try to find system-installed Google Test
  find_package(GTest)
endif()

if(NOT WITH_BUILD_GTEST AND GTest_FOUND)
  message(STATUS "Using system-installed Google Test")
else()
  if(NOT WITH_BUILD_GTEST)
    message(STATUS "System Google Test not found. Falling back to fetching Google Test.")
  endif()

# Add Google Test
include(FetchContent)
  FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/03597a01ee50ed33e9dfd640b249b4be3799d395.zip
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  )
  FetchContent_MakeAvailable(googletest)
endif()

# Add Google Test
include(GoogleTest)

# A test executable linked against Google Test and fatrop
function(fatrop_add_test name source)
  add_executable(${name} ${source})
  target_link_libraries(${name} GTest::gtest GTest::gtest_main blasfeo fatrop)
  gtest_discover_tests(${name})
endfunction()

fatrop_add_test(vector_test linear_algebra/vector_test.cpp)
fatrop_add_test(matrix_test linear_algebra/matrix_test.cpp)
fatrop_add_test(lu_factorization_test linear_algebra/lu_factorization_test.cpp)
fatrop_add_test(ip_filter_test ip_algorithm/ip_filter_test.cpp)
fatrop_add_test(options_test common/options_test.cpp)

if(FATROP_WITH_OCP)
  fatrop_add_test(jacobian_hessian_test ocp/jacobian_hessian_test.cpp)
  fatrop_add_test(aug_system_solver_test ocp/aug_system_solver_test.cpp)
  fatrop_add_test(problem_info_test ocp/problem_info_test.cpp)
  fatrop_add_test(pd_system_solver_test ocp/pd_system_solver_test.cpp)
  fatrop_add_test(pd_resto_solver_test ocp/pd_resto_solver_test.cpp)
  fatrop_add_test(ocp_test ocp/ocp_test.cpp)
  fatrop_add_test(nlp_ocp_test ocp/nlp_ocp_test.cpp)
  fatrop_add_test(ocp_ip_data_solve_test ocp/ocp_ip_data_solve_test.cpp)
  fatrop_add_test(ip_search_dir_test ocp/ip_search_dir_test.cpp)
  fatrop_add_test(ip_search_dir_resto_test ocp/ip_search_dir_resto_test.cpp)
  fatrop_add_test(ocp_evaluation_error_test ocp/evaluation_error_test.cpp)
  fatrop_add_test(ip_initializer_test ip_algorithm/ip_initializer_test.cpp)
  if(FATROP_WITH_SOFT)
    fatrop_add_test(soft_nlp_soft_ocp_test soft/nlp_soft_ocp_test.cpp)
    fatrop_add_test(soft_pd_system_solver_test soft/pd_system_solver_test.cpp)
  endif()
  if(BUILD_WITH_C_INTERFACE)
    fatrop_add_test(c_interface_test ocp/c_interface_test.cpp)
  endif()
endif()

if(FATROP_WITH_DENSE)
  fatrop_add_test(dense_jacobian_hessian_test dense/jacobian_hessian_test.cpp)
  fatrop_add_test(dense_problem_info_test dense/problem_info_test.cpp)
  fatrop_add_test(dense_aug_system_solver_test dense/aug_system_solver_test.cpp)
  fatrop_add_test(dense_pd_system_solver_test dense/pd_system_solver_test.cpp)
  fatrop_add_test(dense_nlp_dense_test dense/nlp_dense_test.cpp)
  fatrop_add_test(dense_eval_derivatives_test dense/eval_derivatives_test.cpp)
  fatrop_add_test(dense_resto_manifold_test dense/resto_manifold_test.cpp)
  if(FATROP_WITH_SOFT)
    fatrop_add_test(soft_nlp_soft_dense_test soft/nlp_soft_dense_test.cpp)
  endif()
  fatrop_add_test(dense_evaluation_error_test dense/evaluation_error_test.cpp)
  if(FATROP_WITH_OCP)
    fatrop_add_test(dense_vs_ocp_regression_test dense/dense_vs_ocp_regression_test.cpp)
  endif()
endif()

if(FATROP_WITH_GRAPH)
  fatrop_add_test(graph_linear_solver_test graph/linear_solver_test.cpp)
  fatrop_add_test(graph_nlp_graph_test graph/nlp_graph_test.cpp)
  fatrop_add_test(graph_elimination_order_test graph/elimination_order_test.cpp)
endif()
