//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_src_instantiate_solver_hpp__
#define __fatrop_src_instantiate_solver_hpp__

// Explicit instantiation of the interior-point solver for one problem type. Include the headers
// of the problem type (dims, info, Jacobian, Hessian, PD systems and solvers) before this file,
// then use the macros inside namespace fatrop.

#include "fatrop/ip_algorithm/ip_alg_builder.hxx"
#include "fatrop/ip_algorithm/ip_algorithm.hxx"
#include "fatrop/ip_algorithm/ip_convergence_check.hxx"
#include "fatrop/ip_algorithm/ip_convergence_check_resto.hxx"
#include "fatrop/ip_algorithm/ip_data.hxx"
#include "fatrop/ip_algorithm/ip_eq_mult_initializer.hxx"
#include "fatrop/ip_algorithm/ip_initializer.hxx"
#include "fatrop/ip_algorithm/ip_initializer_resto.hxx"
#include "fatrop/ip_algorithm/ip_iterate.hxx"
#include "fatrop/ip_algorithm/ip_iteration_output.hxx"
#include "fatrop/ip_algorithm/ip_iteration_output_resto.hxx"
#include "fatrop/ip_algorithm/ip_linesearch.hxx"
#include "fatrop/ip_algorithm/ip_mu_update.hxx"
#include "fatrop/ip_algorithm/ip_nlp_orig.hxx"
#include "fatrop/ip_algorithm/ip_nlp_resto.hxx"
#include "fatrop/ip_algorithm/ip_resto_phase_min_cl1.hxx"
#include "fatrop/ip_algorithm/ip_search_dir.hxx"
#include "fatrop/ip_algorithm/pd_solver_resto.hxx"
#include "fatrop/qp/fatrop_qp.hxx"
#include "fatrop/resto/dims.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

/// The interior-point algorithm for problem type P and its restoration phase RestoType<P>.
#define FATROP_INSTANTIATE_SOLVER(P)                                                              \
    template class IpData<P>;                                                                     \
    template class IpData<RestoType<P>>;                                                          \
    template class IpIterate<P>;                                                                  \
    template class IpIterate<RestoType<P>>;                                                       \
    template class IpNlpOrig<P>;                                                                  \
    template class IpNlpResto<P>;                                                                 \
    template class LinearSystem<PdSystemResto<P>>;                                                \
    template class LinearSolver<PdSolverResto<P>, PdSystemResto<P>>;                              \
    template class PdSolverResto<P>;                                                              \
    template class IpSearchDirImpl<PdSolverOrig<P>, P>;                                           \
    template class IpSearchDirImpl<PdSolverResto<P>, RestoType<P>>;                               \
    template class IpLinesearch<PdSolverOrig<P>, P>;                                              \
    template class IpLinesearch<PdSolverResto<P>, RestoType<P>>;                                  \
    template class IpMonotoneMuUpdate<P>;                                                         \
    template class IpMonotoneMuUpdate<RestoType<P>>;                                              \
    template class IpConvergenceCheck<P>;                                                         \
    template class IpConvergenceCheck<RestoType<P>>;                                              \
    template class IpConvergenceCheckResto<P>;                                                    \
    template class IpIterationOutput<P>;                                                          \
    template class IpIterationOutputResto<P>;                                                     \
    template class IpEqMultInitializer<PdSolverOrig<P>, P>;                                       \
    template class IpEqMultInitializer<PdSolverOrig<P>, RestoType<P>>;                            \
    template class IpInitializer<P>;                                                              \
    template class IpInitializerResto<P>;                                                         \
    template class IpRestoPhaseMinCl1<P>;                                                         \
    template class IpAlgorithm<P>;                                                                \
    template class IpAlgorithm<RestoType<P>>;                                                     \
    template class IpAlgBuilder<P>;

/// The Mehrotra predictor-corrector QP solver for problem type P.
#define FATROP_INSTANTIATE_QP(P)                                                                  \
    template class MehrotraQpAlgorithm<P>;                                                        \
    template class MehrotraQpBuilder<P>;

#endif // __fatrop_src_instantiate_solver_hpp__
