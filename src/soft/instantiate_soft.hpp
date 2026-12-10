//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#ifndef __fatrop_src_soft_instantiate_soft_hpp__
#define __fatrop_src_soft_instantiate_soft_hpp__

// Explicit instantiation of the soft-constraint layer over one base problem type. Include the
// headers of the base problem type before this file, then use the macro inside namespace fatrop.

#include "fatrop/soft/aug_system_solver.hpp"
#include "fatrop/soft/hessian.hpp"
#include "fatrop/soft/jacobian.hpp"
#include "fatrop/soft/nlp_soft.hxx"
#include "fatrop/soft/pd_solver_orig.hxx"
#include "fatrop/soft/pd_solver_resto.hxx"
#include "fatrop/soft/pd_system_orig.hxx"
#include "fatrop/soft/pd_system_resto.hxx"
#include "fatrop/soft/problem_info.hxx"
#include "fatrop/soft/slack_hessian.hpp"
#include "fatrop/soft/slack_jacobian.hpp"
#include "../instantiate/instantiate_solver.hpp"

/// The soft-constraint layer over base problem type B and the solver for SoftType<B>.
#define FATROP_INSTANTIATE_SOFT(B)                                                                \
    template class NlpSoft<B>;                                                                    \
    template struct ProblemInfo<SoftType<B>>;                                                     \
    template class LinearSystem<PdSystemType<SoftType<B>>>;                                       \
    template class LinearSystem<PdSystemResto<SoftType<B>>>;                                      \
    template class LinearSolver<PdSolverOrig<SoftType<B>>, PdSystemType<SoftType<B>>>;            \
    template class PdSolverOrig<SoftType<B>>;                                                     \
    FATROP_INSTANTIATE_SOLVER(SoftType<B>)

#endif // __fatrop_src_soft_instantiate_soft_hpp__
