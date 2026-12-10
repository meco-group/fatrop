//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "fatrop/dense/pd_solver_resto.hpp"
#include "fatrop/ip_algorithm/pd_solver_resto.hxx"
#include "fatrop/dense/aug_system_solver.hpp"
#include "fatrop/dense/hessian.hpp"
#include "fatrop/dense/jacobian.hpp"
#include "fatrop/dense/problem_info.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;

template class fatrop::LinearSolver<PdSolverResto<DenseType>, PdSystemResto<DenseType>>;
template class fatrop::PdSolverResto<DenseType>;
