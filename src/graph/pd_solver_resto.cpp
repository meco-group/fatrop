//
// Copyright (c) 2026 Lander Vanroye, KU Leuven
//

#include "fatrop/graph/pd_solver_resto.hpp"
#include "fatrop/ip_algorithm/pd_solver_resto.hxx"
#include "fatrop/graph/aug_system_solver.hpp"
#include "fatrop/graph/hessian.hpp"
#include "fatrop/graph/jacobian.hpp"
#include "fatrop/graph/problem_info.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;

template class fatrop::LinearSolver<PdSolverResto<GraphProblem>, PdSystemResto<GraphProblem>>;
template class fatrop::PdSolverResto<GraphProblem>;
