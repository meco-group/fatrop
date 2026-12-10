//
// Copyright (c) 2024 Lander Vanroye, KU Leuven
//

#include "fatrop/ocp/pd_solver_resto.hpp"
#include "fatrop/ip_algorithm/pd_solver_resto.hxx"
#include "fatrop/ocp/aug_system_solver.hpp"
#include "fatrop/ocp/hessian.hpp"
#include "fatrop/ocp/jacobian.hpp"
#include "fatrop/ocp/problem_info.hpp"
#include "fatrop/resto/hessian.hpp"
#include "fatrop/resto/jacobian.hpp"
#include "fatrop/resto/problem_info.hpp"

using namespace fatrop;

template class fatrop::LinearSolver<PdSolverResto<OcpType>, PdSystemResto<OcpType>>;
template class fatrop::PdSolverResto<OcpType>;
